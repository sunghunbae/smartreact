"""Tests for smartreact.deprotection (post-enumeration protecting-group removal)."""

import pytest
from rdkit import Chem

from smartreact import ReactionEnumerator, deprotect_smiles, get_deprotections


def canon(smi: str) -> str:
    return Chem.CanonSmiles(smi)


# ── get_deprotections ──────────────────────────────────────────────────────


def test_get_deprotections_includes_builtin_and_custom():
    full = get_deprotections(include_custom=True)
    builtin_only = get_deprotections(include_custom=False)
    assert len(builtin_only) == 25
    assert len(full) == 13 + 25
    # Custom rules first (for ordering), built-in after.
    for a, b in zip(full[13:], builtin_only, strict=True):
        assert a.abbreviation == b.abbreviation


def test_custom_classes_cover_thiol_acid_amine_alcohol():
    custom = get_deprotections(include_custom=True)[:13]
    classes = {d.deprotection_class for d in custom}
    assert classes == {"thiol", "acid", "amine", "alcohol"}


# ── Built-in deprotections (rdDeprotect) ───────────────────────────────────


@pytest.mark.parametrize(
    "protected, expected",
    [
        ("O=C(OC(C)(C)C)Nc1ccc(Br)nc1", "Nc1ccc(Br)nc1"),  # Boc
        ("O=C(O)CNC(=O)OCC1c2ccccc2-c2ccccc21", "NCC(=O)O"),  # Fmoc
        ("O=C(O)C(C)NC(=O)OCc1ccccc1", "CC(N)C(=O)O"),  # Cbz
        ("CC(C)([Si](C)(C)Oc1ccccc1)C", "Oc1ccccc1"),  # TBDMS
    ],
)
def test_builtin_deprotections(protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected)


# ── Custom thiol rules ─────────────────────────────────────────────────────


@pytest.mark.parametrize(
    "label, protected, expected",
    [
        ("Trt", "NC(CSC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)O", "NC(CS)C(=O)O"),
        ("Acm", "NC(CSCNC(C)=O)C(=O)O", "NC(CS)C(=O)O"),
        ("StBu", "NC(CSSC(C)(C)C)C(=O)O", "NC(CS)C(=O)O"),
        ("PMB", "NC(CSCc1ccc(OC)cc1)C(=O)O", "NC(CS)C(=O)O"),
    ],
)
def test_thiol_deprotections(label, protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected), label


# ── Custom carboxylic acid rules ───────────────────────────────────────────


@pytest.mark.parametrize(
    "label, protected, expected",
    [
        ("tBu", "CC(C)(C)OC(=O)c1ccc(Br)cc1", "O=C(O)c1ccc(Br)cc1"),
        ("Me", "COC(=O)c1ccc(N)cc1", "Nc1ccc(C(=O)O)cc1"),
        ("Et", "CCOC(=O)c1ccc(Br)cc1", "O=C(O)c1ccc(Br)cc1"),
        ("Bn", "O=C(OCc1ccccc1)c1ccc(Br)cc1", "O=C(O)c1ccc(Br)cc1"),
    ],
)
def test_acid_deprotections(label, protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected), label


# ── Custom additional amine / alcohol rules ────────────────────────────────


@pytest.mark.parametrize(
    "label, protected, expected",
    [
        ("Alloc", "C=CCOC(=O)Nc1ccc(Br)cc1", "Nc1ccc(Br)cc1"),
        ("Ns", "O=[N+]([O-])c1ccccc1S(=O)(=O)Nc1ccc(Br)cc1", "Nc1ccc(Br)cc1"),
        ("Troc", "O=C(Nc1ccc(Br)cc1)OCC(Cl)(Cl)Cl", "Nc1ccc(Br)cc1"),
        ("TBDPS", "CC(C)(C)[Si](Oc1ccc(Br)cc1)(c1ccccc1)c1ccccc1", "Oc1ccc(Br)cc1"),
        ("Allyl", "C=CCOc1ccc(Br)cc1", "Oc1ccc(Br)cc1"),
    ],
)
def test_additional_amine_alcohol(label, protected, expected):
    assert canon(deprotect_smiles(protected)) == canon(expected), label


# ── Edge cases ─────────────────────────────────────────────────────────────


def test_deprotect_smiles_no_groups():
    """Molecule without protecting groups passes through unchanged."""
    smi = "c1ccc(Br)cc1"
    assert canon(deprotect_smiles(smi)) == canon(smi)


def test_deprotect_smiles_bad_input():
    assert deprotect_smiles("") is None
    assert deprotect_smiles("NOT_A_SMILES") is None


def test_deprotect_smiles_custom_rules_only():
    """Pass only the built-in rules → thiol Trt is NOT removed."""
    protected = "NC(CSC(c1ccccc1)(c1ccccc1)c1ccccc1)C(=O)O"
    result = deprotect_smiles(protected, deprotections=get_deprotections(include_custom=False))
    assert canon(result) == canon(protected)  # unchanged


# ── Post-enumeration workflow ─────────────────────────────────────────


def test_post_enumeration_deprotect():
    """Suzuki on a Boc-protected amine; deprotect the product afterwards."""
    boc_bromine = "O=C(OC(C)(C)C)Nc1ccc(Br)nc1"
    boronic_acid = "c1ccc(B(O)O)cc1"
    with ReactionEnumerator(n_cores=1) as enumerator:
        results = enumerator.enumerate_pair(boc_bromine, boronic_acid)
    # At least one product from suzuki (Boc stays on during reaction)
    assert results, "Expected at least one enumeration product"
    product_smi = results[0].products[0]
    # Post-enumeration deprotection strips the Boc
    deprotected = deprotect_smiles(product_smi)
    assert deprotected is not None
    mol = Chem.MolFromSmiles(deprotected)
    # Free amine should be present, Boc tert-butyl should be gone
    assert mol.HasSubstructMatch(Chem.MolFromSmarts("[NH2]"))
    assert not mol.HasSubstructMatch(Chem.MolFromSmarts("C(=O)OC(C)(C)C")), (
        "Boc should be removed post-enumeration"
    )


def test_module_import_standalone():
    """deprotection module can be imported independently."""
    from smartreact.deprotection import deprotect_smiles as dp

    assert dp("c1ccccc1") is not None
