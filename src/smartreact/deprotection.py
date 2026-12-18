"""In-silico removal of common protecting groups from SMILES.

Use :func:`deprotect_smiles` as a **post-enumeration** step: enumerate
reactions with the protected building blocks (the protecting groups survive
the reaction conditions), then strip the protecting groups from the products.

The rule set combines the 25 built-in RDKit ``rdDeprotect`` rules with 13
custom rules for thiol, carboxylic-acid ester, additional amine and
additional alcohol protecting groups that are common in vendor catalogues.

Example::

    from smartreact import deprotect_smiles

    # Post-enumeration: deprotect the product SMILES
    deprotect_smiles("O=C(OC(C)(C)C)Nc1ccc(-c2ccccc2)nc1")  # Boc → free amine
"""

from __future__ import annotations

import logging
from collections.abc import Sequence

from rdkit import Chem, RDLogger
from rdkit.Chem import rdDeprotect

RDLogger.DisableLog("rdApp.*")  # type: ignore[attr-defined]

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Custom deprotection rules – protecting groups common in vendor building-
# block catalogues that RDKit's built-in rdDeprotect does not cover.
# ---------------------------------------------------------------------------

# DeprotectData positional args: (class, reaction_smarts, abbreviation, full_name)
_CUSTOM_DEPROTECTIONS: tuple[rdDeprotect.DeprotectData, ...] = (
    # ── Thiol (rdDeprotect has none) ──
    rdDeprotect.DeprotectData(
        "thiol",
        "c1ccc(C([S;H0:1])(c2ccccc2)c2ccccc2)cc1>>[S;H1:1]",
        "Trt",
        "trityl_thiol",
    ),
    rdDeprotect.DeprotectData(
        "thiol",
        "[S;H0:1][C;H2]NC(=O)[C;H3]>>[S;H1:1]",
        "Acm",
        "acetamidomethyl_thiol",
    ),
    rdDeprotect.DeprotectData(
        "thiol",
        "[S;H0:1]SC(C)(C)C>>[S;H1:1]",
        "StBu",
        "tert-butylthio",
    ),
    rdDeprotect.DeprotectData(
        "thiol",
        "COc1ccc(C[S;H0:1])cc1>>[S;H1:1]",
        "PMB",
        "para-methoxybenzyl_thiol",
    ),
    # ── Carboxylic acid (ester-as-protection, rdDeprotect has none) ──
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;R0]([C;H3])([C;H3])[C;H3]>>[C:2][O;H1:1]",
        "tBu",
        "tert-butyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;H3;R0]>>[C:2][O;H1:1]",
        "Me",
        "methyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;H2;R0][C;H3]>>[C:2][O;H1:1]",
        "Et",
        "ethyl_ester",
    ),
    rdDeprotect.DeprotectData(
        "acid",
        "[C;$(C=O);!$(C(=O)N):2][O;H0;R0:1][C;H2;R0]c1[c;H1][c;H1][c;H1][c;H1][c;H1]1>>[C:2][O;H1:1]",
        "Bn",
        "benzyl_ester",
    ),
    # ── Amine (additional, rdDeprotect already covers Boc/Fmoc/Cbz/Bn/…) ──
    rdDeprotect.DeprotectData(
        "amine",
        "[NX3;H0,H1:1]C(=O)OCC=C>>[N:1]",
        "Alloc",
        "allyloxycarbonyl",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[O-][N+](=O)c1ccccc1S(=O)(=O)[NX3;H0,H1:1]>>[N:1]",
        "Ns",
        "2-nitrobenzenesulfonyl",
    ),
    rdDeprotect.DeprotectData(
        "amine",
        "[NX3;H0,H1:1]C(=O)OCC(Cl)(Cl)Cl>>[N:1]",
        "Troc",
        "2,2,2-trichloroethoxycarbonyl",
    ),
    # ── Alcohol (additional) ──
    rdDeprotect.DeprotectData(
        "alcohol",
        "CC(C)([Si](c1ccccc1)(c1ccccc1)[O;H0:1])C>>[O;H1:1]",
        "TBDPS",
        "tert-butyldiphenylsilyl",
    ),
    rdDeprotect.DeprotectData(
        "alcohol",
        "[O;H0;R0:1][C;H2;R0]C=C>>[O;H1:1]",
        "Allyl",
        "allyl_ether",
    ),
)


def get_deprotections(
    include_custom: bool = True,
) -> list[rdDeprotect.DeprotectData]:
    """Return the deprotection rules used by :func:`deprotect_smiles`.

    The list starts with the 13 smartreact custom rules (when
    *include_custom* is True) followed by the 25 RDKit built-in rules.
    Custom rules run first so that multi-step protecting groups (e.g. Acm)
    are removed before a built-in rule can partially match them.

    Returns
    -------
    list[rdDeprotect.DeprotectData]
    """
    builtin = list(rdDeprotect.GetDeprotections())
    if not include_custom:
        return builtin
    # Custom rules first: e.g. Acm (thiol) must fire before the built-in Ac
    # (acetamide amine) rule, which would strip the NHC(=O)CH3 part of the
    # Acm group and leave an unrecognised S-CH2-NH2 fragment.
    return list(_CUSTOM_DEPROTECTIONS) + builtin


def deprotect_smiles(
    smiles: str,
    deprotections: Sequence[rdDeprotect.DeprotectData] | None = None,
) -> str | None:
    """Remove protecting groups from a SMILES string.

    Intended as a **post-enumeration** step: run reactions on the protected
    building blocks, then call this on each product SMILES to unmask the
    functional groups.

    Uses the RDKit ``rdDeprotect`` module with the built-in rules plus
    smartreact's custom rules for thiol, carboxylic-acid ester, additional
    amine and additional alcohol protecting groups.

    Parameters
    ----------
    smiles : str
        Input SMILES string.
    deprotections : sequence of DeprotectData, optional
        Custom rule set.  *None* (default) uses :func:`get_deprotections`.

    Returns
    -------
    str or None
        Canonical SMILES with protecting groups removed,
        or None if the input cannot be parsed.
    """
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        logger.warning("Could not parse SMILES for deprotection: %s", smiles)
        return None
    if deprotections is None:
        deprotections = get_deprotections()
    mol = rdDeprotect.Deprotect(mol, deprotections)
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


__all__ = ["deprotect_smiles", "get_deprotections"]
