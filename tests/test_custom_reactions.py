"""Tests for ReactionEnumerator.custom_reactions."""

import pytest
from rdkit import Chem

from smartreact import ReactionEnumerator


def canon(smi: str) -> str:
    return Chem.CanonSmiles(smi)


N_ALKYLATION_SMARTS = "[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]"


def test_custom_reaction_produces_expected_product():
    """N-alkylation: amine + propargyl bromide."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    with ReactionEnumerator(n_cores=1, custom_reactions=custom) as enumerator:
        results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    names = [r.reaction_name for r in results]
    assert "n_alkylation" in names
    n_alk = [r for r in results if r.reaction_name == "n_alkylation"][0]
    assert canon("COC1=CC(P(C)(C)=O)=CC=C1NCC#C") in {canon(p) for p in n_alk.products}


def test_custom_reaction_supplements_bundled():
    """Custom reactions run alongside bundled templates, not instead of."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    # suzuki pair: should still fire the bundled suzuki template
    with ReactionEnumerator(n_cores=1, custom_reactions=custom) as enumerator:
        results = enumerator.enumerate_pair("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1")
    bundled_names = {r.reaction_name for r in results} - {"n_alkylation"}
    assert bundled_names, "Bundled templates should still produce results"


def test_custom_reaction_tried_both_orientations():
    """Custom template matches regardless of which reactant is s1 vs s2."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    with ReactionEnumerator(n_cores=1, custom_reactions=custom) as enumerator:
        r1 = enumerator.enumerate_pair("BrCC#C", "NC1=CC=C(P(C)(C)=O)C=C1OC")
        r2 = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    prods1 = {canon(p) for r in r1 for p in r.products if r.reaction_name == "n_alkylation"}
    prods2 = {canon(p) for r in r2 for p in r.products if r.reaction_name == "n_alkylation"}
    assert prods1 == prods2, "Both orientations should give the same products"
    assert prods1, "Should produce at least one product"


def test_no_custom_reactions_default():
    """Without custom_reactions, only bundled templates run."""
    with ReactionEnumerator(n_cores=1) as enumerator:
        results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    assert len(results) == 0, "No bundled template matches this pair"


def test_invalid_custom_smarts_raises():
    """Invalid SMARTS should raise ValueError at construction time."""
    with pytest.raises(ValueError, match="Invalid reaction SMARTS"):
        ReactionEnumerator(custom_reactions={"bad": ">>>"})


def test_custom_only_with_empty_reaction_list():
    """reaction_list=[] with custom_reactions uses only custom templates."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    with ReactionEnumerator(
        n_cores=1,
        custom_reactions=custom,
        reaction_list=[],
    ) as enumerator:
        assert len(enumerator.templates) == 0, "No bundled templates expected"
        results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    names = {r.reaction_name for r in results}
    assert names == {"n_alkylation"}


def test_empty_reaction_list_without_custom_raises():
    """Empty reaction_list with no custom_reactions should raise ValueError."""
    with pytest.raises(ValueError, match="No reaction templates"):
        ReactionEnumerator(reaction_list=[])


def test_custom_reaction_enumerate_pairs():
    """Custom reactions work through enumerate_pairs (batch API)."""
    custom = {"n_alkylation": N_ALKYLATION_SMARTS}
    pairs = [("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")]
    with ReactionEnumerator(n_cores=1, custom_reactions=custom) as enumerator:
        results = enumerator.enumerate_pairs(pairs)
    assert any(r.reaction_name == "n_alkylation" for r in results)
