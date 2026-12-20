"""Tests for smartreact.pipeline (BBLibrary, ReactionPipeline, compute_properties)."""

import csv
import logging
from pathlib import Path

import pytest
from rdkit import Chem

import smartreact.pipeline as pipeline_mod
from smartreact import ReactionEnumerator, deprotect_smiles
from smartreact.pipeline import (
    CSV_COLUMNS,
    PROPERTY_COLUMNS,
    BBLibrary,
    ProductRecord,
    ReactionPipeline,
    compute_properties,
)

from .conftest import ACETIC_ACID, ETHYLAMINE

AMIDE = ["amide_coupling"]
# Acetic/benzoic-acid amides are covered separately by
# test_default_deprotect_keeps_n_acyl_amide_products.
NICOTINIC_ACID = Chem.CanonSmiles("OC(=O)c1cccnc1")
BOC_PIPERAZINE = Chem.CanonSmiles("CC(C)(C)OC(=O)N1CCNCC1")
BOC_AMIDE = Chem.CanonSmiles("O=C(c1cccnc1)N1CCN(C(=O)OC(C)(C)C)CC1")
ACYL_PIPERAZINE = Chem.CanonSmiles("O=C(c1cccnc1)N1CCNCC1")
N_ETHYL_AMIDE = Chem.CanonSmiles("CCNC(=O)c1cccnc1")
DIACYL_PIPERAZINE = Chem.CanonSmiles("O=C(c1cccnc1)N1CCN(C(=O)c2cccnc2)CC1")


def canon(smi: str) -> str:
    return Chem.CanonSmiles(smi)


@pytest.fixture()
def acids() -> dict[str, str]:
    return {NICOTINIC_ACID: "NicOH"}


@pytest.fixture()
def amines() -> dict[str, str]:
    return {canon(ETHYLAMINE): "EtNH2", BOC_PIPERAZINE: "BocPip"}


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def write_sdf(path: Path, entries: list[tuple[str, str]]) -> None:
    writer = Chem.SDWriter(str(path))
    for smi, name in entries:
        mol = Chem.MolFromSmiles(smi)
        mol.SetProp("_Name", name)
        mol.SetProp("ID", f"id-{name}" if name else "")
        writer.write(mol)
    writer.close()


# --------------------------------------------------------------------------- #
# compute_properties
# --------------------------------------------------------------------------- #
def test_compute_properties_values():
    props = compute_properties("CCO")
    assert len(props) == len(PROPERTY_COLUMNS)
    mw, heavy, rot, tpsa, qed = props
    assert mw == pytest.approx(46.07, abs=0.01)
    assert heavy == 3
    assert rot == 0
    assert tpsa == pytest.approx(20.23, abs=0.01)
    assert 0 < qed < 1


def test_compute_properties_unparseable_returns_blanks(caplog):
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        assert compute_properties("not_a_smiles") == [""] * len(PROPERTY_COLUMNS)
    assert "unparseable" in caplog.text


# --------------------------------------------------------------------------- #
# BBLibrary
# --------------------------------------------------------------------------- #
def test_bblibrary_reads_sdf_names_fallback_and_duplicates(tmp_path):
    sdf = tmp_path / "bb.sdf"
    write_sdf(sdf, [("NCC", "A"), ("CCN", "dup"), ("c1ccccc1N", "")])
    lib = BBLibrary(sdf)
    assert lib.get_library() == {"CCN": "A", "Nc1ccccc1": "mol_1"}
    assert len(lib) == 2 and "CCN" in lib and lib["CCN"] == "A"
    assert lib.get_smiles() == ["CCN", "Nc1ccccc1"]
    assert lib.get_names() == ["A", "mol_1"]


def test_bblibrary_name_property(tmp_path):
    sdf = tmp_path / "bb.sdf"
    write_sdf(sdf, [("CCN", "A")])
    assert BBLibrary(sdf, name_property="ID").get_library() == {"CCN": "id-A"}


def test_bblibrary_missing_file(tmp_path):
    with pytest.raises(FileNotFoundError):
        BBLibrary(tmp_path / "missing.sdf")


def test_bblibrary_clean_returns_new_library_and_keeps_original(tmp_path):
    sdf = tmp_path / "bb.sdf"
    write_sdf(sdf, [("CCN.Cl", "salt"), ("CCN", "free")])
    lib = BBLibrary(sdf)
    before = lib.get_library()
    cleaned = lib.clean("amines")
    assert isinstance(cleaned, BBLibrary) and cleaned is not lib
    assert cleaned.get_library() == {"CCN": "salt"}  # first name kept on merge
    assert lib.get_library() == before


def test_bblibrary_from_smiles_whitespace(tmp_path):
    smi = tmp_path / "bb.smi"
    smi.write_text(
        "# comment\n"
        "\n"
        "NCC  ethyl amine\n"  # name with spaces, extra whitespace
        "CCN\tdup\n"  # duplicate after canonicalization
        "c1ccccc1N\n"  # no name -> generated
        "not_a_smiles bad\n",
        encoding="utf-8",
    )
    lib = BBLibrary.from_smiles(smi)
    assert isinstance(lib, BBLibrary)
    assert lib.get_library() == {"CCN": "ethyl amine", "Nc1ccccc1": "mol_1"}


def test_bblibrary_from_smiles_logs_failures(tmp_path, caplog):
    smi = tmp_path / "bb.smi"
    smi.write_text("CCN a\nnot_a_smiles bad\n", encoding="utf-8")
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        BBLibrary.from_smiles(smi)
    assert "line 2" in caplog.text


def test_bblibrary_from_smiles_delimiter_columns_header(tmp_path):
    smi = tmp_path / "bb.csv"
    smi.write_text("id,smiles\nA1, NCC \nA2,c1ccccc1N\nA3,\n", encoding="utf-8")
    lib = BBLibrary.from_smiles(smi, delimiter=",", smiles_column=1, name_column=0, header=True)
    assert lib.get_library() == {"CCN": "A1", "Nc1ccccc1": "A2"}


def test_bblibrary_from_smiles_no_name_column(tmp_path):
    smi = tmp_path / "bb.smi"
    smi.write_text("CCN x\nCCO y\n", encoding="utf-8")
    lib = BBLibrary.from_smiles(smi, name_column=None, fallback_prefix="bb")
    assert lib.get_library() == {"CCN": "bb_1", "CCO": "bb_2"}


def test_bblibrary_from_smiles_round_trips_write_smi(tmp_path):
    p = ReactionPipeline({"OCC": "EtOH", "c1ccccc1N": "aniline"})
    for header in (False, True):
        out = tmp_path / f"lib_{header}.smi"
        p.write_smi(out, header=header)
        assert BBLibrary.from_smiles(out, header=header).get_library() == p.to_dict()
    p.write_smi(tmp_path / "tab.smi", delimiter="\t")
    assert BBLibrary.from_smiles(tmp_path / "tab.smi", delimiter="\t") == p.to_dict()


def test_bblibrary_from_smiles_errors(tmp_path):
    with pytest.raises(FileNotFoundError):
        BBLibrary.from_smiles(tmp_path / "missing.smi")
    (tmp_path / "x.smi").write_text("CCO a\n", encoding="utf-8")
    with pytest.raises(ValueError):
        BBLibrary.from_smiles(tmp_path / "x.smi", smiles_column=1, name_column=1)
    with pytest.raises(ValueError):
        BBLibrary.from_smiles(tmp_path / "x.smi", smiles_column=-1)
    with pytest.raises(ValueError):
        BBLibrary.from_smiles(tmp_path / "x.smi", delimiter="")


def test_bblibrary_get_library_is_a_copy():
    lib = BBLibrary.from_dict({"CCN": "A"})
    lib.get_library()["CCO"] = "B"
    assert dict(lib) == {"CCN": "A"}


# --------------------------------------------------------------------------- #
# ReactionPipeline construction
# --------------------------------------------------------------------------- #
def test_init_canonicalizes_drops_invalid_and_copies_input(caplog):
    data = {"OCC": "EtOH", "CCO": "dup", "not_a_smiles": "bad"}
    snapshot = dict(data)
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        p = ReactionPipeline(data)
    assert p.to_dict() == {"CCO": "EtOH"}
    assert data == snapshot
    assert "1 unparseable, 1 duplicate" in caplog.text
    assert p.history == [] and p.records == () and len(p) == 1


def test_init_rejects_non_mapping():
    with pytest.raises(TypeError, match="Mapping"):
        ReactionPipeline(["CCO"])  # type: ignore[arg-type]


def test_init_accepts_bblibrary():
    p = ReactionPipeline(BBLibrary.from_dict({"CCN": "A"}))
    assert p.to_dict() == {"CCN": "A"}


# --------------------------------------------------------------------------- #
# react
# --------------------------------------------------------------------------- #
def test_react_records_and_library(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    by_name = {r.name: r for r in p.records}
    assert set(by_name) == {"NicOH_EtNH2", "NicOH_BocPip"}
    rec = by_name["NicOH_EtNH2"]
    assert rec == ProductRecord(
        name="NicOH_EtNH2",
        reactant_a=NICOTINIC_ACID,
        reactant_a_name="NicOH",
        reactant_b=canon(ETHYLAMINE),
        reactant_b_name="EtNH2",
        reaction_name="amide_coupling",
        product=rec.product,
    )
    assert canon(rec.product) == N_ETHYL_AMIDE
    assert rec.deprotected == "" and rec.final == rec.product
    assert p.to_dict() == {r.product: r.name for r in p.records}
    assert p.history == ["react(amide_coupling)"]


def test_react_does_not_modify_receiver_or_inputs(acids, amines):
    acids_in, amines_in = dict(acids), dict(amines)
    p0 = ReactionPipeline(acids)
    p1 = p0.react(amines, reaction_list=AMIDE)
    assert p1 is not p0
    assert p0.to_dict() == acids and p0.records == () and p0.history == []
    assert acids == acids_in and amines == amines_in


def test_react_name_sep(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE, name_sep="+")
    assert {r.name for r in p.records} == {"NicOH+EtNH2", "NicOH+BocPip"}


def test_react_empty_partner_gives_empty_pipeline(acids, caplog):
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        p = ReactionPipeline(acids).react({}, reaction_list=AMIDE)
    assert len(p) == 0 and p.records == ()
    assert "empty input" in caplog.text


def test_react_matches_direct_enumerator(acids, amines):
    """Records equal a hand-written loop over ReactionEnumerator."""
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    with ReactionEnumerator(reaction_list=AMIDE, n_cores=1) as enumerator:
        results = enumerator.enumerate_pairs_lazy(
            [(a, b) for a in acids for b in amines], sort_reactants=False
        )
        expected = sorted(
            (f"{acids[r.reactant_a]}_{amines[r.reactant_b]}", r.reaction_name, prod)
            for r in results
            for prod in r.products
        )
    got = sorted((r.name, r.reaction_name, r.product) for r in p.records)
    assert got == expected and got


def test_react_caches_keys_between_steps(acids, amines, monkeypatch):
    calls: list[list[str]] = []
    real = pipeline_mod.preprocess_smiles

    def spy(smiles, keygen, *args, **kwargs):
        calls.append(list(smiles))
        return real(smiles, keygen, *args, **kwargs)

    monkeypatch.setattr(pipeline_mod, "preprocess_smiles", spy)
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    p1.react(amines, reaction_list=AMIDE)
    assert set(calls[0]) == set(acids) | set(amines)
    # second step only classifies the new products; amines are cached
    assert set(calls[1]) == set(p1.to_dict())
    assert not set(calls[1]) & set(amines)


def test_react_parallel_matches_serial(acids, amines):
    serial = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    parallel = ReactionPipeline(acids).react(amines, reaction_list=AMIDE, n_cores=2)
    assert sorted(map(repr, parallel.records)) == sorted(map(repr, serial.records))


# --------------------------------------------------------------------------- #
# deprotect
# --------------------------------------------------------------------------- #
def test_deprotect_updates_library_and_records(acids, amines):
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    p2 = p1.deprotect()
    rec = {r.name: r for r in p2.records}
    assert canon(rec["NicOH_BocPip"].deprotected) == ACYL_PIPERAZINE
    assert rec["NicOH_EtNH2"].deprotected == ""
    assert set(map(canon, p2.to_dict())) == {ACYL_PIPERAZINE, N_ETHYL_AMIDE}
    assert p2.history == ["react(amide_coupling)", "deprotect"]
    # receiver untouched
    assert all(r.deprotected == "" for r in p1.records)
    assert BOC_AMIDE in set(map(canon, p1.to_dict()))


N_ACYL_ACIDS = {canon(ACETIC_ACID): "AcOH", canon("OC(=O)c1ccccc1"): "BzOH"}
N_ACYL_PRODUCTS = {canon("CCNC(C)=O"), canon("CCNC(=O)c1ccccc1")}


def test_default_deprotect_keeps_n_acyl_amide_products():
    """Amides formed by amide_coupling with acetic/benzoic acid survive deprotect()."""
    p = ReactionPipeline(N_ACYL_ACIDS).react({canon(ETHYLAMINE): "EtNH2"}, reaction_list=AMIDE)
    assert set(map(canon, p.to_dict())) == N_ACYL_PRODUCTS
    d = p.deprotect()
    assert set(map(canon, d.to_dict())) == N_ACYL_PRODUCTS
    assert all(r.deprotected == "" for r in d.records)


def test_deprotect_include_n_acyl_strips_amides():
    """Opting back in to the N-Ac/N-Bz rules cleaves those amides."""
    from smartreact import get_deprotections

    p = ReactionPipeline(N_ACYL_ACIDS).react({canon(ETHYLAMINE): "EtNH2"}, reaction_list=AMIDE)
    d = p.deprotect(get_deprotections(include_n_acyl=True))
    assert set(map(canon, d.to_dict())) == {canon(ETHYLAMINE)}


def test_deprotect_on_starting_library_merges_duplicates():
    p = ReactionPipeline({BOC_PIPERAZINE: "Boc", canon("C1CNCCN1"): "free"}).deprotect()
    assert p.to_dict() == {canon("C1CNCCN1"): "Boc"}


def test_deprotect_failure_keeps_original_and_logs(caplog):
    p = ReactionPipeline({"CCO": "EtOH"}).pipe(lambda lib: {"not_a_smiles": "bad"}, "inject")
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        out = p.deprotect()
    assert out.to_dict() == {"not_a_smiles": "bad"}
    assert "Deprotection failed" in caplog.text


def test_deprotect_custom_rules_empty_is_noop(acids, amines):
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    p2 = p1.deprotect(deprotections=[])
    assert all(r.deprotected == "" for r in p2.records)
    assert p2.to_dict() == p1.to_dict()


# --------------------------------------------------------------------------- #
# react: duplicate products
# --------------------------------------------------------------------------- #
BROMO_PYRIDINE = Chem.CanonSmiles("Brc1ccc(Cl)nc1")
SNAR_BH_PRODUCT = Chem.CanonSmiles("CCNc1ccc(Br)cn1")  # from both B-H and snar_amine


def test_react_unique_drops_reversed_pair_duplicates(caplog):
    """Overlapping libraries give A_B and B_A routes to one product; only the first is kept."""
    mix = {NICOTINIC_ACID: "NicOH", canon(ETHYLAMINE): "EtNH2"}
    with caplog.at_level(logging.INFO, logger="smartreact.pipeline"):
        p = ReactionPipeline(mix).react(mix, reaction_list=AMIDE)
    assert [(r.name, canon(r.product)) for r in p.records] == [("NicOH_EtNH2", N_ETHYL_AMIDE)]
    assert p.to_dict() == {N_ETHYL_AMIDE: "NicOH_EtNH2"}
    assert "1 duplicate routes dropped" in caplog.text


def test_react_unique_false_keeps_every_route():
    mix = {NICOTINIC_ACID: "NicOH", canon(ETHYLAMINE): "EtNH2"}
    p = ReactionPipeline(mix).react(mix, reaction_list=AMIDE, unique=False)
    assert sorted(r.name for r in p.records) == ["EtNH2_NicOH", "NicOH_EtNH2"]
    assert {canon(r.product) for r in p.records} == {N_ETHYL_AMIDE}
    assert p.to_dict() == {N_ETHYL_AMIDE: p.records[0].name}  # library: first route's name


def test_react_unique_drops_same_pair_other_reaction():
    """One pair, two reactions (B-H and snar_amine) giving the same product."""
    a, b = {canon(ETHYLAMINE): "EtNH2"}, {BROMO_PYRIDINE: "BrPy"}
    every = ReactionPipeline(a).react(b, reaction_list=["B-H", "snar_amine"], unique=False)
    routes = [r.reaction_name for r in every.records if canon(r.product) == SNAR_BH_PRODUCT]
    assert sorted(routes) == ["B-H", "snar_amine"]  # precondition: a real duplicate

    p = ReactionPipeline(a).react(b, reaction_list=["B-H", "snar_amine"])
    products = [r.product for r in p.records]
    assert len(products) == len(set(products)) == len(p)
    assert set(products) == set(every.to_dict())
    first = next(r for r in every.records if r.product == p.records[0].product)
    assert p.records[0] == first  # the first enumerated route is kept


def test_react_unique_records_match_library_on_large_mix():
    mix = {
        NICOTINIC_ACID: "NicOH",
        canon(ETHYLAMINE): "EtNH2",
        BROMO_PYRIDINE: "BrPy",
        canon("OB(O)c1ccccc1"): "PhB",
        canon("Nc1ccc(Br)cc1"): "BrAn",
    }
    p = ReactionPipeline(mix).react(mix)
    every = ReactionPipeline(mix).react(mix, unique=False)
    assert len(every.records) > len(p.records)
    assert {r.product: r.name for r in p.records} == p.to_dict() == every.to_dict()


# --------------------------------------------------------------------------- #
# unique
# --------------------------------------------------------------------------- #
def test_unique_after_deprotect_merges_records(caplog):
    """Boc-piperazine and piperazine products become one structure after deprotect()."""
    amines = {BOC_PIPERAZINE: "BocPip", canon("C1CNCCN1"): "Pip"}
    d = ReactionPipeline({NICOTINIC_ACID: "NicOH"}).react(amines, reaction_list=AMIDE).deprotect()
    assert sorted(r.name for r in d.records) == ["NicOH_BocPip", "NicOH_Pip"]
    assert len(d) == 1  # precondition: library merged, records not

    with caplog.at_level(logging.INFO, logger="smartreact.pipeline"):
        u = d.unique()
    assert [canon(r.final) for r in u.records] == [ACYL_PIPERAZINE]
    assert u.records[0] == d.records[0]  # first record kept, unchanged
    assert u.records[0].name == u.to_dict()[u.records[0].final]  # matches library name
    assert u.to_dict() == d.to_dict()
    assert u.history == [*d.history, "unique"]
    assert "1 duplicates removed" in caplog.text
    assert len(d.records) == 2  # receiver untouched


def test_unique_writes_one_csv_row_per_structure(tmp_path):
    amines = {BOC_PIPERAZINE: "BocPip", canon("C1CNCCN1"): "Pip"}
    d = ReactionPipeline({NICOTINIC_ACID: "NicOH"}).react(amines, reaction_list=AMIDE).deprotect()
    d.write_csv(tmp_path / "all.csv", properties=False)
    d.unique().write_csv(tmp_path / "uniq.csv", properties=False)
    assert len(read_csv(tmp_path / "all.csv")) == 2
    assert [row["name"] for row in read_csv(tmp_path / "uniq.csv")] == [d.records[0].name]


def test_unique_matches_react_unique():
    """react(unique=False).unique() == react() (default unique=True)."""
    mix = {NICOTINIC_ACID: "NicOH", canon(ETHYLAMINE): "EtNH2", BROMO_PYRIDINE: "BrPy"}
    a = ReactionPipeline(mix).react(mix)
    b = ReactionPipeline(mix).react(mix, unique=False).unique()
    assert b.records == a.records
    assert b.to_dict() == a.to_dict()


def test_unique_is_noop_without_duplicates_or_records(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    assert p.unique().records == p.records
    start = ReactionPipeline(acids)
    assert start.unique().records == ()
    assert start.unique().to_dict() == start.to_dict()


# --------------------------------------------------------------------------- #
# filter / pipe
# --------------------------------------------------------------------------- #
def test_filter_drops_library_entries_and_records(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE)
    f = p.filter(lambda smi, name: name.endswith("EtNH2"), name="only_et")
    assert list(f.to_dict().values()) == ["NicOH_EtNH2"]
    assert [r.name for r in f.records] == ["NicOH_EtNH2"]
    assert f.history[-1] == "only_et"
    assert len(p) == 2


def test_pipe_receives_copy_and_validates_return():
    p = ReactionPipeline({"CCO": "EtOH"})

    def mutate(lib):
        lib["CCN"] = "x"
        return lib

    q = p.pipe(mutate)
    assert p.to_dict() == {"CCO": "EtOH"}
    assert q.to_dict() == {"CCO": "EtOH", "CCN": "x"}
    assert q.history == ["mutate"]
    with pytest.raises(TypeError, match="Mapping"):
        p.pipe(lambda lib: list(lib), name="bad")  # type: ignore[arg-type, return-value]


# --------------------------------------------------------------------------- #
# write_csv
# --------------------------------------------------------------------------- #
def test_write_csv_product_rows(acids, amines, tmp_path):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    out = tmp_path / "nested" / "products.csv"
    assert p.write_csv(out) is p
    rows = read_csv(out)
    assert tuple(rows[0]) == CSV_COLUMNS
    assert len(rows) == len(p.records)
    for row, rec in zip(rows, p.records, strict=True):
        assert row["name"] == rec.name
        assert row["reactant_a"] == rec.reactant_a
        assert row["reactant_b_name"] == rec.reactant_b_name
        assert row["product"] == rec.product
        assert row["deprotected"] == rec.deprotected
        expected = compute_properties(rec.final)
        assert [row[c] for c in PROPERTY_COLUMNS] == [str(v) for v in expected]


def test_write_csv_before_reaction(tmp_path):
    out = tmp_path / "start.csv"
    ReactionPipeline({"CCO": "EtOH"}).write_csv(out)
    (row,) = read_csv(out)
    assert row["name"] == "EtOH" and row["product"] == "CCO"
    assert row["reactant_a"] == row["reaction_name"] == row["deprotected"] == ""
    assert row["heavy_atoms"] == "3"


def test_write_csv_without_properties(tmp_path):
    out = tmp_path / "np.csv"
    ReactionPipeline({"CCO": "EtOH"}).write_csv(out, properties=False)
    (row,) = read_csv(out)
    assert all(row[c] == "" for c in PROPERTY_COLUMNS)


def test_write_csv_counts_missing_properties(tmp_path, caplog):
    p = ReactionPipeline({"CCO": "EtOH"}).pipe(lambda lib: {"not_a_smiles": "bad"}, "inject")
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        p.write_csv(tmp_path / "bad.csv")
    assert "properties missing for 1 of 1 rows" in caplog.text


def test_write_csv_relative_path_warns(tmp_path, monkeypatch, caplog):
    monkeypatch.chdir(tmp_path)
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        ReactionPipeline({"CCO": "EtOH"}).write_csv("rel.csv")
    assert (tmp_path / "rel.csv").is_file()
    assert "Relative output path" in caplog.text


def test_write_csv_directory_path_raises(tmp_path):
    with pytest.raises(IsADirectoryError):
        ReactionPipeline({"CCO": "EtOH"}).write_csv(tmp_path)


# --------------------------------------------------------------------------- #
# write_sdf
# --------------------------------------------------------------------------- #
def read_sdf(path: Path) -> list[Chem.Mol]:
    mols = list(Chem.SDMolSupplier(str(path), sanitize=True, removeHs=False))
    assert all(m is not None for m in mols)
    return mols


def test_write_sdf_matches_csv(acids, amines, tmp_path):
    """Every SDF record carries all CSV columns, with the same values, in order."""
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    assert any(r.deprotected for r in p.records)  # precondition: covers deprotected rows
    assert p.write_sdf(tmp_path / "nested" / "products.sdf") is p
    p.write_csv(tmp_path / "products.csv")
    mols = read_sdf(tmp_path / "nested" / "products.sdf")
    rows = read_csv(tmp_path / "products.csv")
    assert len(mols) == len(rows) == len(p.records)
    for mol, row, rec in zip(mols, rows, p.records, strict=True):
        assert list(mol.GetPropNames()) == list(CSV_COLUMNS)
        assert {c: mol.GetProp(c) for c in CSV_COLUMNS} == row
        assert mol.GetProp("_Name") == rec.name
        assert Chem.MolToSmiles(mol) == canon(rec.final)  # structure is the final one
        assert mol.GetNumConformers() == 1 and not mol.GetConformer().Is3D()
        assert abs(mol.GetConformer().GetPositions()).sum() > 0  # real 2D layout, not all zeros


def test_write_sdf_before_reaction_and_without_properties(tmp_path):
    out = tmp_path / "start.sdf"
    ReactionPipeline({"CCO": "EtOH"}).write_sdf(out)
    (mol,) = read_sdf(out)
    assert mol.GetProp("_Name") == mol.GetProp("name") == "EtOH"
    assert mol.GetProp("product") == "CCO" and mol.GetProp("reaction_name") == ""
    assert mol.GetProp("heavy_atoms") == "3"

    ReactionPipeline({"CCO": "EtOH"}).write_sdf(out, properties=False)
    (mol,) = read_sdf(out)
    assert all(mol.GetProp(c) == "" for c in PROPERTY_COLUMNS)


def test_write_sdf_keeps_unparseable_records(tmp_path, caplog):
    p = ReactionPipeline({"CCO": "EtOH"}).pipe(lambda lib: {**lib, "not_a_smiles": "bad"}, "inject")
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        p.write_sdf(tmp_path / "bad.sdf")
    mols = read_sdf(tmp_path / "bad.sdf")
    assert [m.GetProp("_Name") for m in mols] == ["EtOH", "bad"]
    assert mols[1].GetNumAtoms() == 0 and mols[1].GetProp("product") == "not_a_smiles"
    assert "1 of 2 records have an unparseable structure" in caplog.text
    assert "properties missing for 1 of 2 records" in caplog.text


def test_write_sdf_directory_path_raises(tmp_path):
    with pytest.raises(IsADirectoryError):
        ReactionPipeline({"CCO": "EtOH"}).write_sdf(tmp_path)


# --------------------------------------------------------------------------- #
# write_smi
# --------------------------------------------------------------------------- #
def test_write_smi_round_trip(acids, amines, tmp_path):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    out = tmp_path / "products.smi"
    assert p.write_smi(out, header=True) is p
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "SMILES Name" and len(lines) == len(p) + 1
    supplier = Chem.SmilesMolSupplier(str(out), delimiter=" ", titleLine=True)
    back = {Chem.MolToSmiles(m): m.GetProp("_Name") for m in supplier}
    assert back == p.to_dict()


def test_write_smi_custom_delimiter_no_header(tmp_path):
    out = tmp_path / "x.smi"
    ReactionPipeline({"CCO": "EtOH"}).write_smi(out, delimiter="\t")
    assert out.read_text(encoding="utf-8") == "CCO\tEtOH\n"


def test_write_smi_warns_on_names_with_whitespace(tmp_path, caplog):
    with caplog.at_level(logging.WARNING, logger="smartreact.pipeline"):
        ReactionPipeline({"CCO": "ethyl alcohol"}).write_smi(tmp_path / "w.smi")
    assert "1 names contain the delimiter" in caplog.text


@pytest.mark.parametrize("delimiter", ["", "\n"])
def test_write_smi_invalid_delimiter(tmp_path, delimiter):
    with pytest.raises(ValueError, match="delimiter"):
        ReactionPipeline({"CCO": "EtOH"}).write_smi(tmp_path / "x.smi", delimiter=delimiter)


# --------------------------------------------------------------------------- #
# chaining
# --------------------------------------------------------------------------- #
def test_two_step_chain_uses_products_as_next_reactants(acids, amines):
    """Step-2 A reactants are the deprotected step-1 products, named after them."""
    p1 = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    lib1 = p1.to_dict()
    assert ACYL_PIPERAZINE in set(map(canon, lib1))  # free NH after Boc removal
    p2 = p1.react(acids, reaction_list=AMIDE)
    assert p2.records
    assert {r.reactant_a for r in p2.records} <= set(lib1)
    assert all(r.reactant_a_name == lib1[r.reactant_a] for r in p2.records)
    assert p2.history == ["react(amide_coupling)", "deprotect", "react(amide_coupling)"]
    # step 2 equals a direct enumeration of (step-1 library x acids)
    with ReactionEnumerator(reaction_list=AMIDE, n_cores=1) as enumerator:
        results = enumerator.enumerate_pairs_lazy(
            [(a, b) for a in lib1 for b in acids], sort_reactants=False
        )
        expected = sorted(
            (f"{lib1[r.reactant_a]}_{acids[r.reactant_b]}", r.reaction_name, prod)
            for r in results
            for prod in r.products
        )
    assert sorted((r.name, r.reaction_name, r.product) for r in p2.records) == expected
    # the re-acylated piperazine is among the products
    assert DIACYL_PIPERAZINE in {canon(r.product) for r in p2.records}


def test_deprotect_matches_deprotect_smiles(acids, amines):
    p = ReactionPipeline(acids).react(amines, reaction_list=AMIDE).deprotect()
    for r in p.records:
        assert r.final == deprotect_smiles(r.product)
