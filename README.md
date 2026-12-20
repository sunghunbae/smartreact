## smartreact

[![CI](https://github.com/sunghunbae/smartreact/actions/workflows/test.yml/badge.svg)](https://github.com/sunghunbae/smartreact/actions/workflows/test.yml)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![Python](https://img.shields.io/badge/python-3.10%2B-blue)](https://www.python.org/)

Enumerate forward synthesis products at scale. Every prediction is tied to a named, chemically grounded reaction template.

### Installation

Only RDKit is pulled in as a runtime dependency.

```bash
git clone https://github.com/sunghunbae/smartreact.git
cd smartreact
pip install .
```

### Quick Start

```python
from smartreact import ReactionEnumerator

enumerator = ReactionEnumerator()

# Suzuki coupling: bromobenzene + phenylboronic acid
results = enumerator.enumerate_pair("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1")

for result in results:
    print(f"Reaction: {result.reaction_name}")
    print(f"Reactants: {result.reactant_a} + {result.reactant_b}")
    print(f"Products: {result.products}")
```

See [`examples/preprocessing_pipeline.ipynb`](examples/preprocessing_pipeline.ipynb) for more detailed examples.

### Usage

The `ReactionEnumerator` class generates products from reactant pairs using curated SMARTS templates. It uses SMARTS-RX functional group keys to filter compatible reactant pairs before applying reactions.

#### Single Pair

```python
from smartreact import ReactionEnumerator

enumerator = ReactionEnumerator()

# Or restrict to a specific subset of reactions
enumerator = ReactionEnumerator(reaction_list=["suzuki", "amide_coupling", "snar_amine"])

results = enumerator.enumerate_pair("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1")

# Pass clean_smiles=True to standardize SMILES before enumeration if desired
results = enumerator.enumerate_pair("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1", clean_smiles=True)

# By default reactant_a and reactant_b are sorted. Pass sort_reactants=False to keep the input order.
results = enumerator.enumerate_pair("c1ccc(B(O)O)cc1", "c1ccc(Br)cc1", sort_reactants=False)
```

#### Custom Reaction SMARTS

When no bundled template covers a reaction you need, provide your own SMARTS
via `custom_reactions`.  Custom reactions bypass the Key-based template index
and are tried against every reactant pair in both orientations:

```python
from smartreact import ReactionEnumerator

custom = {
    "n_alkylation": "[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]",
}

# Custom + bundled (default): custom reactions supplement bundled templates.
with ReactionEnumerator(custom_reactions=custom) as enumerator:
    results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    for r in results:
        print(r.reaction_name, r.products)

# Custom-only: pass reaction_list=[] to skip all bundled templates.
with ReactionEnumerator(custom_reactions=custom, reaction_list=[]) as enumerator:
    results = enumerator.enumerate_pair("NC1=CC=C(P(C)(C)=O)C=C1OC", "BrCC#C")
    # → only n_alkylation fires

# Custom + specific bundled: combine with a subset of the 37 bundled reactions.
with ReactionEnumerator(custom_reactions=custom, reaction_list=["suzuki"]) as enumerator:
    results = enumerator.enumerate_pair("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1")
    # → suzuki (bundled) + n_alkylation (custom, if it matches)
```

Invalid SMARTS raise `ValueError` at construction time.

Here are starter recipes for common reactions not in the bundled set:

| Name | SMARTS | Description |
| --- | --- | --- |
| n_alkylation | `[NX3;H1,H2:1].[C:2][Br,Cl,I]>>[N:1][C:2]` | Amine + alkyl halide → N-alkylated |
| s_alkylation | `[SX2;H1:1].[C:2][Br,Cl,I]>>[S:1][C:2]` | Thiol + alkyl halide → thioether |
| epoxide_aminolysis | `[NX3;H1,H2:1].[C:2]1[O:3][C:4]1>>[N:1][C:2][C:4][O;H1:3]` | Amine + epoxide → amino alcohol |
| carbamate_formation | `[O;H1:1].[N:2]=[C:3]=[O:4]>>[O:1][C:3](=[O:4])[N:2]` | Alcohol + isocyanate → carbamate |
| thiourea_formation | `[NX3;H1,H2:1].[N:2]=[C:3]=[S:4]>>[N:1][C:3](=[S:4])[N:2]` | Amine + isothiocyanate → thiourea |
| grignard_aldehyde | `[C;H1:1]=O.[Mg][C:2]>>[C:1]([OH])[C:2]` | Aldehyde + RMgX → secondary alcohol |
| thiol_michael | `[SX2;H1:1].[C:2]=[C:3][C:4]=[O:5]>>[S:1][C:2][C:3][C:4]=[O:5]` | Thiol + enone → 1,4-addition |
| wittig | `[C;H1:1]=[O:2].[C:3]=[P]>>[C:1]=[C:3]` | Aldehyde + ylide → alkene |
| knoevenagel | `[C;H1:1]=O.[C;H2:2]([C:3]=[O:4])[C:5]=[O:6]>>[C:1]=[C:2]([C:3]=[O:4])[C:5]=[O:6]` | Aldehyde + active methylene |
| schiff_base | `[NX3;H2:1].[C;H1:2]=O>>[N:1]=[C:2]` | Primary amine + aldehyde → imine |
| hydrazone | `[NH2:1][N:2].[CH1:3]=O>>[N:1](/[N:2])=[C:3]` | Hydrazine/hydrazide + aldehyde |
| oxime | `[NH2:1][OH:2].[C:3]=O>>[N:1]([OH:2])=[C:3]` | Hydroxylamine + carbonyl → oxime |
| paal_knorr_pyrrole | `[C:1](=O)[C:2][C:3][C:4](=O).[NH2:5]>>[C:1]1=[C:2][C:3]=[C:4][N:5]1` | 1,4-Diketone + amine → pyrrole |
| benzimidazole | `[NH2:1]c1ccccc1[NH2:2].[C;H1:3]=O>>[N:1]1c2ccccc2[N:2]=[C:3]1` | *o*-Phenylenediamine + aldehyde |
| pyrazole | `[C:1](=O)[CH2:2][C:3](=O).[NH2:4][NH2:5]>>[C:1]1=[C:2][C:3]=[N:4][N:5]1` | 1,3-Diketone + hydrazine → pyrazole |
| acyl_chloride_ester | `[O;H1:1].[C:2](=[O:3])Cl>>[O:1][C:2]=[O:3]` | Alcohol + acyl chloride → ester |
| sulfonate_ester | `[O;H1:1].[S:2](=[O:3])(=[O:4])Cl>>[O:1][S:2](=[O:3])=[O:4]` | Alcohol + sulfonyl chloride → sulfonate |
| sufex_sulfonamide | `[NX3;H1,H2:1].[S:2](=[O:3])(=[O:4])F>>[N:1][S:2](=[O:3])=[O:4]` | Amine + sulfonyl fluoride (SuFEx) |

See the [examples/preprocessing_pipeline](examples/preprocessing_pipeline.ipynb) notebook for validated demonstrations of each.

#### Available Reactions

`reaction_list` accepts any subset of the 37 bundled reaction names:

```python
from smartreact import available_reactions, print_reactions

names = available_reactions()  # ['amide_coupling', 'amine_acetylation', ..., 'williamson']
print_reactions()  # name, template count and reactant families (e.g. suzuki: X + Boronate, Boronic)
print_reactions(detailed=True)  # also lists the exact SMARTS-RX categories of each reactant
```

The 37 reactions with their SMARTS-RX reactant families:

| Reaction | Templates | Reactant 1 | Reactant 2 |
| --- | ---: | --- | --- |
| amide_coupling | 288 | Acid, Thioacid | Amine |
| amine_acetylation | 720 | AcidX | Amine |
| amine_sulfonation | 432 | Sulfonyl | Amine |
| ART | 12 | X | Boronate |
| B-H | 1584 | X | Amine |
| C_C_decarboxylation | 220 | Acid, Ester | X |
| chan_lam | 333 | Amine, NitrogenHeterocycle | Boronate, Boronic |
| cross_electrophile_coupling | 196 | X | X |
| deoxygenative_coupling | 120 | X | Alcohol |
| ester_schotten_baumann | 260 | AcidX | Alcohol, Phenol |
| ester_sulfonic_schotten_baumann | 130 | Sulfonyl | Alcohol, Phenol |
| esterification | 104 | Acid, Thioacid | Alcohol, Phenol |
| heck | 44 | X | Alkene/MichaelAcceptor |
| horner_wadsworth_emmons | 8 | Phosphate | Aldehyde |
| imidazole_condensation_acid | 60 | Acid | Amine |
| imidazole_condensation_amine | 60 | Aldehyde | Amine |
| imidazole_Xketone_synthesis | 10 | XKetone | Amidine |
| mitsunobu | 60 | Phenol, Thiophenol | Alcohol |
| negishi_batch | 44 | X | Metals |
| negishi_insitu | 176 | X | X |
| oxadiazole_condensation | 8 | Acid | Hydrazine, HydroxyAmidine |
| pinacolatoborylation | 1 | Boronate | Alkene/MichaelAcceptor |
| reductive_amination_aldehyde | 144 | Aldehyde | Amine |
| reductive_amination_ketone | 252 | Ketone | Amine |
| sn2_nheterocycle | 16 | X | NitrogenHeterocycle |
| snar_alcohol | 468 | X | Alcohol, Phenol |
| snar_amine | 864 | X, XF | Amine |
| snar_thiol | 468 | X | Thiol, Thiophenol |
| sonogashira | 90 | Mesylate, X | Alkyne |
| suzuki | 264 | X | Boronate, Boronic |
| tetrazole_synthesis | 4 | Azide | Nitrile |
| triazole_synthesis_1 | 2 | Azide | Alkyne |
| triazole_synthesis_2 | 12 | Hydrazine | IsoCyanate, Nitrile, ThioisoCyanate |
| ullmann_phenol | 132 | X | Phenol |
| ullmann_X | 1936 | X | X |
| urea_formation | 144 | IsoCyanate | Amine |
| williamson | 104 | Alcohol, Phenol | X |

#### Batch Processing

```python
from smartreact import ReactionEnumerator

pairs = [
    ("c1ccc(Br)cc1", "c1ccc(B(O)O)cc1"),
    ("c1ccc(I)cc1", "CCN"),
    ("CC(=O)O", "CCNC"),
]

if __name__ == "__main__":
    # The context manager shuts the worker pools down on exit
    with ReactionEnumerator(n_cores=8) as enumerator:
        # Returns a list — all results held in memory at once
        results = enumerator.enumerate_pairs(pairs, parallel=True)

        # Pass clean_smiles=True to standardize SMILES before enumeration if desired
        results = enumerator.enumerate_pairs(pairs, parallel=True, clean_smiles=True)

    for result in results:
        products_str = ", ".join(result.products)
        print(f"{result.reaction_name}: {result.reactant_a} + {result.reactant_b} -> {products_str}")
```

> **Note on multiprocessing.** `parallel=True` (and `KeyGenerator(n_cores>1)`) uses
> worker processes. With the `spawn` or `forkserver` start method — the default on
> macOS, Windows and Python 3.14+ on Linux — every worker re-imports your script, so
> scripts must keep the parallel calls under `if __name__ == "__main__":`. Without the
> guard, smartreact raises a `RuntimeError` in the workers (surfacing as
> `BrokenProcessPool`). Interactive sessions (Jupyter, Databricks notebooks) need no guard.

#### Large-Scale / Memory-Efficient Processing

For large datasets, use `enumerate_pairs_lazy` to stream results without
materialising everything in memory.  Pairs are processed in chunks of
`chunk_size` (default 50 000); peak memory scales with the chunk, not the
total input.

```python
from smartreact import ReactionEnumerator

# pairs can be a generator — it is never fully materialised
def pair_generator():
    ...

if __name__ == "__main__":
    with ReactionEnumerator(n_cores=8) as enumerator:
        for result in enumerator.enumerate_pairs_lazy(pair_generator(), parallel=True):
            print(result.reaction_name, result.products)

        # Tune chunk_size to trade memory for fewer key-classification calls
        for result in enumerator.enumerate_pairs_lazy(pairs, parallel=True, chunk_size=10_000):
            ...
```

#### Key Classification

```python
from smartreact import KeyGenerator

keygen = KeyGenerator()
result = keygen.classify("c1ccc(Br)cc1")
cats, subs, subsubs = result.categories()
print(cats, subs, subsubs)
```

#### Post-Enumeration Deprotection

Vendor building blocks often carry protecting groups (Boc, Fmoc, TBDMS, etc.)
that survive reaction conditions. The recommended workflow is:

1. **Enumerate** reactions with the protected building blocks
2. **Deprotect** the products afterwards to unmask the final functional groups

`deprotect_smiles` lives in its own `smartreact.deprotection` module (also
available from the package root) and uses 23 of the 25 built-in RDKit
`rdDeprotect` rules plus 13 custom rules for thiol, carboxylic-acid ester, and
additional amine/alcohol groups. The built-in N-acetyl and N-benzoyl amine
rules are left out by default because they would also cleave amides formed by
the enumerated reaction (e.g. `amide_coupling` with acetic or benzoic acid);
use `get_deprotections(include_n_acyl=True)` to turn them back on.

```python
from smartreact import ReactionEnumerator, deprotect_smiles, get_deprotections

# Enumerate with protected building blocks
with ReactionEnumerator(n_cores=4) as enumerator:
    results = enumerator.enumerate_pair(
        "O=C(OC(C)(C)C)Nc1ccc(Br)nc1",  # Boc-protected amine + aryl bromide
        "c1ccc(B(O)O)cc1",               # phenylboronic acid
    )

# Post-enumeration: deprotect the products
for r in results:
    deprotected = [deprotect_smiles(p) for p in r.products]
    print(r.reaction_name, deprotected)

# Standalone deprotection
deprotect_smiles("O=C(OC(C)(C)C)Nc1ccc(-c2ccccc2)nc1")  # Boc → free amine

# Inspect the full rule set
for d in get_deprotections():
    print(d.deprotection_class, d.abbreviation, d.full_name)
```

The custom rules cover protecting groups absent from RDKit's defaults:

| Class | Groups |
| --- | --- |
| Thiol | Trt (trityl), Acm (acetamidomethyl), StBu (tert-butylthio), PMB |
| Acid (ester) | tBu, Me, Et, Bn (skips carbamates like Boc/Cbz) |
| Amine | Alloc (allyloxycarbonyl), Ns (nosyl), Troc |
| Alcohol | TBDPS (tert-butyldiphenylsilyl), Allyl |

See the [examples/preprocessing_pipeline](examples/preprocessing_pipeline.ipynb) notebook for a full walkthrough.

#### Multi-Step Pipelines (`ReactionPipeline`)

`smartreact.pipeline` chains reaction, deprotection and filter steps on named
building-block libraries and keeps the provenance of every product.

* `BBLibrary` reads a `{canonical_smiles: name}` library from an SDF file
  (names from any SDF property) or, with `BBLibrary.from_smiles()`, from a
  `.smi` file. `.clean()` returns a cleaned copy.
* `ReactionPipeline` runs the steps. Each step returns a **new** pipeline, so
  intermediate results can be reused and inputs are never modified. The
  products of one `react()` step are the first reactants of the next.

```python
import logging

from rdkit import Chem
from smartreact.pipeline import BBLibrary, ReactionPipeline

logging.basicConfig(level=logging.INFO)  # optional: one summary line per step

if __name__ == "__main__":  # required in scripts when n_cores > 1
    acids = BBLibrary("/data/bb/acids.sdf", name_property="ID").clean("acids")
    amines = BBLibrary.from_smiles("/data/bb/amines.smi").clean("amines")

    result = (
        ReactionPipeline(acids)
        .react(amines, reaction_list=["amide_coupling"])  # acids x amines
        .deprotect()   # e.g. Boc removed from the amide products
        .unique()      # one record per deprotected structure
        .react(amines, reaction_list=["snar_amine"], n_cores=8)
        .deprotect()
        .unique()
        .filter(lambda smi, name: Chem.MolFromSmiles(smi).GetNumHeavyAtoms() <= 35,
                name="heavy_atoms<=35")
        .write_csv("/data/out/products.csv")  # provenance + MW, TPSA, QED, ...
        .write_sdf("/data/out/products.sdf")  # same columns as SD properties
        .write_smi("/data/out/products.smi")
    )
    print(result)          # ReactionPipeline(n=..., records=..., steps=...)
    print(result.history)  # ['react(amide_coupling)', 'deprotect', 'unique', ...]
    library = result.to_dict()  # {smiles: name}
```

Product names join the reactant names, e.g. `FNic_BocPip_morpholine` for the
product of acid `FNic`, then amine `BocPip`, then amine `morpholine`.

| Method | What it does |
| --- | --- |
| `react(partner, reaction_list, *, n_cores, unique=True, ...)` | Enumerate current library x `partner`; keeps one record per product unless `unique=False` |
| `deprotect(deprotections=None)` | Remove protecting groups from the library and the records |
| `unique()` | Keep one record per final structure, e.g. after `deprotect()` merges products |
| `filter(predicate, name)` | Keep molecules where `predicate(smiles, name)` is true |
| `pipe(step, name)` | Apply any `step(library) -> {smiles: name}` function |
| `write_csv(path, *, properties=True)` | One row per product record, with molecular properties |
| `write_sdf(path, *, properties=True)` | Same records as `write_csv`: final structures (2D) titled by name, every CSV column as an SD property |
| `write_smi(path, *, delimiter=" ", header=False)` | `SMILES name` lines, readable with `BBLibrary.from_smiles()` |
| `to_dict()`, `records`, `history` | Current library, `ProductRecord`s of the last `react()`, and step labels |

The output methods return the same pipeline, so they can sit anywhere in the
chain. Use absolute output paths; relative ones log a warning. See the
[examples/reaction_pipeline](examples/reaction_pipeline.ipynb) notebook for a
runnable walkthrough.

#### Preprocessing Molecule Libraries

When each molecule appears in many pairs — for example when enumerating all
pairwise combinations of a compound library — it is wasteful to re-classify the
same molecule for every pair.  `preprocess_smiles` classifies each molecule once
and returns a mapping that can be reused across all enumeration calls.

```python
from smartreact import ReactionEnumerator, KeyGenerator
from smartreact.preprocessing import preprocess_smiles, save_preprocessed, load_preprocessed

keygen = KeyGenerator(n_cores=8)
library = ["c1ccc(Br)cc1", "c1ccc(B(O)O)cc1", "CC(=O)O", ...]

# Classify once.  Pass clean_smiles=True to standardize SMILES first
# (removes isotopes, strips salts/solvents, neutralizes charges, etc.).
keys_map = preprocess_smiles(library, keygen, clean_smiles=True)

# Optionally persist to disk and reload later
save_preprocessed(keys_map, "preprocessed.csv")
keys_map = load_preprocessed("preprocessed.csv")

# Pass precomputed keys — no re-classification happens during enumeration
enumerator = ReactionEnumerator(n_cores=8)
from itertools import combinations
pairs = list(combinations(library, 2))
results = enumerator.enumerate_pairs(pairs, precomputed_keys=keys_map)
```

Any SMILES not present in `keys_map` are classified on-the-fly as a fallback.

### Key Concepts

- **Parallelization**: Multi-core processing via `n_cores`. Use `parallel=True` in `enumerate_pairs()` / `enumerate_pairs_lazy()` and set `n_cores=-1` for all available cores.
- **Memory-efficient streaming**: `enumerate_pairs_lazy()` processes pairs in fixed-size chunks and yields results incrementally, keeping peak memory proportional to `chunk_size` rather than the total input size.
- **Preprocessing**: `preprocess_smiles()` classifies each molecule once and returns a `dict[str, set[str]]` that can be passed to `enumerate_pairs(precomputed_keys=...)`. This is most useful when the same molecules appear in many pairs, e.g. when enumerating all pairwise combinations of a library.
- **SMILES standardization**: All enumeration methods and `preprocess_smiles` accept `clean_smiles=True` to normalize SMILES before processing (removes isotopes, strips salts/solvents, neutralizes charges, keeps the largest fragment).
- **Reaction Selection**: All 37 available reaction types are used by default. Pass a custom list to restrict enumeration to specific reactions, e.g. `reaction_list=["suzuki", "amide_coupling"]`.
- **Result Format**: `ReactionResult` objects with `reactant_a`, `reactant_b` (sorted alphabetically by default, or in input order with `sort_reactants=False`), `reaction_name`, and `products` (canonical SMILES).

> **Note on RDKit logging.** Importing `smartreact` silences RDKit's C++ log channel (`rdApp.*`) process-wide via `RDLogger.DisableLog`. This keeps batch enumeration from flooding stderr when parsing unreliable inputs, but it also mutes RDKit warnings produced by *other* code in the same process. If you need RDKit's warnings, re-enable them after import with `RDLogger.EnableLog("rdApp.*")`.

#### Input Format Conversion

Molecules in InChI or SDF format can be converted to SMILES before enumeration:

```python
from smartreact import to_smiles, read_sdf_file

# InChI to SMILES
smi = to_smiles("InChI=1S/C6H6/c1-2-4-6-5-3-1/h1-6H")  # -> "c1ccccc1"

# SDF mol block to SMILES
smi = to_smiles(mol_block, fmt="sdf")

# Auto-detect format
smi = to_smiles(input_string)  # detects InChI, SDF, or SMILES

# Load a multi-molecule SDF file as a SMILES list
library = read_sdf_file("compounds.sdf")
```

### Contributing

Contributions are welcome — bug reports, feature requests, documentation fixes, and new reaction templates. See [`CONTRIBUTING.md`](CONTRIBUTING.md) for the development workflow, code style, and guidance on adding reaction templates.

Authors and maintainers are listed in [`AUTHORS.md`](AUTHORS.md).

### Citation

If you use `smartreact` in your work, please cite the preprint: [doi.org/10.26434/chemrxiv.15006435](https://doi.org/10.26434/chemrxiv.15006435/v1)

### License

Apache-2.0
