# Changelog for smartreact

This follows the guideline on [keep a changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `smartreact.pipeline` module for chained, multi-step enumeration on named building-block libraries (import from `smartreact.pipeline`):
  - `BBLibrary`: a read-only `{canonical_smiles: name}` mapping read from an SDF file (names from any SDF property, generated names when missing). `BBLibrary.from_smiles()` reads a `.smi` file (whitespace or custom delimiter, column choice, optional header, `#` comments). `from_dict()` wraps an existing mapping. `clean()` returns a new cleaned library
  - `ReactionPipeline`: an immutable pipeline. Each step returns a new pipeline: `react()`, `deprotect()`, `unique()`, `filter()` and `pipe()`. `react()` caches functional-group keys across steps, supports `n_cores`, and keeps one record per unique product by default (`unique=False` keeps every route, e.g. both pair orientations or several reactions). `unique()` keeps one record per final structure, e.g. after `deprotect()` merges products. `write_csv()` writes provenance plus MW, heavy atoms, rotatable bonds, TPSA and QED computed on the final structures. `write_sdf()` writes the same records as an SDF file: the final structures (2D), titled by compound name, with every CSV column as an SD property. `write_smi()` writes `SMILES name` lines. `to_dict()`, `records` and `history` give the current library, the product records and the step labels
  - `ProductRecord` dataclass and `compute_properties()`
- `examples/reaction_pipeline.ipynb` notebook demonstrating `BBLibrary` and `ReactionPipeline`, and a README section on multi-step pipelines
- `include_n_acyl` argument on `get_deprotections()` and the `N_ACYL_RULES` constant
- `sort_reactants` argument (default `True`) on `ReactionEnumerator.enumerate_pair`, `products_for_pair`, `enumerate_pairs` and `enumerate_pairs_lazy`. With `sort_reactants=False`, `reactant_a` and `reactant_b` of each result keep the order of the input pair, so a caller can supply reactants in a deterministic order. The default behaviour is unchanged.
- CI test matrix running the test suite with pip on Python 3.10, 3.11, 3.12, 3.13 and 3.14. Python 3.14 is the first release whose Linux default start method is `forkserver`
- `available_reactions()` returns the sorted names of the 37 bundled reactions, ready to use as `reaction_list`. `print_reactions()` prints each name with its number of templates and the SMARTS-RX families accepted for each reactant. `print_reactions(detailed=True)` also lists the exact Level 3 categories
- `smartreact.deprotection` module: `deprotect_smiles()` removes common protecting groups from SMILES using the built-in RDKit `rdDeprotect` rules (23 of 25 by default, see Changed) plus 13 custom rules for thiol (Trt, Acm, StBu, PMB), carboxylic-acid ester (tBu, Me, Et, Bn — skip carbamates), amine (Alloc, Ns, Troc) and alcohol (TBDPS, Allyl) groups. Importable as `from smartreact import deprotect_smiles` or `from smartreact.deprotection import deprotect_smiles`. Designed as a **post-enumeration** step: enumerate reactions with the protected building blocks, then deprotect the products. `get_deprotections()` returns the full rule set
- `custom_reactions` parameter on `ReactionEnumerator`: a `{name: smarts}` dict of user-defined reaction SMARTS. Custom reactions bypass the Key-based template index and are tried against every pair in both orientations, supplementing (not replacing) bundled templates. Invalid SMARTS raise `ValueError` at construction. README includes 8 starter recipes (N-/S-alkylation, epoxide aminolysis, carbamate formation, thiol Michael, Wittig, Knoevenagel, acyl chloride ester)
- Full reaction table with reactant categories added to the README
- `examples/preprocessing_pipeline.ipynb` notebook: full pipeline walkthrough (clean → classify → enumerate → deprotect products → custom SMARTS)

### Changed

- `get_deprotections()` and `deprotect_smiles()` no longer apply RDKit's N-acetyl and N-benzoyl amine rules by default. After enumeration those rules cannot tell a protecting group from an amide that the reaction has just formed, so they reverted `amide_coupling` products of acetic or benzoic acids (`CCNC(C)=O` became `CCN`). The default rule set is now 23 built-in plus 13 custom rules. Use `get_deprotections(include_n_acyl=True)` for the previous behaviour

### Fixed

- Parallel enumeration (`parallel=True`) under the `spawn` and `forkserver` start methods, the default on macOS, Windows and Python 3.14+ on Linux. A script without an `if __name__ == "__main__":` guard used to hang forever (`spawn`) or die with a bare `BrokenPipeError` (`forkserver`). It now fails fast with a `RuntimeError` that names the missing guard
- Worker pools are now created with only the reaction list. Each worker rebuilds the templates and key-pair index itself (about 0.1 s) instead of receiving about 4.9 MB of pickled templates. That payload was also why the parent blocked forever under `spawn` when a worker died during startup. With `fork`, or when `ReactionEnumerator.templates` is replaced after construction, the templates are still passed directly
- A worker pool that breaks (`BrokenExecutor`) is now shut down before it is discarded, so its processes and semaphores are no longer leaked
- The README batch and streaming examples now use an `if __name__ == "__main__":` guard and a `with ReactionEnumerator(...)` block, and the README explains when the guard is needed

## [2.0.1] 2026-09-23

### Fixed

- Products that survived `MolToSmiles` during enumeration but failed `MolFromSmiles` on re-parsing. Two template families could write them. Both are now constrained on the reactant side. No valid product is lost and the template count is unchanged at 9,770
- `horner_wadsworth_emmons`: the new alkene could be formed at a ring CH, leaving that carbon with five bonds. All 8 templates now require the carbon carrying the phosphate oxygen not to be a ring CH.
- `imidazole_Xketone_synthesis`: an amidine whose nitrogens were already substituted gave a 1,3-disubstituted imidazolium written without its formal charge. All 10 templates now require both amidine nitrogens to be unsubstituted

## [2.0.0] 2026-08-05

### Added

- `negishi_insitu`, 176 templates covering the one-pot variant in which an aliphatic halide or triflate is zincated in situ, so both coupling partners are supplied as halides and no organozinc reagent is needed. Note that it overlaps `cross_electrophile_coupling`, which forms the same bond from the same substrate classes — pairs matched by both reactions now yield the same product under two reaction names

### Fixed

- `deoxygenative_coupling` and `cross_electrophile_coupling` no longer carry the reactant's configuration into the product at the reacting carbon. Both are Ni/photoredox couplings that break the bond homolytically and pass through a planar alkyl radical, so that centre is racemised — which is what makes the enantioconvergent variants of these reactions possible. The reacting carbon is now marked so RDKit discards its configuration: 120 of 120 `deoxygenative_coupling` templates at the carbinol carbon, and 52 of 196 `cross_electrophile_coupling` templates at whichever of the two coupling carbons is aliphatic (the remaining 144 couple two aromatic carbons and have no stereocentre to lose). Stereocentres elsewhere in the molecule are untouched, matching the chirality transfer reported for these reactions
- Williamson products now have the correct configuration at the halide carbon. Williamson is an SN2 displacement of the halide, so that carbon inverts while the alkoxide carbon — whose C–O bond is never broken — is retained. Both were previously retained. All 104 williamson templates now mark the halide carbon (atom map 4) as inverted relative to the input; the alkoxide carbon is deliberately left unmarked. Verified against two reference outcomes: butan-1-ol + (S)-2-bromooctane gives (R)-2-butoxyoctane, and (S)-octan-2-ol + iodomethane gives (S)-2-methoxyoctane
- Mitsunobu products now have the correct configuration at the carbinol carbon. The reaction proceeds by backside attack, so that centre inverts, but the templates left it unmarked and RDKit's default is to carry the reactant's configuration through unchanged — every stereodefined Mitsunobu product was the wrong enantiomer. All 60 mitsunobu templates now mark the centre as inverted relative to the input, so both input enantiomers are handled by the same template and an undefined centre stays undefined. No products are gained or lost; only their stereochemistry changes

### Changed

- **Breaking:** `negishi` is renamed `negishi_batch`. Its 44 templates are unchanged, but they always required a preformed organozinc reactant, which the new name makes explicit. `reaction_list=["negishi"]` must become `reaction_list=["negishi_batch"]`
- 191 templates revised upstream across `chan_lam` (9), `imidazole_Xketone_synthesis` (10), `imidazole_condensation_acid` (60), `imidazole_condensation_amine` (60), `reductive_amination_ketone` (36) and `sn2_nheterocycle` (16) — mostly tighter atom environments and aromatic/aliphatic corrections. No other reaction's templates change
- The `example` column was regenerated upstream for 1,316 rows across 10 reactions. Examples are illustrative only and do not affect enumeration; the refreshed ones are more accurate, reproducing their own template in every row sampled
- Reaction templates updated with the inert `;!$([a3])` qualifier removed (11,848 occurrences across 2,368 templates). `[a3]` means "aromatic *and* isotope 3", which no realistic molecule satisfies
- The same qualifier removed from 18 SMARTS-RX definitions in `src/smartreact/data/keys.txt` (84 occurrences), keeping the keys consistent with the templates derived from them
- Removing that qualifier does not itself change key classification or enumeration results: verified identical over the 1,000 public case-study building blocks and all 499,500 of their pairs. The stereochemistry fixes above do change enumeration output

## [1.1.0] 2026-07-28

### Added

- `build_template_index` and `candidate_templates` for looking up applicable reaction templates from a reactant pair's key sets

### Changed

- `ReactionEnumerator` selects templates through the new index instead of scanning the full template library for every reactant pair
- Each unique SMILES is parsed once per call rather than once per pair occurrence, and parallel workers receive pre-parsed molecules restricted to the molecules their own batch references
- Enumeration results and their ordering are unchanged

## [1.0.0] 2026-06-08

### Added

- Initial release of smartreact
