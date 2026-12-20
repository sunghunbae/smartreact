import csv
import logging
import os
import sys
import time
from collections.abc import Iterator

from rdkit import Chem
from rdkit.Chem import QED, Descriptors, rdMolDescriptors

from smartreact import (
    KeyGenerator,
    ReactionEnumerator,
    clean_smiles,
    deprotect_smiles,
    get_deprotections,
    preprocess_smiles,
)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(message)s",
    datefmt="%H:%M:%S",
    stream=sys.stdout,
    force=True,
)

log = logging.getLogger("two_step")


from copy import deepcopy
from typing import Self, Any, Callable

logger = logging.getLogger(__name__)


class BBLibrary:
    """A simple wrapper for building-block libraries with SMILES and names."""
    def __init__(self, sdf_path: str, name_property: str = "_Name", fallback_prefix: str = "mol") -> None:
        """Read an SDF file and return ``{canonical_smiles: name}``.

        Parameters
        ----------
        sdf_path : str
            Path to the SDF file.
        name_property : str
            SDF property to use as building-block name.
            ``"_Name"`` reads the molecule title line in the SDF header.
        fallback_prefix : str
            Prefix for auto-generated names when the property is missing.
            Auto-names are ``"{prefix}_1"``, ``"{prefix}_2"``, etc.

        Returns
        -------
        dict[str, str]
            ``{canonical_smiles: name}``.  Duplicate SMILES (after
            canonicalization) keep the first name.
        """
        supplier = Chem.SDMolSupplier(str(sdf_path), sanitize=True, removeHs=True)
        library: dict[str, str] = {}
        auto_idx = 0
        for i, mol in enumerate(supplier):
            if mol is None:
                log.warning("Skipping molecule %d in %s: parse failed.", i, sdf_path)
                continue
            smi = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
            if not smi:
                continue
            name = ""
            if mol.HasProp(name_property):
                name = mol.GetProp(name_property).strip()
            if not name:
                auto_idx += 1
                name = f"{fallback_prefix}_{auto_idx}"
            if smi in library:
                log.warning(
                    "Duplicate SMILES %s: keeping '%s', discarding '%s'",
                    smi, library[smi], name,
                )
                continue
            library[smi] = name
        log.info(
            "Loaded %d molecules from %s (property='%s')",
            len(library), sdf_path, name_property,
        )
        self._library = deepcopy(library)


    def get_smiles(self) -> list[str]:
        """Returns a list of SMILES strings in the library."""
        return list(self._library.keys())

    def get_names(self) -> list[str]:
        """Returns a list of names corresponding to the SMILES."""
        return list(self._library.values())

    def get_library(self) -> dict[str, str]:
        """Returns the internal dictionary of {smiles: name}."""
        return deepcopy(self._library)

    def clean(self, label: str = "library") -> None:
        """Clean SMILES and return ``{cleaned_smiles: name}``.

        Uses ``clean_smiles()`` (salt strip, normalize, neutralize).
        If two raw SMILES clean to the same canonical form, the first
        name is kept.  Unparseable molecules are dropped with a warning.
        """
        cleaned: dict[str, str] = {}
        n_failed = 0
        for smi, name in self._library.items():
            c = clean_smiles(smi)
            if c is None:
                n_failed += 1
                log.warning("Dropped unparseable %s '%s': %s", label, name, smi)
                continue
            if c in cleaned:
                log.debug(
                    "Duplicate after cleaning in %s: '%s' and '%s' → same SMILES",
                    label, cleaned[c], name,
                )
                continue
            cleaned[c] = name
        if n_failed:
            log.info("%s: %d/%d molecules failed cleaning", label, n_failed, len(self._library))
        log.info("%s: %d → %d unique after cleaning", label, len(self._library), len(cleaned))
        self._library = cleaned


class ReactionPipeline:
    """A fluent workflow class for processing reaction data sequentially.

    Example usage:
    -------------
        raw_data = [1, -2, 3, 4, -5, 6]

        result = (
            ReactionPipeline(raw_data)
            .filter_items(lambda x: x > 0)
            .transform(lambda x: x * 10)
            .pipe(lambda items: sum(items), name="sum_all")
            .collect()
        )

        print(result)  # Output: 140
    """

    def __init__(self, data: Any, *, copy_on_step: bool = True) -> None:
        self._reactant_lib = deepcopy(data) if copy_on_step else data
        self._copy_on_step = copy_on_step
        self._history: list[str] = []
        self._self._property_columns = ["mw", "heavy_atoms", "rotatable_bonds", "tpsa", "qed"]


    def _next_state(self, new_data: Any, step_name: str) -> Self:
        """Helper to manage immutability and audit logging between steps."""
        next_instance = self.__class__(new_data, copy_on_step=self._copy_on_step)
        next_instance._history = [*self._history, step_name]
        return next_instance

    # --- Transformation Steps (Return Self) ---

    def filter_items(self, predicate: Callable[[Any], bool]) -> Self:
        """Filters internal data based on a condition."""
        logger.debug("Running step: filter_items")
        filtered = [item for item in self._reactant_lib if predicate(item)]
        return self._next_state(filtered, "filter_items")

    def deprotect(self, deprot_rules: list | None = None) -> Self:
        """Applies deprotection rules to each SMILES in the data."""
        logger.debug("Running step: deprotect")
        if deprot_rules is None:
            return self._next_state(self._reactant_lib, "deprotect (skipped)")
        deprotected = [
            deprotect_smiles(smi, deprotections=deprot_rules) or smi
            for smi in self._reactant_lib
        ]
        return self._next_state(deprotected, "deprotect")

    def react(self, reactant: dict[str, str], reaction_list: list[str], n_cores: int = -1, chunk_size: int = 1000, parallel: bool = True) -> Self:
        """Applies a function to each item in the data."""
        logger.debug("Running step: transform")
        
        # Precompute functional-group keys once for all molecules
        all_smiles = list(dict.fromkeys(list(self._reactant_lib) + list(reactant)))
        with KeyGenerator(n_cores=n_cores) as keygen:
            precomputed_keys = preprocess_smiles(all_smiles, keygen)
        log.info("Precomputed keys for %d unique molecules", len(precomputed_keys))

        def _pairs() -> Iterator[tuple[str, str]]:
            for a_smi in self._reactant_lib:
                for b_smi in reactant:
                    yield (a_smi, b_smi)

        total = len(self._reactant_lib) * len(reactant)
        log.info(
            "%d × %d = %s pairs  (chunk_size=%d, parallel=%s)", 
            len(self._reactant_lib), len(reactant),
            f"{total:,}", chunk_size, parallel,
        )

        with ReactionEnumerator(reaction_list=reaction_list, n_cores=n_cores) as enum2:
            for result in enum2.enumerate_pairs_lazy(
                pairs=_pairs(),
                parallel=parallel,
                clean_smiles=False,
                precomputed_keys=precomputed_keys,
                chunk_size=chunk_size,
                sort_reactants=False,
            ):
                n_hits += 1
                a_name = self._reactant_lib[result.reactant_a]
                b_name = reactant[result.reactant_b]
                compound_name = f"{a_name}_{b_name}"

                for product in result.products:
                    if deprot_rules is not None:
                        final = deprotect_smiles(
                            product, deprotections=deprot_rules,
                        )
                        if final is None:
                            final = product  # keep original on parse failure
                    else:
                        final = product
                    writer.writerow([
                        compound_name,
                        result.reactant_a, a_name,
                        result.reactant_b, b_name,
                        result.reaction_name,
                        product,
                        final if final != product else "",
                        *compute_properties(final),
                    ])
                    n_rows += 1

        log.info(
            "Enumeration: %d hits → %d product rows → %s",
            n_hits, n_rows, output_csv,
        )
        return n_hits, n_rows

        transformed = [func(item) for item in self._reactant_lib]
        return self._next_state(transformed, "transform")


    def write_csv(self, filename: str) -> Self:
        with open(filename, "w", newline="", encoding="utf-8") as fh:
            writer = csv.writer(fh)
            writer.writerow([
                "name", 
                "reactant_a", "reactant_a_name",
                "reactant_b", "reactant_b_name", 
                "reaction_name",
                "product",
                "deprotected",
                *self._property_columns,  # computed on the final (deprotected) structure
            ])
            # TODO
        return self


    def write_smi(self, filename: str) -> Self:
        with open(filename, "w", encoding="utf-8") as fh:
            for k,v in self._reactant_lib.items():
                fh.write(f"{k} {v}\n")
        return self

    
    def pipe(self, custom_step: Callable[[Any], Any], name: str | None = None) -> Self:
        """Escape hatch: allows injecting arbitrary external functions into the chain."""
        step_label = name or getattr(custom_step, "__name__", "custom_pipe")
        logger.debug(f"Running step: {step_label}")
        result = custom_step(self._reactant_lib)
        return self._next_state(result, step_label)

    # --- Terminal Operations (Return Final Output) ---

    def collect(self) -> Any:
        """Terminates the chain and returns the processed data."""
        return deepcopy(self._reactant_lib) if self._copy_on_step else self._reactant_lib

    @property
    def history(self) -> list[str]:
        """Returns the audit trail of executed steps."""
        return list(self._history)


    def _compute_properties(self) -> list:
        """Return ``[MW, heavy atoms, rotatable bonds, TPSA, QED]`` for a SMILES.

        Returns empty strings for every column if the SMILES cannot be parsed
        or a descriptor fails, so the CSV row is still written (and counted).
        """
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            log.warning("Property calculation skipped (unparseable): %s", smiles)
            return [""] * len(self._property_columns)
        try:
            return [
                round(Descriptors.MolWt(mol), 2),
                mol.GetNumHeavyAtoms(),
                rdMolDescriptors.CalcNumRotatableBonds(mol),
                round(rdMolDescriptors.CalcTPSA(mol), 2),
                round(QED.qed(mol), 3),
            ]
        except Exception as exc:  # report, never silently drop
            log.warning("Property calculation failed for %s: %s", smiles, exc)
            return [""] * len(self._property_columns)