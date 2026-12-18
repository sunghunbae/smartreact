from __future__ import annotations

import csv
import io
import logging
import sys
import textwrap
from collections.abc import Iterable
from dataclasses import dataclass, field
from importlib.resources import files
from typing import Literal, TextIO

from .types import ReactionTemplate

logger = logging.getLogger(__name__)

_DATA = files("smartreact") / "data"


def load_templates(
    reaction_list: Literal["all"] | Iterable[str],
) -> list[ReactionTemplate]:
    """
    Load and filter reaction templates from the bundled template file.

    Required columns: reaction_name, template_id, reaction_template, reactant_categories.
    """
    text = (_DATA / "templates.txt").read_text(encoding="utf-8")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")

    required = {"reaction_template", "reactant_categories", "reaction_name", "template_id"}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError("Templates file must contain columns: " + ", ".join(sorted(required)))

    if reaction_list != "all":
        if isinstance(reaction_list, str):
            raise ValueError("reaction_list must be 'all' or an iterable of reaction names.")
        selected = set(reaction_list)
    else:
        selected = None

    templates: list[ReactionTemplate] = []
    for row in reader:
        rn = row["reaction_name"]
        if selected is not None and rn not in selected:
            continue
        raw = row["reactant_categories"]
        if "." not in raw:
            logger.error(
                "Skipping template %r: reactant_categories %r has no '.' separator.", rn, raw
            )
            continue
        left, right = raw.split(".", 1)
        templates.append(
            ReactionTemplate(
                smarts=row["reaction_template"],
                reactant_categories=(left.strip(), right.strip()),
                name=rn,
                template_id=int(row["template_id"]),
            )
        )

    if not templates:
        raise ValueError("No usable reaction templates after filtering.")

    return templates


@dataclass
class _ReactionSummary:
    n_templates: int = 0
    # Level 3 SMARTS-RX keys accepted as the first / second reactant.
    categories: tuple[set[str], set[str]] = field(default_factory=lambda: (set(), set()))


def _sorted(names: Iterable[str]) -> list[str]:
    return sorted(names, key=str.lower)


def _reaction_summaries() -> dict[str, _ReactionSummary]:
    """Summarise the bundled templates per reaction name, sorted by name."""
    summaries: dict[str, _ReactionSummary] = {}
    for t in load_templates(reaction_list="all"):
        s = summaries.setdefault(t.name, _ReactionSummary())
        s.n_templates += 1
        for side, category in zip(s.categories, t.reactant_categories, strict=True):
            side.add(category)
    return {name: summaries[name] for name in _sorted(summaries)}


def available_reactions() -> list[str]:
    """Return the names of all bundled reactions, sorted alphabetically (case-insensitive).

    Any subset of these names can be passed as ``reaction_list`` to
    :class:`~smartreact.ReactionEnumerator` or :func:`load_templates`.
    """
    return list(_reaction_summaries())


def print_reactions(file: TextIO | None = None, detailed: bool = False) -> None:
    """Print every bundled reaction with its template count and reactant categories.

    By default the reactant columns list the Level 1 SMARTS-RX families (e.g.
    ``X``, ``Amine``, ``Boronate``) the templates accept for each reactant.
    With ``detailed=True`` each reaction is followed by the exact Level 3
    categories (e.g. ``X-Bromide_Het5``) that templates match against.

    Args:
        file: Stream to write to (default: ``sys.stdout``).
        detailed: Also list the Level 3 categories for each reactant.
    """
    from .keygen import load_rules  # deferred: compiles the SMARTS-RX rules

    out = sys.stdout if file is None else file
    family = {rule.subsubcategory: rule.category for rule in load_rules()}
    summaries = _reaction_summaries()

    rows: list[tuple[str, str, str, str]] = [("reaction", "templates", "reactant 1", "reactant 2")]
    for name, s in summaries.items():
        first, second = (
            ", ".join(_sorted({family.get(c, c) for c in side})) for side in s.categories
        )
        rows.append((name, str(s.n_templates), first, second))
    widths = [max(len(row[i]) for row in rows) for i in range(3)]

    for i, (name, n, first, second) in enumerate(rows):
        print(
            f"{name:<{widths[0]}}  {n:>{widths[1]}}  {first:<{widths[2]}}  {second}".rstrip(),
            file=out,
        )
        if detailed and i > 0:
            labels = ("reactant 1", "reactant 2")
            for label, side in zip(labels, summaries[name].categories, strict=True):
                print(
                    textwrap.fill(
                        ", ".join(_sorted(side)),
                        width=100,
                        initial_indent=f"    {label}: ",
                        subsequent_indent=" " * 16,
                        break_on_hyphens=False,
                    ),
                    file=out,
                )
    total = sum(s.n_templates for s in summaries.values())
    print(f"{len(summaries)} reactions, {total} templates", file=out)


__all__ = ["available_reactions", "load_templates", "print_reactions"]
