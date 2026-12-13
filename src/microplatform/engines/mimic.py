"""miMic as an engine: "Find bacteria that differ between groups".

Runs the authors' ``apply_mimic`` unchanged, fed from the shared ``Dataset``
(see docs/tool-inputs.he.md). The adapter:

- ``processed`` = ``Dataset.features`` for the labelled samples. miMic's own
  preprocessing is ``MIPMLP.preprocess(raw, taxnomy_group="sub PCA")``, which is
  exactly our canonical setting, so this is what miMic would compute itself
  (tests/test_reproduction.py proves the results are identical).
- ``tag`` = the labels as a one-column table. Binary labels are coded 0/1,
  because miMic compares ``tag == 0`` with ``tag == 1`` and crashes on words.
- the test follows the label type: binary → "man" (Mann-Whitney), continuous →
  "corr" (Spearman). Categorical labels are refused: in mimic-da 1.0.1 the
  "category" mode crashes ("'numpy.ndarray' object has no attribute 'unique'").
- taxa that have the same value in every sample miMic receives, to within the computer's rounding
  error, are left out first (``drop_constant_features``, recorded): a taxon that never changes
  cannot be tested, and with SciPy 1.18 one of them could leave the leaf test with no significant taxa.
- it runs inside ``work_dir``, because miMic always writes .pkl files into the
  current folder.

miMic's plot mode runs unchanged (``_authors_plots``, seed 42): its cladogram is shown as
miMic draws it (the headline), and its RP vs SP check (``tax_vs_rp_sp_anova_p``) is redrawn in
the platform's style from miMic's own numbers, with miMic's drawing offered as a download. The significant-taxa bars are drawn through ``reports.figures``; the
a-priori p-values are in the summary and the ``apriori_test`` table. The authors' full
bundle (their tables and every diagnostic plot, several seeds) is made by
``engines/mimic_authors.py``, outside the website.
"""

from __future__ import annotations

import contextlib
import io
import logging
import math
import os
import re
import shutil
import warnings
from importlib.metadata import version
from pathlib import Path

import pandas as pd

from microplatform.core.contract import RANK_SEPARATOR, Dataset
from microplatform.core.preprocessing import SPECIES
from microplatform.core.errors import UserFacingError
from microplatform.engines.base import Engine, EngineResult
from microplatform.engines.labels import native_tag
from microplatform.reports.figures import ACCENT, CONTRAST, Figure, RenderedFigure

log = logging.getLogger(__name__)

# The authors' defaults, recorded with every result.
THRESHOLD_P = 0.05
SISTER_CORRECTION = "fdr_bh"
CORRECT_FIRST = True
EVALS = {"binary": "man", "continuous": "corr"}  # miMic's names for its tests
TOP_TAXA = 25  # shown in the figure; the table lists all of them

# miMic's own names for the rows of the a-priori test (its first row is the tree's root).
_LEVELS = ["Root", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
_TOOL_FILES = ("df_corrs.pkl", "miMic&Utest.pkl", "u_test_without_mimic.pkl")
PHYLUM_LEVEL = 2  # MIPMLP's number for phylum (1 = kingdom)
LEAF_ONLY = "leaf test only"  # found only by the plain per-leaf test (the authors' u_test_without_mimic)


def load_mimic():
    """Import miMic safely.

    On Windows, PyTorch fails to load if Qt (pulled in by ete3) is loaded first,
    so MIPMLP (which loads PyTorch) is imported before miMic. Qt and matplotlib
    are set to draw without a screen.

    miMic's module runs ``matplotlib.use('Qt5Agg')`` when imported. On a Linux server
    without a screen, matplotlib refuses that ("headless") and the import fails. miMic
    needs Qt5Agg only to show windows (``plt.show``), never to save its figures, so
    there the screen-less backend is kept; with a screen, the call goes through as before.
    """
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    os.environ.setdefault("MPLBACKEND", "Agg")
    import MIPMLP  # noqa: F401  (PyTorch first)
    import matplotlib

    use = matplotlib.use

    def use_unless_headless(backend, *args, **kwargs):
        try:
            return use(backend, *args, **kwargs)
        except ImportError as exc:
            if "headless" not in str(exc):
                raise
            log.info("No screen: keeping matplotlib's %s backend instead of %s.", matplotlib.get_backend(), backend)

    matplotlib.use = use_unless_headless  # only while miMic's module is first imported
    try:
        from mimic_da import apply_mimic
        from mimic_da.miMic_test import apply_nested_anova
    finally:
        matplotlib.use = use

    return apply_mimic, apply_nested_anova


# miMic's plot mode (its cladogram, and the RP vs SP check that re-runs the test from every level) assumes
# species-level names (seven ranks) and fails on a coarser table, so below species it is not called; the
# test itself runs at any level.
SPECIES_ONLY_PLOTS = "The cladogram and the real-vs-shuffled figure are available at species level only."


# After its a-priori test passes, miMic's post-hoc test starts from tree row 1, then 2, then 3 (kingdom, phylum,
# class; row 0 is the root) until one finds a significant taxon. A taxon's image has one row per rank plus the
# root, so a table naming only two ranks (a phylum-level table) has no row 3: if rows 1 and 2 find nothing, the
# authors' code fails with an IndexError (mimic-da 1.0.1, miMic_test.py: ``bact_names_df.iloc[start_i]``).
SHALLOWEST_SAFE_RANKS = 2  # a table this shallow or shallower has no row 3
RANK_TOKENS = "; |__|;"  # how mimic-da (and SAMBA) split a taxon name into ranks; tokens under 2 characters are dropped


def tree_ranks(names) -> int:
    """The deepest rank count over the feature names, counted exactly as the authors' tree builder does.

    The image of every sample has this many rows, plus one for the root (``micro2matrix``).
    """
    deepest = 1  # a name with no usable token falls back to ["Bacteria"]
    for name in names:
        tokens = [t for t in re.split(RANK_TOKENS, str(name).replace(" ", "")) if len(t) >= 2]
        deepest = max(deepest, len(tokens))
    return deepest


def _failed_going_deeper(exc: BaseException) -> bool:
    """True if the error came out of mimic-da's ``calculate_all_imgs_tag_corr``.

    The innermost frame is pandas' indexing, so the last frame inside the mimic-da package is the one to ask.
    """
    import mimic_da

    package = Path(mimic_da.__file__).resolve().parent
    last = None
    tb = exc.__traceback__
    while tb is not None:
        if package in Path(tb.tb_frame.f_code.co_filename).resolve().parents:
            last = tb.tb_frame.f_code.co_name
        tb = tb.tb_next
    return last == "calculate_all_imgs_tag_corr"


def _too_shallow(ranks: int, level: int) -> UserFacingError:
    """The clear message for the failure above (the first test passed, but rows 1 and 2 found nothing)."""
    if level == PHYLUM_LEVEL:
        return UserFacingError(
            "miMic could not finish at phylum level: its first test passed, but its tree test found no "
            "significant kingdom or phylum, and the next step looks one level deeper (class), which a "
            "phylum-level table does not have.",
            "Choose class or a finer taxonomy level in the Plan step.")
    return UserFacingError(
        "miMic could not finish on this table: its first test passed, but its tree test found no significant "
        "kingdom or phylum, and the next step looks one level deeper (class), which your table does not have: "
        f"it names only {ranks} taxonomic {'rank' if ranks == 1 else 'ranks'}.",
        "Use a table whose taxonomy names bacteria down to class or finer.")


class MimicEngine(Engine):
    name = "miMic"
    goal = "differ"
    requires = frozenset({"counts", "labels"})

    def run(self, data: Dataset, work_dir: Path, choices: dict[str, str] | None = None) -> EngineResult:
        if data.labels is None:
            raise UserFacingError("miMic needs a labels file.", "Add a labels file in the Plan step.")
        if data.label_kind not in EVALS:
            raise UserFacingError(
                "miMic can compare two groups or test a continuous label, but not three or more groups yet.",
                "Combine your groups into two (for example, each group against the rest), "
                "or use a continuous label.",
            )
        tag, coding = native_tag(data.labels, data.label_kind)
        features, constant = drop_constant_features(data.features.loc[tag.index], data.features)
        if features.empty:
            raise UserFacingError("Every taxon has the same value in all the labelled samples, so there is "
                                  "nothing miMic can test.", "Check that the right table was uploaded.")
        test = EVALS[data.label_kind]
        apply_mimic, apply_nested_anova = load_mimic()

        work_dir = Path(work_dir)
        images = work_dir / "images"
        images.mkdir(parents=True, exist_ok=True)
        for leftover in _TOOL_FILES:
            (work_dir / leftover).unlink(missing_ok=True)

        with contextlib.chdir(work_dir), _quiet():
            try:
                start, samba_output = apply_mimic(
                    str(images), tag, eval=test, sis=SISTER_CORRECTION, correct_first=CORRECT_FIRST,
                    threshold_p=THRESHOLD_P, processed=features, apply_samba=True, save=False,
                )
            except IndexError as exc:
                ranks = tree_ranks(features.columns)
                if ranks <= SHALLOWEST_SAFE_RANKS and _failed_going_deeper(exc):
                    raise _too_shallow(ranks, data.settings.taxonomy_level) from exc
                raise  # any other IndexError is not this known limit: let it surface as the bug it is
            levels = apply_nested_anova(samba_output, str(images), tag, mode="plot", eval=test,
                                        threshold_p=THRESHOLD_P)

        found = _significant_taxa(work_dir, start, data.label_kind, coding)
        # miMic's result is its tree test (the authors' just_mimic.csv). Taxa that only the plain leaf
        # test finds (their u_test_without_mimic.csv) are the baseline miMic is compared with: kept apart.
        hits = found[found["found_by"] != LEAF_ONLY].reset_index(drop=True)
        leaf_only = found[found["found_by"] == LEAF_ONLY].reset_index(drop=True)
        apriori = _apriori_table(levels)
        below_species = data.settings.taxonomy_level < SPECIES
        drawn, rp_sp = ([], None) if below_species else _authors_plots(
            work_dir, images, samba_output, tag, start, test, found, data.label_kind, coding)
        not_drawn = "not drawn (species level only)" if below_species else "not drawn (no significant taxa)"
        return EngineResult(
            summary=_summary(start, hits, leaf_only, apriori, data.label_kind, coding, test) + _constant_note(constant),
            rendered=drawn,
            figures=[f for f in (_taxa_figure(hits, data.label_kind, coding), rp_sp) if f],
            tables={"significant_taxa": hits, "leaf_test_only": leaf_only, "apriori_test": apriori},
            highlight=("significant_taxa", "Most significant taxa (miMic)") if not hits.empty else None,
            figure_note=SPECIES_ONLY_PLOTS if below_species else None,
            record={
                "tool": "miMic", "package": "mimic-da", "version": version("mimic-da"),
                "test": {"man": "Mann-Whitney (binary)", "corr": "Spearman (continuous)"}[test],
                "eval": test, "threshold_p": THRESHOLD_P, "sister_correction": SISTER_CORRECTION,
                "correct_first": CORRECT_FIRST, "samples": len(tag), "label_coding": coding,
                "constant_taxa_removed": constant, "constant_tolerance": CONSTANT_TOLERANCE,
                "post_hoc_start": str(start), "significant_taxa": len(hits), "leaf_test_only": len(leaf_only),
                "authors_plots": PLOT_CALL if drawn else not_drawn,
                "rp_sp_check": RP_SP_RECORD if rp_sp else not_drawn,
                "plot_seed": PLOT_SEED,
            },
        )


# miMic's own figures are drawn by the authors' own code: their whole plot mode,
# ``apply_mimic(mode="plot")``, exactly as engines/mimic_authors.py runs it (seed 42). It re-runs the tree
# test from every starting level on the real labels (RP) and on shuffled labels (SP), draws the RP vs SP
# plot (``plot_rp_sp_anova_p``) and finally the cladogram (``creare_tree_view``). The SP counts depend on
# the seed; the cladogram and the tables do not. tests/test_reproduction.py compares both figures byte for
# byte with mimic_authors.run_bundle.
PLOT_SEED = 42
PLOT_CALL = ("mimic_da.apply_mimic(mode='plot') (seed 42): plot_rp_sp_anova_p -> plots/tax_vs_rp_sp_anova_p.png "
             "and calculate_all_imgs_tag_corr(mode='plot', colorful=True) -> creare_tree_view (ete3), unchanged, "
             "with engines/mimic_authors.ADJUSTMENTS; matplotlib draws without a screen (Agg)")


def _authors_plots(work_dir: Path, images: Path, samba_output, tag: pd.DataFrame, start, test: str,
                   hits: pd.DataFrame, kind: str, coding: dict) -> tuple[list[RenderedFigure], Figure | None]:
    """miMic's plot mode: its cladogram (as drawn), and its RP vs SP check redrawn in the platform's style
    with the authors' own drawing beside it (nothing if nothing is significant)."""
    if start == "nosignificant" or hits.empty:
        return [], None
    import random

    import numpy as np
    from mimic_da import apply_mimic

    from microplatform.engines.mimic_authors import COLORFUL, RP_SP_FIGURE, THRESHOLD_EDGE, compatible

    plots = work_dir / "plots"
    shutil.rmtree(plots, ignore_errors=True)
    import matplotlib.pyplot as plt

    backend = plt.get_backend()
    plt.switch_backend("Agg")  # the authors' plot mode opens windows (plt.show); here it only saves files
    try:
        with compatible() as seen, contextlib.chdir(work_dir), _quiet():
            random.seed(PLOT_SEED)
            np.random.seed(PLOT_SEED)
            apply_mimic(
                str(images), tag, eval=test, sis=SISTER_CORRECTION, correct_first=CORRECT_FIRST, mode="plot",
                tax=start, threshold_p=THRESHOLD_P, THRESHOLD_edge=THRESHOLD_EDGE, colorful=COLORFUL,
                samba_output=samba_output, save=False,
            )
    finally:
        plt.close("all")
        with contextlib.suppress(Exception):
            plt.switch_backend(backend)
    drawn = []
    svg, png = plots / "correlations_tree.svg", plots / "correlations_tree.png"
    if svg.exists() and png.exists():
        if kind == "binary":
            colours = f"blue: higher in '{coding['1']}', red: higher in '{coding['0']}'"
        else:
            colours = "blue: increases with the label, red: decreases with it"
        drawn.append(RenderedFigure(
            name="mimic_cladogram",
            title="miMic's cladogram: where on the taxonomy tree the groups differ",
            caption=("The taxonomy tree of the taxa miMic found, drawn by miMic itself. Each marker is a taxon; "
                     f"its colour gives the direction ({colours}). Shape: sphere = found by miMic's tree test and "
                     "by testing the leaf on its own, circle = the tree test only, square = the leaf test only "
                     "(not miMic's result; listed separately). The background colour shows each taxon's family. "
                     f"{MIMIC_RESULT}"),
            details=("Drawn by mimic-da's own tree drawing (calculate_all_imgs_tag_corr, mode 'plot', then "
                     "creare_tree_view, ete3). A marker's size grows with -log10(p); for readability every marker is "
                     "capped at a small size (as in the lab's reference tree), so most look the same, and the circle "
                     "is closed (ete3's default leaves a 1-degree gap). Taxa, shapes, colours and positions are "
                     "miMic's. Data (CSV): every taxon on the tree, with what found it (column found_by)."),
            svg=svg, png=png, data=hits,
        ))
    else:
        log.warning("miMic did not draw its cladogram in %s", plots)
    svg, png = plots / f"{RP_SP_FIGURE}.svg", plots / f"{RP_SP_FIGURE}.png"
    rp_sp = None
    if "rp_sp_plotted" in seen:
        table, mixed = seen["rp_sp_plotted"]
        originals = tuple((fmt, path) for fmt, path in (("png", png), ("svg", svg)) if path.exists())
        rp_sp = _rp_sp_figure(_rp_sp_table(table, mixed), mixed, originals)
    else:
        log.warning("miMic did not compute its RP vs SP check in %s", plots)
    return drawn, rp_sp


REAL, SHUFFLED = "Real labels (RP)", "Shuffled labels (SP)"
MIMIC_RESULT = "miMic's result: a statistical test (p < 0.05, with miMic's FDR correction among sister taxa)."

RP_SP_RECORD = {
    "what": "miMic's RP vs SP check: for each taxonomic level the tree test can start from, the number of "
            "significant leaves with the real labels (RP) and with randomly shuffled labels (SP).",
    "computed_by": "mimic_da.apply_mimic(mode='plot'), unchanged; the numbers are the table miMic passes to "
                   "plot_rp_sp_anova_p",
    "shuffle": "one shuffle of the labels with numpy's global random generator, seed 42",
    "drawn_by": "the platform (reports/figures.py, grouped_barh), linear scale with each count written on its bar; "
                "miMic's own drawing (log scale, where a count of 0 shows no bar) is kept as "
                "mimic_rp_sp_original.png/.svg",
    "band": "the levels miMic marks grey in its own plot: from Kingdom down to the level its tree test started "
            "from (the a-priori test's result)",
}


def _rp_sp_figure(table: pd.DataFrame, mixed: str, originals: tuple) -> Figure:
    """miMic's RP vs SP counts, in the platform's style (the numbers are miMic's, unchanged)."""
    levels = list(table["starting_taxonomy"])
    chosen = mixed.split("&")[0].strip()
    shade = tuple(levels[: levels.index(chosen) + 1]) if chosen in levels else ()
    data = table.melt(id_vars="starting_taxonomy", value_vars=["RP", "SP"], var_name="series",
                      value_name="significant_leaves")
    data["labels"] = data["series"].map({"RP": REAL, "SP": SHUFFLED})
    data = data[["starting_taxonomy", "labels", "significant_leaves"]]
    return Figure(
        name="mimic_rp_sp", title="Is miMic's result more than chance?",
        caption=("How many leaves miMic finds significant when its tree test starts at each taxonomic level: "
                 "with your real labels, and with the same labels shuffled at random. If shuffled labels find "
                 "few or none, the real findings are unlikely to be chance. Grey marks the levels miMic's first "
                 "(a-priori) test passed. A check computed by miMic from a single shuffle, not a statistical test."),
        details=("miMic's RP vs SP check (apply_mimic, mode 'plot'; the numbers are the table miMic passes to "
                 "plot_rp_sp_anova_p), unchanged. One shuffle of the labels, seed 42. Redrawn by the platform on a "
                 "linear scale with each count written on its bar; miMic's own drawing (log scale, where a count "
                 "of 0 shows no bar) is the \"miMic's original\" download."),
        data=data, kind="grouped_barh", x="significant_leaves", y="starting_taxonomy", color_by="labels",
        colors=((REAL, ACCENT), (SHUFFLED, CONTRAST)), shade=shade, shade_label="Passed the a-priori test",
        x_label="Significant leaves", y_label="Tree test starts at", section="findings",
        hover="%{customdata[0]}: %{x:,} significant leaves<extra></extra>",
        originals=originals, original_label="miMic's original",
    )


def _rp_sp_table(table: pd.DataFrame, mixed: str) -> pd.DataFrame:
    """miMic's RP/SP counts with the level names its plot shows (1-7 = Kingdom..Species, 8 = its combined level).

    miMic passes its a-priori p-values in the same table, but indexed from the root (1 = root), one level off
    from RP/SP (1 = kingdom); its plot does not draw them. They are left out here: the ``apriori_test`` table
    has them, correctly labelled."""
    names = [*_LEVELS[:8], mixed]  # _LEVELS[0] is the root (level 0)
    out = table[["RP", "SP"]].copy()
    out.insert(0, "starting_taxonomy", [names[int(i)] if 0 <= int(i) <= 8 else str(i) for i in out.index])
    return out.reset_index(drop=True)


def display_name(taxon: str) -> str:
    """'k__Bacteria;…;g__Bacteroides;s__caccae_0' → 'Bacteroides caccae_0'."""
    ranks = [p.strip() for p in str(taxon).split(RANK_SEPARATOR)]
    named = [(p[0], p.split("__", 1)[1]) if "__" in p else ("", p) for p in ranks if p]
    named = [(r, n) for r, n in named if n]
    if not named:
        return str(taxon)
    if named[-1][0] == "s" and len(named) > 1 and named[-2][0] == "g":
        return f"{named[-2][1]} {named[-1][1]}"
    return named[-1][1]


def _significant_taxa(work_dir: Path, start, kind: str, coding: dict) -> pd.DataFrame:
    columns = ["taxon", "name", "statistic", "p", "direction", "found_by"]
    if start == "nosignificant" or not (work_dir / "df_corrs.pkl").exists():
        return pd.DataFrame(columns=columns)
    corrs = pd.read_pickle(work_dir / "df_corrs.pkl")
    both = _index_of(work_dir / "miMic&Utest.pkl")
    leaf_only = _index_of(work_dir / "u_test_without_mimic.pkl")
    rows = []
    for taxon, row in corrs.iterrows():
        if kind == "binary":
            direction = f"higher in '{coding['1']}'" if row["scc"] > 0 else f"higher in '{coding['0']}'"
        else:
            direction = "increases with the label" if row["scc"] > 0 else "decreases with the label"
        if start == "noAnova" or taxon in leaf_only:
            found_by = LEAF_ONLY
        elif taxon in both:
            found_by = "tree path and leaf test"
        else:
            found_by = "tree path"
        rows.append([taxon, display_name(taxon), float(row["scc"]), float(row["p"]), direction, found_by])
    return pd.DataFrame(rows, columns=columns).sort_values("p", kind="stable").reset_index(drop=True)


def _index_of(path: Path) -> set:
    return set(pd.read_pickle(path).index) if path.exists() else set()


def _apriori_table(levels: pd.DataFrame) -> pd.DataFrame:
    p = pd.to_numeric(levels["nested-p"], errors="coerce").dropna()
    names = [_LEVELS[i - 1] if 0 < i <= len(_LEVELS) else f"Level {i}" for i in p.index]
    return pd.DataFrame({
        "level": names,
        "p": p.to_numpy(),
        "minus_log10_p": [-math.log10(max(v, 1e-300)) for v in p],
        "significant": p.to_numpy() < THRESHOLD_P,
    })


# A feature counts as constant when its spread over the tested samples is at most this fraction of its
# largest absolute value over all samples. Measured on the miMic authors' example: the rounding noise that
# MIPMLP's sub-PCA leaves in a feature that is really constant is at most about 3e-15 of that value, and a
# feature that really varies differs by at least 1e-2 of it; the smallest realistic real difference
# (one read out of ten million, after the log) is about 6e-9. 1e-11 sits between the two.
CONSTANT_TOLERANCE = 1e-11


def drop_constant_features(features: pd.DataFrame, reference: pd.DataFrame | None = None
                           ) -> tuple[pd.DataFrame, list[str]]:
    """The features that vary across these samples, and the names of those that do not.

    ``features`` holds exactly the samples being tested. A feature is constant if its values there
    differ by at most ``CONSTANT_TOLERANCE`` times its largest absolute value in ``reference`` (the
    same table over all samples; the tested samples themselves if not given). Exactly equal values
    always count. The tolerance is relative, so a table of small relative abundances is not affected,
    and the scale comes from all samples because a constant value can itself be close to zero.

    Such a taxon cannot be tested, and with SciPy 1.18 one of them could leave the leaf test with no
    significant taxa. A taxon that is absent from every tested sample can still come out of MIPMLP's
    sub-PCA with values that differ in the last digits, and the tests would rank that rounding noise.
    The result is the one for the same data without that column.
    """
    scale = (features if reference is None else reference).abs().max()
    spread = features.max() - features.min()
    constant = [name for name in features.columns
                if features[name].nunique(dropna=False) <= 1 or spread[name] <= CONSTANT_TOLERANCE * scale[name]]
    return features.drop(columns=constant), constant


def _constant_note(constant: list[str]) -> list[str]:
    if not constant:
        return []
    n = len(constant)
    return [f"{n} {'taxon has' if n == 1 else 'taxa have'} the same value in every sample tested "
            f"(to within rounding error), so {'it was' if n == 1 else 'they were'} left out before miMic ran: "
            "a taxon that never changes cannot be tested (the names are in the analysis record)."]


def _summary(start, hits: pd.DataFrame, leaf_only: pd.DataFrame, apriori: pd.DataFrame, kind: str,
             coding: dict, test: str) -> list[str]:
    lines = []
    if coding and set(coding.values()) != {"0", "1"}:
        lines.append(f"The two groups were coded 0 = '{coding['0']}' and 1 = '{coding['1']}'.")
    first = apriori[apriori["significant"]].head(1)
    if not first.empty:
        lines.append(
            f"The a-priori test found the label linked to the microbiome "
            f"(nested test p = {first['p'].iloc[0]:.3g} at the {first['level'].iloc[0].lower()} level), "
            "so miMic followed significant paths down the taxonomy tree."
        )
    else:
        lines.append("The a-priori test found no link at any taxonomic level, so only the leaf-level test was applied.")
    if hits.empty:
        lines.append(f"miMic's tree test found no significant taxa (p < {THRESHOLD_P:g}).")
    else:
        counts = hits["direction"].value_counts()
        parts = ", ".join(f"{n} {d}" for d, n in counts.items())
        lines.append(f"{len(hits)} taxa are significant by miMic's tree test (p < {THRESHOLD_P:g}): {parts}.")
    if not leaf_only.empty:
        plain = {"man": "a Mann-Whitney test", "corr": "a Spearman correlation"}.get(test, "a plain test")
        lines.append(f"Testing each leaf on its own ({plain}, without the tree) found {len(leaf_only)} more "
                     f"{'taxon' if len(leaf_only) == 1 else 'taxa'} that miMic's tree test did not. They are not "
                     "miMic's result and are not counted above; they are listed separately (\"leaf test only\"), "
                     "as in the authors' own output.")
    return lines


def _taxa_figure(hits: pd.DataFrame, kind: str, coding: dict) -> Figure | None:
    if hits.empty:
        return None
    top = hits.head(TOP_TAXA)[["name", "statistic", "p", "direction", "taxon"]]
    shown = f"the {len(top)} most significant" if len(hits) > TOP_TAXA else "all"
    if kind == "binary":
        x_label = f"miMic score (positive = higher in '{coding['1']}')"
        title = "Bacteria that differ between the groups"
        reading = (f"The bar's length is miMic's score: to the right, higher in '{coding['1']}'; to the left, "
                   f"higher in '{coding['0']}'. The score grows with the number of samples, so compare bars "
                   "within this figure, not across datasets.")
        details = ("Score = the Mann-Whitney U statistic, centred: U - n0*n1/2 + 0.5 (miMic's 'scc'; scipy's "
                   "mannwhitneyu). p is miMic's tree-test p-value.")
    else:
        x_label = "Spearman correlation with the label"
        title = "Bacteria linked to the label"
        reading = ("The bar's length is the Spearman correlation with the label (from -1 to 1): to the right, the "
                   "taxon rises with the label; to the left, it falls.")
        details = "Score = Spearman's correlation (miMic's 'scc'). p is miMic's tree-test p-value."
    return Figure(
        name="mimic_significant_taxa", title=title,
        caption=f"Each bar is one taxon miMic found ({shown} of {len(hits)}), most significant at the top. "
                f"{reading} Every taxon with its p-value is in the table download. {MIMIC_RESULT}",
        details=details,
        data=top, kind="barh", x="statistic", y="name", x_label=x_label, y_label="",
        color_by="direction", section="findings",
        hover="%{y}<br>score %{x:.3g}<extra></extra>",
    )


@contextlib.contextmanager
def _quiet():
    """miMic prints progress and warnings; keep them out of the application's output."""
    with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()), \
            contextlib.redirect_stderr(io.StringIO()):
        warnings.simplefilter("ignore")
        yield
