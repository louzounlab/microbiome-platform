"""A taxon that has the same value in every sample miMic tests is left out before miMic runs
(engines/mimic.py, ``drop_constant_features``).

With SciPy 1.18, one such taxon could leave the leaf test with no significant taxa. The reference
here is the same upload without that column: the results must be exactly equal. The data are built
from the miMic authors' example (tests/data/mimic_example), in the two ways a taxon can be
constant although the upload looks normal:
- S2: some samples have no label, and the taxon occurs only in those samples;
- S3: an already-processed table, uploaded as it is, with one constant column.
"""

import io
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from microplatform import workflows
from microplatform.core.contract import ID_COLUMN, LABEL_COLUMN, TAXONOMY_ROW
from microplatform.core.errors import UserFacingError
from microplatform.core.inputs import sort_uploads
from microplatform.engines import mimic
from microplatform.engines.mimic import CONSTANT_TOLERANCE, drop_constant_features

EXAMPLE = Path(__file__).parent / "data" / "mimic_example"
SPECIES = "s__bromii"
UNLABELLED_EVERY = 9  # every 9th sample has no label (29 of 257)


# --- the example data -----------------------------------------------------------------------

def load_example() -> tuple[pd.DataFrame, pd.Series, pd.Series]:
    """The authors' example: counts (samples x ASVs, index = sample ID), taxonomy, labels."""
    raw = pd.read_csv(EXAMPLE / "for_process.csv", dtype=str)
    raw = raw.set_index(raw.columns[0])
    taxonomy = raw.loc[TAXONOMY_ROW]
    counts = raw.drop(index=TAXONOMY_ROW).astype(float)
    counts.index.name = ID_COLUMN
    tag = pd.read_csv(EXAMPLE / "tag.csv", index_col=0)[LABEL_COLUMN]
    tag.index = tag.index.astype(str)
    tag.index.name = ID_COLUMN
    return counts, taxonomy, tag.loc[counts.index]


def column_for(counts: pd.DataFrame, species: str) -> str:
    """The one column whose lineage ends in the species name."""
    hits = [c for c in counts.columns if c.endswith(";" + species)]
    assert len(hits) == 1, f"{species}: expected one column, found {len(hits)}"
    return hits[0]


def to_upload(counts: pd.DataFrame, taxonomy: pd.Series, labels: pd.Series) -> list[tuple[str, bytes]]:
    """The two files a user would upload, in the authors' layout (counts with a taxonomy row)."""
    values = counts.astype("int64") if (counts % 1 == 0).all().all() else counts
    table = pd.concat([values.astype(object), taxonomy.to_frame(TAXONOMY_ROW).T])
    table.index.name = ID_COLUMN
    counts_csv = io.StringIO()
    table.to_csv(counts_csv)
    tag_csv = io.StringIO()
    labels.rename(LABEL_COLUMN).rename_axis(ID_COLUMN).to_csv(tag_csv)
    return [("counts.csv", counts_csv.getvalue().encode()), ("tag.csv", tag_csv.getvalue().encode())]


# --- the rule itself ------------------------------------------------------------------------

def test_only_columns_with_a_single_value_are_dropped():
    table = pd.DataFrame({"a": [1.0, 1.0, 1.0], "b": [1.0, 2.0, 1.0], "c": [-1.0, -1.0, -1.0],
                          "d": [0.0, 0.0, 1e-12]})
    kept, dropped = drop_constant_features(table)
    assert dropped == ["a", "c"]
    assert list(kept.columns) == ["b", "d"]          # a tiny difference still varies (relative to its own size)
    pd.testing.assert_frame_equal(kept, table[["b", "d"]])


def test_nothing_is_dropped_when_every_column_varies():
    table = pd.DataFrame({"a": [1.0, 2.0], "b": [3.0, 4.0]})
    kept, dropped = drop_constant_features(table)
    assert dropped == [] and kept.equals(table)


def test_the_authors_example_has_no_constant_taxon(tmp_path):
    """So the reproduction test (tests/test_reproduction.py) runs exactly as before."""
    files = [(p.name, p.read_bytes()) for p in (EXAMPLE / "for_process.csv", EXAMPLE / "tag.csv")]
    run = workflows.start_run(tmp_path / "runs", sort_uploads(files))
    dataset, _ = workflows.build_dataset(run, cache_dir=tmp_path / "cache")
    assert drop_constant_features(dataset.features.loc[dataset.labels.index])[1] == []


# --- S2 and S3 through the engine, against "as if the column were not there" ---------------

def _run(root, name, files, as_is=False):
    run = workflows.start_run(root / name, sort_uploads(files))
    if as_is:
        workflows.set_preprocessing(run, "as_is")
    workflows.run_goal(run, "differ", cache_dir=root / "cache")
    assert run.status == "done", run.meta().get("error")
    return run


def _results(run):
    both = pd.concat([run.table("significant_taxa"), run.table("leaf_test_only")], ignore_index=True)
    return run.engine_record(), both.sort_values("taxon").reset_index(drop=True)


@pytest.fixture(scope="module")
def s2(tmp_path_factory):
    """29 samples without a label; one common taxon zero in every labelled sample (MIPMLP keeps it,
    because the unlabelled samples have it, so miMic receives it constant)."""
    root = tmp_path_factory.mktemp("s2")
    counts, taxonomy, tag = load_example()
    col = column_for(counts, SPECIES)
    labels = tag.drop(counts.index[::UNLABELLED_EVERY])
    zeroed = counts.copy()
    zeroed.loc[labels.index, col] = 0
    fixed = _run(root, "with", to_upload(zeroed, taxonomy, labels))
    without = _run(root, "without", to_upload(zeroed.drop(columns=col), taxonomy.drop(col), labels))
    return _results(fixed), _results(without)


@pytest.fixture(scope="module")
def s3(tmp_path_factory):
    """An already-processed table (MIPMLP's own output) uploaded as it is, one column constant."""
    root = tmp_path_factory.mktemp("s3")
    files = [(p.name, p.read_bytes()) for p in (EXAMPLE / "for_process.csv", EXAMPLE / "tag.csv")]
    base = workflows.start_run(root / "base", sort_uploads(files))
    features = workflows.build_dataset(base, cache_dir=root / "cache")[0].features
    col = next(c for c in features.columns if ";" + SPECIES.removeprefix("s__") + "_" in c)
    constant = features.copy()
    constant[col] = -1.0
    tag = ("tag.csv", (EXAMPLE / "tag.csv").read_bytes())

    def upload(table):
        return [("processed.csv", table.rename_axis(ID_COLUMN).to_csv().encode()), tag]

    fixed = _run(root, "with", upload(constant), as_is=True)
    without = _run(root, "without", upload(constant.drop(columns=col)), as_is=True)
    return _results(fixed), _results(without)


@pytest.mark.slow
@pytest.mark.parametrize("case", ["s2", "s3"])
def test_the_result_is_exactly_as_if_the_constant_column_were_not_there(case, request):
    (record, found), (record_without, found_without) = request.getfixturevalue(case)
    assert record["record"]["post_hoc_start"] == record_without["record"]["post_hoc_start"]
    assert list(found["taxon"]) == list(found_without["taxon"])
    assert list(found["found_by"]) == list(found_without["found_by"])
    pd.testing.assert_series_equal(found["p"], found_without["p"], check_exact=True)
    pd.testing.assert_series_equal(found["statistic"], found_without["statistic"], check_exact=True)
    assert len(found_without) > 0 and (found["found_by"] == "leaf test only").any()  # the leaf test works


@pytest.mark.slow
@pytest.mark.parametrize("case", ["s2", "s3"])
def test_the_left_out_taxon_is_recorded_and_said_in_the_summary(case, request):
    (record, _), (record_without, _) = request.getfixturevalue(case)
    removed = record["record"]["constant_taxa_removed"]
    assert len(removed) == 1 and "bromii" in removed[0]
    assert record_without["record"]["constant_taxa_removed"] == []
    assert any("1 taxon has the same value in every sample tested" in line for line in record["summary"])
    assert not any("same value in every sample" in line for line in record_without["summary"])


# --- phylum level: a constant phylum together with the phylum-level rules ---------------------

CONSTANT_PHYLUM = "p__Verrucomicrobia"  # one MIPMLP feature at phylum level, in 68% of samples


def _phylum_upload(labels_name: str, drop: bool) -> list[tuple[str, bytes]]:
    """Every 9th sample has no label; one phylum occurs only in those samples (or its columns are gone)."""
    counts, taxonomy, _ = load_example()
    tag = pd.read_csv(EXAMPLE / labels_name, index_col=0)[LABEL_COLUMN]
    tag.index = tag.index.astype(str)
    labels = tag.loc[counts.index].drop(counts.index[::UNLABELLED_EVERY])
    columns = taxonomy.index[taxonomy.str.contains(CONSTANT_PHYLUM)]
    assert len(columns) > 0
    counts.loc[labels.index, columns] = 0
    if drop:
        counts, taxonomy = counts.drop(columns=columns), taxonomy.drop(columns)
    return to_upload(counts, taxonomy, labels)


def _phylum_run(root, name, labels_name, drop):
    run = workflows.start_run(root / name, sort_uploads(_phylum_upload(labels_name, drop)))
    workflows.set_taxonomy_level(run, "phylum")
    return run


@pytest.mark.slow
def test_a_constant_phylum_at_phylum_level_gives_the_result_without_it(tmp_path):
    runs = []
    for name, drop in (("with", False), ("without", True)):
        run = _phylum_run(tmp_path, name, "tag.csv", drop)
        workflows.run_goal(run, "differ", cache_dir=tmp_path / "cache")
        runs.append(_results(run))
    (record, found), (record_without, found_without) = runs
    removed = record["record"]["constant_taxa_removed"]
    assert len(removed) == 1 and "Verrucomicrobia" in removed[0]
    assert record_without["record"]["constant_taxa_removed"] == []
    assert len(found) > 0
    pd.testing.assert_frame_equal(found, found_without, check_exact=True)


@pytest.mark.slow
def test_a_constant_phylum_keeps_the_clear_message_when_mimic_stops_at_phylum(tmp_path):
    run = _phylum_run(tmp_path, "with", "tag_shuffled_phylum.csv", drop=False)
    with pytest.raises(UserFacingError) as caught:
        workflows.run_goal(run, "differ", cache_dir=tmp_path / "cache")
    assert caught.value.message.startswith("miMic could not finish at phylum level")
    assert run.meta()["status"] == "failed"


# --- "almost constant": rounding noise left by MIPMLP's sub-PCA --------------------------------
# A taxon absent from every tested sample can leave MIPMLP's sub-PCA with values that differ in the last
# digits (about 1e-14), although the rows that went in were identical. Rule: the spread over the tested
# samples is at most CONSTANT_TOLERANCE x the column's largest absolute value over all samples.

def test_a_column_that_differs_only_by_rounding_noise_is_dropped():
    table = pd.DataFrame({"noise": [-1.9 + 4.4e-16, -1.9, -1.9 + 8.9e-16, -1.9, -1.9 + 4.7e-14],
                          "real": [-1.9, -1.8, -1.9, -1.7, -1.9]})
    kept, dropped = drop_constant_features(table)
    assert dropped == ["noise"] and list(kept.columns) == ["real"]


def test_real_small_differences_are_kept():
    table = pd.DataFrame({
        "one read in ten million": [-1.0, -1.0, -1.0 + 6e-9, -1.0],       # the smallest realistic real difference
        "small relative abundances": [0.0, 0.0, 3e-9, 0.0],                 # relative to its own size: large
        "constant": [0.5] * 4,
        "all zero": [0.0] * 4,
    })
    kept, dropped = drop_constant_features(table)
    assert list(kept.columns) == ["one read in ten million", "small relative abundances"]
    assert dropped == ["constant", "all zero"]


def test_the_scale_comes_from_all_samples_so_a_value_near_zero_can_still_be_constant():
    """A taxon present only in group C: in the A-B pair it is constant (here around zero, with noise), in A-C it varies."""
    rng = np.random.default_rng(0)
    table = pd.DataFrame({"only_in_c": np.r_[1e-17 * (1 + rng.normal(0, 0.1, 20)), np.linspace(-3, 3, 10)]},
                         index=[f"a{i}" for i in range(10)] + [f"b{i}" for i in range(10)] + [f"c{i}" for i in range(10)])
    ab, ac = table.iloc[:20], table.iloc[[*range(10), *range(20, 30)]]
    assert drop_constant_features(ab, table)[1] == ["only_in_c"]
    assert drop_constant_features(ac, table)[1] == []
    assert drop_constant_features(ab)[1] == []   # without the whole table the scale is the noise itself: kept


def test_the_tolerance_sits_far_from_both_the_noise_and_the_smallest_real_difference():
    assert 1e3 * 3e-15 < CONSTANT_TOLERANCE < 6e-9 / 1e2   # measured: noise <= 3e-15, real >= 6e-9 (of a column's size)


@pytest.mark.slow
@pytest.mark.parametrize("level", [2, 4, 7])
def test_the_authors_example_has_no_almost_constant_taxon_at_any_level(tmp_path, level):
    """Nothing in the authors' example is touched by the rule, so the reproduction runs exactly as before."""
    from microplatform.core.preprocessing import CANONICAL
    files = [(p.name, p.read_bytes()) for p in (EXAMPLE / "for_process.csv", EXAMPLE / "tag.csv")]
    run = workflows.start_run(tmp_path / "runs", sort_uploads(files))
    dataset, _ = workflows.build_dataset(run, CANONICAL.with_changes(taxonomy_level=level), cache_dir=tmp_path / "cache")
    tested = dataset.features.loc[dataset.labels.index]
    assert drop_constant_features(tested, dataset.features)[1] == []
    assert ((tested.max() - tested.min()) / dataset.features.abs().max()).min() > 1e-6   # a wide gap, not a close call


@pytest.fixture(scope="module")
def s3_noise(tmp_path_factory):
    """An already-processed table uploaded as it is; one column is constant except for rounding noise that happens
    to follow the labels (the worst case: the column then separates the two groups perfectly)."""
    root = tmp_path_factory.mktemp("s3noise")
    files = [(p.name, p.read_bytes()) for p in (EXAMPLE / "for_process.csv", EXAMPLE / "tag.csv")]
    base = workflows.start_run(root / "base", sort_uploads(files))
    features = workflows.build_dataset(base, cache_dir=root / "cache")[0].features
    col = next(c for c in features.columns if ";" + SPECIES.removeprefix("s__") + "_" in c)
    tag = pd.read_csv(EXAMPLE / "tag.csv", index_col=0)[LABEL_COLUMN]
    tag.index = tag.index.astype(str)
    noisy = features.copy()
    noisy[col] = -1.0 + 4.4e-16 * tag.loc[noisy.index].to_numpy()
    assert noisy[col].nunique() == 2 and noisy[col].max() - noisy[col].min() < 1e-15   # the premise
    tag_file = ("tag.csv", (EXAMPLE / "tag.csv").read_bytes())

    def upload(table):
        return [("processed.csv", table.rename_axis(ID_COLUMN).to_csv().encode()), tag_file]

    return {"root": root, "col": col, "with": upload(noisy), "without": upload(noisy.drop(columns=col))}


@pytest.mark.slow
def test_a_taxon_that_is_noise_only_is_not_reported_and_the_result_is_as_if_it_were_not_there(s3_noise):
    root = s3_noise["root"]
    fixed = _results(_run(root, "noise-with", s3_noise["with"], as_is=True))
    without = _results(_run(root, "noise-without", s3_noise["without"], as_is=True))
    (record, found), (_, found_without) = fixed, without
    assert not found["taxon"].str.contains("bromii").any()   # the tool reports lineages with rank prefixes (k__...)
    pd.testing.assert_frame_equal(found, found_without, check_exact=True)
    assert record["record"]["constant_taxa_removed"] == [s3_noise["col"]]
    assert record["record"]["constant_tolerance"] == CONSTANT_TOLERANCE
    assert any("1 taxon has the same value in every sample tested" in line for line in record["summary"])


@pytest.mark.slow
def test_mutation_without_the_tolerance_the_noise_is_reported_as_a_finding(s3_noise, monkeypatch):
    """The test above has teeth: with the tolerance at 0 the noise-only taxon comes out among the taxa found."""
    monkeypatch.setattr(mimic, "CONSTANT_TOLERANCE", 0.0)
    run = _run(s3_noise["root"], "noise-mutated", s3_noise["with"], as_is=True)
    record, found = _results(run)
    assert record["record"]["constant_taxa_removed"] == []
    assert found["taxon"].str.contains("bromii").any()


@pytest.mark.slow
def test_a_phylum_that_is_absent_from_every_tested_sample_is_not_reported(tmp_path):
    """The case from the sweep: every 9th sample unlabelled, Firmicutes zero in all labelled samples, phylum level.
    Its sub-PCA column carries rounding noise on most machines; either way the result must equal the one without it."""
    counts, taxonomy, _ = load_example()
    labels = pd.read_csv(EXAMPLE / "tag.csv", index_col=0)[LABEL_COLUMN]
    labels.index = labels.index.astype(str)
    labels = labels.loc[counts.index].drop(counts.index[::UNLABELLED_EVERY])
    columns = taxonomy.index[taxonomy.str.contains("p__Firmicutes")]
    counts.loc[labels.index, columns] = 0
    runs = []
    for name, drop in (("with", False), ("without", True)):
        table, tax = (counts.drop(columns=columns), taxonomy.drop(columns)) if drop else (counts, taxonomy)
        run = workflows.start_run(tmp_path / name, sort_uploads(to_upload(table, tax, labels)))
        workflows.set_taxonomy_level(run, "phylum")
        workflows.run_goal(run, "differ", cache_dir=tmp_path / "cache")
        runs.append(_results(run))
    (record, found), (_, found_without) = runs
    assert len(record["record"]["constant_taxa_removed"]) == 1 and "Firmicutes" in record["record"]["constant_taxa_removed"][0]
    assert not found["taxon"].str.contains("Firmicutes").any()
    pd.testing.assert_frame_equal(found, found_without, check_exact=True)
