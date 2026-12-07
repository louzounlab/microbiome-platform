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

import pandas as pd
import pytest

from microplatform import workflows
from microplatform.core.contract import ID_COLUMN, LABEL_COLUMN, TAXONOMY_ROW
from microplatform.core.errors import UserFacingError
from microplatform.core.inputs import sort_uploads
from microplatform.engines.mimic import drop_constant_features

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
    assert list(kept.columns) == ["b", "d"]          # a tiny difference still varies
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
