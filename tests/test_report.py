"""report.html: the self-contained page at the top of the results ZIP, and the ZIP's layout."""

import html
import io
import re
import zipfile

import pytest

from microplatform import workflows
from microplatform.reports import report
from microplatform.reports.figures import load_manifest


@pytest.fixture(scope="module")
def run(tmp_path_factory):
    root = tmp_path_factory.mktemp("report")
    run = workflows.start_example_run(root / "runs")
    workflows.run_goal(run, "preprocess", cache_dir=root / "cache")
    return run


@pytest.fixture(scope="module")
def page(run):
    return report.build_report(run)


def test_zip_layout_has_the_report_first_and_everything_else_in_data(run):
    with zipfile.ZipFile(io.BytesIO(workflows.build_bundle(run))) as zf:
        names = zf.namelist()
    assert [n for n in names if "/" not in n] == ["report.html"]
    assert all(n.startswith("data/") for n in names if n != "report.html")
    folders = {n.split("/")[1] for n in names if n.startswith("data/") and n.count("/") > 1}
    assert folders == {"1_result", "2_data_quality", "3_descriptive_overview", "tables", "inputs", "run_info"} - {"1_result"}
    assert {"data/FIGURES.txt", "data/tables/processed_table.csv", "data/inputs/counts.csv",
            "data/run_info/record.json", "data/run_info/README.txt"} <= set(names)


def test_the_report_is_self_contained(page):
    assert not re.search(r"""(src|href)=["']https?:""", page)
    assert "@import" not in page and not re.search(r"url\(\s*[\"']?https?:", page)
    assert "<script src" not in page and "<link" not in page
    assert "prefers-color-scheme" not in page and "color-scheme:light" in page  # light only


def test_every_figure_is_in_the_report_with_its_own_title_and_caption(run, page):
    figs = load_manifest(run.figures_dir)
    assert page.count("<figure") == len(figs) > 5
    assert page.count('src="data:image/png;base64,') == len(figs)  # each PNG embedded, none linked
    for fig in figs:
        assert html.escape(fig.title, quote=True) in page and html.escape(fig.caption, quote=True) in page
        if fig.details:
            assert html.escape(fig.details, quote=True) in page


def test_sections_come_in_reading_order(run, page):
    assert page.index("Results report") < page.index("2 · Data quality") < page.index("3 · Descriptive overview")
    assert run.id in page and run.meta()["counts_name"] in page
    assert "<dt>Analysis</dt><dd>MIPMLP</dd>" in page and "<dt>Generated</dt>" in page


def test_badges_mark_descriptive_and_exploratory_captions(run, page):
    figs = load_manifest(run.figures_dir)
    assert page.count('class="badge descriptive"') + page.count('class="badge exploratory"') >= 1
    assert page.count('class="badge exploratory"') == sum("Exploratory:" in f.caption for f in figs)


def test_the_composition_switch_offers_the_ranks_the_run_drew_and_opens_at_the_runs_level(run, page):
    drawn = {f.level for f in load_manifest(run.figures_dir) if f.level}
    assert len(drawn) > 1
    options = re.findall(r'<option value="(\w+)"( selected)?>', page)
    assert {o for o, _ in options} == drawn
    assert [o for o, selected in options if selected] == ["species"]  # the example's own level (species)
    blocks = re.findall(r'<div class="comp" data-level="(\w+)"( hidden)?>', page)
    assert {b for b, _ in blocks} == drawn and [b for b, hidden in blocks if not hidden] == ["species"]
    assert 'getElementById("lvl")' in page and "block.hidden" in page  # the switch itself


def test_the_report_takes_its_colours_from_the_sites_stylesheet(page):
    css = (report.STATIC / "style.css").read_text(encoding="utf-8")
    for short, name in report.SITE_TOKENS.items():
        value = re.search(rf"{re.escape(name)}:\s*([^;]+);", css).group(1)
        assert f"{short}:{value}" in page
    assert "font/woff2;base64" in page  # Sora and Mulish travel inside the file


def test_a_table_used_as_it_is_opens_composition_at_phylum(run):
    assert report._default_level({"taxonomy_level": 6}, {"skipped": True}, []) == "phylum"
    assert report._default_level({"taxonomy_level": 6}, {}, []) == "genus"


def _zip(run):
    with zipfile.ZipFile(io.BytesIO(workflows.build_bundle(run))) as zf:
        return zf, {n: zf.read(n) for n in zf.namelist()}


def test_the_normal_path_does_contain_the_report(run):
    # so a silent failure can never hide behind the fail-safe below
    _, files = _zip(run)
    assert "report.html" in files and "REPORT_NOT_BUILT.txt" not in files
    assert b"Open report.html" in files["data/run_info/README.txt"]


def test_a_report_that_cannot_be_built_never_blocks_the_results(run, monkeypatch, caplog):
    _, normal = _zip(run)

    def broken(*args, **kwargs):
        raise ValueError("unusual input")

    monkeypatch.setattr("microplatform.reports.bundle.build_report", broken)
    with caplog.at_level("ERROR"):
        _, files = _zip(run)
    assert "report.html" not in files
    assert {n for n in files if n.startswith("data/") and n != "data/run_info/README.txt"} == \
        {n for n in normal if n.startswith("data/") and n != "data/run_info/README.txt"}
    note = files["REPORT_NOT_BUILT.txt"].decode()
    assert "could not be built" in note and "ValueError: unusual input" in note and "Traceback" not in note
    assert "unaffected" in note and "data/" in note
    assert any("report.html could not be built" in r.getMessage() and r.exc_info for r in caplog.records)
    # nothing else tells the user to open a report that is not there
    assert not any(b"report.html" in body for n, body in files.items() if n.startswith("data/") and n.endswith((".txt",)))
