"""Contrast eligibility at the indicator and power analysis command-line entry points."""

from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1] / "processes"


@pytest.fixture
def cohort(tmp_path):
    ids = [f"s{i}" for i in range(8)]
    counts = pd.DataFrame([[50, 41, 46, 40, 0, 0, 0, 0],
                           [0, 0, 0, 0, 44, 56, 52, 48]], columns=ids)
    counts.insert(0, "ASV_ID", ["a", "b"])
    counts.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    meta = pd.DataFrame({"sample": ids, "Participant_ID": ids, "type_group": "brush",
                         "Case": ["case"] * 4 + ["control"] * 4})
    return meta


def run_isa(root, meta, groups):
    rscript = shutil.which("Rscript")
    if not rscript:
        pytest.skip("requires the indicspecies R environment")
    meta.to_csv(root / "meta.tsv", sep="\t", index=False)
    return subprocess.run([
        rscript, str(ROOT / "indicspecies/run_indicspecies.R"),
        "--data-wide", str(root / "counts.tsv"), "--data-long", str(root / "meta.tsv"),
        "--sample-col", "sample", "--group-cols", groups, "--perms", "19",
        "--min-n", "2", "--outdir", str(root),
    ], text=True, capture_output=True)


@pytest.mark.parametrize("case_levels", [1, 2])
def test_isa_skips_only_ineligible_contrasts(tmp_path, cohort, case_levels):
    if case_levels == 1:
        cohort["Case"] = ["case"] * 7 + ["singleton"]
    result = run_isa(tmp_path, cohort, "type_group,Case")
    assert result.returncode == 0, result.stderr
    tables = tmp_path / "indicspecies"
    skipped = pd.read_csv(tables / "isa_skipped_comparisons.tsv", sep="\t")
    assert set(skipped.comparison) == ({"type_group", "Case"} if case_levels == 1 else {"type_group"})
    for group in ("type_group", "Type_Group", "Case"):
        for variant in ("", "_DULEG"):
            table = pd.read_csv(tables / f"{group}_indicator_species{variant}_summary.tsv", sep="\t")
            assert {"ASV", "stat", "p.value", "q.value"}.issubset(table.columns)
            assert table.empty == (group != "Case" or case_levels == 1)


def test_missing_grouping_is_still_an_input_error(tmp_path, cohort):
    result = run_isa(tmp_path, cohort, "type_group,missing_group")
    assert result.returncode != 0
    assert "Missing columns" in result.stderr


@pytest.mark.parametrize(("script", "tables"), [
    ("power_sample_type_permanova", ["sample_type_permanova_power_omnibus", "sample_type_permanova_power_pairwise"]),
    ("power_sample_type_shannon", ["sample_type_shannon_power"]),
    ("power_taxonomic_sample_type", ["taxonomic_sample_type_power"]),
])
def test_single_type_has_no_power_estimate(tmp_path, cohort, script, tables):
    cohort["count"] = 100
    cohort["Phylum"] = "P"
    cohort["Family"] = "F"
    args = []
    if script != "power_taxonomic_sample_type":
        # A type found only in metadata cannot make the count-matrix contrast estimable.
        cohort.loc[len(cohort)] = {**cohort.iloc[0].to_dict(), "sample": "other", "type_group": "oral"}
        args = ["--data-wide", str(tmp_path / "counts.tsv")]
    cohort.to_csv(tmp_path / "long.tsv", sep="\t", index=False)
    subprocess.run([sys.executable, str(ROOT / f"power_analysis_pipeline/{script}.py"),
                    "--data-long", str(tmp_path / "long.tsv"), "--outdir", str(tmp_path),
                    "--sample-sizes", "4", "--n-simulations", "2", *args], check=True)
    for name in tables:
        frame = pd.read_csv(tmp_path / f"{name}.tsv", sep="\t")
        assert frame.empty
        assert "n_simulations" in frame.columns
