import importlib.util
from pathlib import Path
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('cohort', ROOT/'processes/analysis_cohort/select_cohort.py')
cohort = importlib.util.module_from_spec(spec); spec.loader.exec_module(cohort)


def test_skin_is_removed_only_from_selected_copy():
    meta = pd.DataFrame({'Sample':['a','b','c'], 'Type_Group':['BAL','Skin Brush','Oral Rinse']})
    counts = pd.DataFrame({'a':[3,0], 'b':[0,7], 'c':[2,0]}, index=['shared','skin_only'])
    selected_meta, selected, audit = cohort.select_cohort(meta, counts, 'Sample','Type_Group',['Skin Brush'])
    assert list(selected.columns) == ['a','c']
    assert list(selected.index) == ['shared']
    assert selected.values.sum() == 5
    assert len(meta) == 3 and counts.values.sum() == 12  # diversity input remains intact
    assert audit.included.tolist() == [True,False,True]
    assert selected_meta.Sample.tolist() == ['a','c']


def test_mismatched_ids_fail():
    with pytest.raises(ValueError, match='match exactly'):
        cohort.select_cohort(pd.DataFrame({'Sample':['x'],'Type_Group':['BAL']}), pd.DataFrame({'y':[1]}), 'Sample','Type_Group',[])


def test_numeric_identifiers_survive_cohort_tables(tmp_path, monkeypatch):
    import json
    import sys

    ids = ["001", "1", "1.0", "1e3"]
    meta = pd.DataFrame({"barcode": ids, "Participant_ID": ["01", "1", None, "3"], "site": "lung"})
    counts = pd.DataFrame([[2, 3, 5, 7]], columns=ids, index=["ASV1"])
    meta.to_csv(tmp_path / "meta", sep="\t", index=False)
    counts.to_csv(tmp_path / "counts", sep="\t")
    counts.T.to_csv(tmp_path / "clr", sep="\t")
    meta.assign(ASV_ID="ASV1").to_csv(tmp_path / "long", sep="\t", index=False)
    (tmp_path / "settings").write_text(json.dumps({
        "sample_col": "barcode", "group_col": "site", "exclude_groups": []
    }))
    out = tmp_path / "output"
    monkeypatch.setattr(sys, "argv", [
        "select_cohort", "--metadata", str(tmp_path / "meta"), "--counts", str(tmp_path / "counts"),
        "--long", str(tmp_path / "long"), "--clr", str(tmp_path / "clr"),
        "--settings", str(tmp_path / "settings"), "--outdir", str(out),
    ])
    cohort.main()
    for name in ("metadata.tsv", "asv_metadata.tsv"):
        result = pd.read_csv(out / name, sep="\t", dtype=str)
        assert result.barcode.tolist() == ids
        assert result.Participant_ID.dropna().tolist() == ["01", "1", "3"]
        assert pd.isna(result.Participant_ID.iloc[2])
    matrix = pd.read_csv(out / "clr.tsv", sep="\t", dtype={0: str})
    assert matrix.iloc[:, 0].tolist() == ids
    assert matrix.ASV1.tolist() == [2, 3, 5, 7]
