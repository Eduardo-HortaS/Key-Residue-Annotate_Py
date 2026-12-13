"""
Integration tests for the ECO code filter (eco_codes in the INI file, --eco-codes for executor.py, --eco_codes for
Nextflow) on the real fixture (tests/fixture/), through executor.py and Nextflow, with extra donors.

The fixture's donors carry experimental codes (ECO:0000269, ECO:0000314, ECO:0007744) and curator-asserted or
automatic ones (ECO:0000250, ECO:0000255), so filtering by the experimental codes must drop some records and keep
others. Against the run without the filter, on the same inputs:
- every evidence item left in the reports has one of the codes;
- the records kept are exactly the unfiltered records that have an evidence item with one of the codes, each with
  only those evidence items;
- pipeline_info/kra_settings.json records the codes, also when they are the only setting given.
"""

import json
import os

import pytest

from test_pipeline_fixture import (HMMER_AVAILABLE, NEXTFLOW_AVAILABLE, compare_outputs, executor_only_files,
                                   run_executor_on_fixture, run_nextflow_on_fixture)
from test_identity_fixture import report_entries, report_outputs
from utils import kra_settings

CODES = ["ECO:0000269", "ECO:0007744", "ECO:0000314"]


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """run(path, filtered, level=None) -> output folder of a run with extra donors, each made once per module"""
    cache = {}

    def run(path, filtered, level=None):
        key = (path, filtered, level)
        if key not in cache:
            if not HMMER_AVAILABLE or (path == "nextflow" and not NEXTFLOW_AVAILABLE):
                pytest.skip("HMMER or Nextflow not found")
            folder = str(tmp_path_factory.mktemp(f"{path}_{'eco' if filtered else 'all'}_{level or 'default'}"))
            runner = run_executor_on_fixture if path == "executor" else run_nextflow_on_fixture
            cache[key] = runner(folder, extra_donors=True, identity_detail=level,
                                eco_codes=CODES if filtered else None)
        return cache[key]
    return run


def evidence_by_record(output_dir):
    """(sequence file, family, interval, position, annotation id) -> set of evidence items of the record"""
    return {key: {item for evidence in entry.get("evidence", {}) for item in evidence.split(", ")}
            for key, (entry, _) in report_entries(report_outputs(output_dir)).items()}


def kept_by_filter(items):
    return {item for item in items if item.partition("|")[0] in CODES}


@pytest.mark.parametrize("path", ["executor", "nextflow"])
def test_eco_codes_filter_donors_on_fixture(runs, path):
    unfiltered = evidence_by_record(runs(path, False))
    filtered = evidence_by_record(runs(path, True))
    expected = {key: kept_by_filter(items) for key, items in unfiltered.items() if kept_by_filter(items)}

    assert filtered, "the filter left no record"
    assert len(filtered) < len(unfiltered), "the filter dropped no record"
    for key, items in filtered.items():
        assert items == kept_by_filter(items), key
    assert filtered == expected
    with open(os.path.join(runs(path, True), "pipeline_info", "kra_settings.json"), encoding="utf-8") as f:
        assert json.load(f) == kra_settings("summary", 0, CODES)
    with open(os.path.join(runs(path, False), "pipeline_info", "kra_settings.json"), encoding="utf-8") as f:
        assert "eco_codes" not in json.load(f)


def test_eco_codes_nextflow_reproduces_executor(runs):
    comparison = compare_outputs(runs("executor", True), runs("nextflow", True))
    assert comparison["different"] == []
    assert comparison["only_nextflow"] == []
    assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files


@pytest.mark.parametrize("path", ["executor", "nextflow"])
def test_eco_codes_alone_write_settings(runs, path):
    """identity_detail off and no threshold write no settings file; the codes alone are enough to write one"""
    with open(os.path.join(runs(path, True, "off"), "pipeline_info", "kra_settings.json"), encoding="utf-8") as f:
        assert json.load(f) == kra_settings("off", 0, CODES)
