"""
Unit tests for merge_reports_in_sequences.py: a sequence's reports are merged completely, or the sequence ends in
an error (exit 1), never in a partial aggregated report.
"""

import os
import sys
import json
from unittest.mock import patch, MagicMock

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import pytest

from merge_reports_in_sequences import merge_sequences, MergeError, main


def write_report(sequence_dir, family, sequence_id="sp|P00001|TEST_HUMAN"):
    with open(os.path.join(sequence_dir, f"{family}_report.json"), "w", encoding="utf-8") as f:
        json.dump({"sequence_id": sequence_id, "domain": {family: {"hit_intervals": {"1-50": {}}}}}, f)


def run_main(sequence_dir, tmp_path):
    argv = ["merge_reports_in_sequences.py", "-s", "sp-P00001-TEST_HUMAN", "-sd", str(sequence_dir),
            "-l", str(tmp_path / "merge.log")]
    with patch.object(sys, "argv", argv):
        main()


###T merge_sequences

def test_merge_sequences_merges_every_report(tmp_path):
    """Test that every PF*_report.json of the sequence ends up in aggregated_report.json"""
    write_report(tmp_path, "PF00001"); write_report(tmp_path, "PF00002")
    path = merge_sequences(str(tmp_path), MagicMock(), MagicMock())
    with open(path, encoding="utf-8") as f:
        assert set(json.load(f)["sp|P00001|TEST_HUMAN"]) == {"PF00001", "PF00002"}

def test_merge_sequences_without_reports_writes_an_empty_report(tmp_path):
    """Test the 'no domains' outcome: a sequence without reports gets an empty aggregated report"""
    path = merge_sequences(str(tmp_path), MagicMock(), MagicMock())
    with open(path, encoding="utf-8") as f:
        assert json.load(f) == {}

def test_merge_sequences_unreadable_report_is_an_error(tmp_path):
    """Test that a report that cannot be read stops the merge, with no partial aggregated report written"""
    write_report(tmp_path, "PF00001")
    (tmp_path / "PF00002_report.json").write_text("{not json", encoding="utf-8")
    with pytest.raises(MergeError, match="PF00002_report.json"):
        merge_sequences(str(tmp_path), MagicMock(), MagicMock())
    assert not (tmp_path / "aggregated_report.json").exists()

def test_merge_sequences_report_without_its_keys_is_an_error(tmp_path):
    """Test that a report lacking sequence_id or domain is an error, not silently skipped"""
    (tmp_path / "PF00001_report.json").write_text(json.dumps({"domain": {}}), encoding="utf-8")
    with pytest.raises(MergeError, match="KeyError"):
        merge_sequences(str(tmp_path), MagicMock(), MagicMock())

def test_merge_sequences_existing_aggregated_report_is_an_error(tmp_path):
    """Test that an aggregated report already present is an error (it would be merged into itself) and is left
    untouched"""
    write_report(tmp_path, "PF00001")
    (tmp_path / "aggregated_report.json").write_text('{"kept": true}', encoding="utf-8")
    with pytest.raises(MergeError, match="already exists"):
        merge_sequences(str(tmp_path), MagicMock(), MagicMock())
    assert (tmp_path / "aggregated_report.json").read_text(encoding="utf-8") == '{"kept": true}'


###T main

def test_main_exits_0_on_success(tmp_path):
    """Test that main() returns normally (exit status 0) when the merge succeeds"""
    seq_dir = tmp_path / "seq"; seq_dir.mkdir()
    write_report(seq_dir, "PF00001")
    run_main(seq_dir, tmp_path)
    assert (seq_dir / "aggregated_report.json").exists()

def test_main_exits_1_on_error(tmp_path, capsys):
    """Test that main() exits with status 1 when the merge fails (before, it logged and exited 0), printing the
    reason as its last stderr line (what the step reports)"""
    seq_dir = tmp_path / "seq"; seq_dir.mkdir()
    (seq_dir / "PF00001_report.json").write_text("{not json", encoding="utf-8")
    with pytest.raises(SystemExit) as exc:
        run_main(seq_dir, tmp_path)
    assert exc.value.code == 1
    assert not (seq_dir / "aggregated_report.json").exists()
    last = capsys.readouterr().err.strip().splitlines()[-1]
    assert last.startswith("merge_reports_in_sequences: cannot read") and "PF00001_report.json" in last
