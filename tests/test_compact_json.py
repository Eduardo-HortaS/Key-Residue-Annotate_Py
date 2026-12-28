"""
Tests for the JSON layout of KRA's three large outputs: per-protein reports (transfer_annotations.py), aggregated
reports (merge_reports_in_sequences.py) and range views (make_view_jsons.py). By default they are written compact
(no whitespace); with --readable-json they are written as before the option, indented by 4, 4 and 2 spaces. The
data is the same either way.
"""
import json
import logging
import os
import sys
from unittest.mock import MagicMock

import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import make_view_jsons
import merge_reports_in_sequences
import transfer_annotations
from utils import json_layout

COMPACT = {"separators": (",", ":")}
TARGET = "sp|P12345|TEST_HUMAN"
FOLDER = "sp-P12345-TEST_HUMAN"
REPORT = {"sequence_id": TARGET, "domain": {"PF00001": {"hit_intervals": {"2-9": {"annotations": {"n": [1, 2]}}}}}}


def read(path):
    with open(path, encoding="utf-8") as f:
        return f.read()


@pytest.mark.parametrize("readable, indent, expected", [
    (False, 4, COMPACT), (False, 2, COMPACT), (True, 4, {"indent": 4}), (True, 2, {"indent": 2})])
def test_json_layout(readable, indent, expected):
    assert json_layout(readable, indent) == expected


@pytest.mark.parametrize("readable", [False, True])
def test_write_reports_layout(tmp_path, readable):
    transfer_dict = {"domain": {"PF00001": {"sequence_id": {TARGET: REPORT["domain"]["PF00001"]}}}}
    if readable:
        transfer_annotations.write_reports(MagicMock(), MagicMock(), transfer_dict, str(tmp_path), readable_json=True)
    else:
        transfer_annotations.write_reports(MagicMock(), MagicMock(), transfer_dict, str(tmp_path))
    text = read(tmp_path / FOLDER / "PF00001_report.json")
    assert text == (json.dumps(REPORT, indent=4) if readable else json.dumps(REPORT, **COMPACT))


@pytest.mark.parametrize("readable", [False, True])
def test_merge_sequences_layout(tmp_path, readable):
    (tmp_path / "PF00001_report.json").write_text(json.dumps(REPORT, indent=4), encoding="utf-8")
    if readable:
        path = merge_reports_in_sequences.merge_sequences(str(tmp_path), MagicMock(), MagicMock(), readable_json=True)
    else:
        path = merge_reports_in_sequences.merge_sequences(str(tmp_path), MagicMock(), MagicMock())
    aggregated = {TARGET: REPORT["domain"]}
    assert read(path) == (json.dumps(aggregated, indent=4) if readable else json.dumps(aggregated, **COMPACT))


@pytest.mark.parametrize("readable", [False, True])
def test_write_range_views_layout_and_size(tmp_path, readable):
    transformed = {"sequence_id": TARGET, "domain": {"PF00001": {"2-9": {"data": {"x": ["a", 1]}, "indices": {}}}}}
    logger = logging.getLogger("test_compact_json")
    if readable:
        written = make_view_jsons.write_range_views(transformed, str(tmp_path), FOLDER, logger, MagicMock(),
                                                    readable_json=True)
    else:
        written = make_view_jsons.write_range_views(transformed, str(tmp_path), FOLDER, logger, MagicMock())
    path = tmp_path / "PF00001_ranges.json"
    text = read(path)
    view = {"view_version": make_view_jsons.VIEW_VERSION, **transformed}
    assert text == (json.dumps(view, indent=2) if readable else json.dumps(view, **COMPACT))
    assert written["PF00001"][1] == os.path.getsize(path)


@pytest.mark.parametrize("module, required", [
    (transfer_annotations, ["-iA", "a.sth", "-r", "res", "-d", "PF00001", "-o", "out"]),
    (merge_reports_in_sequences, ["-s", FOLDER, "-sd", "seq"]),
    (make_view_jsons, ["-sD", "seq", "-s", FOLDER]),
])
def test_parse_arguments_readable_json(monkeypatch, module, required):
    monkeypatch.setattr("sys.argv", ["script.py"] + required)
    assert module.parse_arguments().readable_json is False
    monkeypatch.setattr("sys.argv", ["script.py"] + required + ["--readable-json"])
    assert module.parse_arguments().readable_json is True


def test_merge_main_passes_the_option(tmp_path, monkeypatch):
    (tmp_path / "PF00001_report.json").write_text(json.dumps(REPORT, indent=4), encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["merge_reports_in_sequences.py", "-s", FOLDER, "-sd", str(tmp_path),
                                     "-l", str(tmp_path / "m.log"), "--readable-json"])
    merge_reports_in_sequences.main()
    assert read(tmp_path / "aggregated_report.json") == json.dumps({TARGET: REPORT["domain"]}, indent=4)


@pytest.mark.parametrize("readable", [False, True])
def test_make_view_jsons_main_passes_the_option(tmp_path, monkeypatch, readable):
    seq_dir = tmp_path / FOLDER
    seq_dir.mkdir()
    aggregated = {TARGET: {"PF00001": {"hit_intervals": {"2-3": {
        "annotations": {"positions": {}, "indices": {"matches": {}, "misses": {}}},
        "conservations": {"positions": {}, "indices": {"matches": {}, "misses": {}}},
        "annotation_ranges": {}, "conservation_ranges": {}, "position_conversion": {},
        "sequence": "MK", "length": 2, "hit_start": 2, "hit_end": 3}}}}}
    (seq_dir / "aggregated_report.json").write_text(json.dumps(aggregated, indent=4), encoding="utf-8")
    argv = ["make_view_jsons.py", "-sD", str(seq_dir), "-s", FOLDER, "-l", str(tmp_path / "v.log")]
    monkeypatch.setattr("sys.argv", argv + (["--readable-json"] if readable else []))
    make_view_jsons.main()
    text = read(seq_dir / "PF00001_ranges.json")
    data = json.loads(text)
    assert text == (json.dumps(data, indent=2) if readable else json.dumps(data, **COMPACT))
    with open(seq_dir / "view_summary.json", encoding="utf-8") as f:
        summary = json.load(f)
    assert summary["families"]["PF00001"]["view_bytes"] == len(text.encode())
