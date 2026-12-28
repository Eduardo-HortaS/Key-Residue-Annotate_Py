"""
Tests for reindent_outputs.py, which writes a readable copy of a finished KRA run whose large JSON outputs are
compact: the copy must equal, in every file, the run KRA writes with --readable-json, and the run it reads must
not change. The two runs compared here are built with KRA's own writers (write_reports, merge_sequences,
write_range_views, summarise_views, write_view_summary, write_run_summary), once compact and once readable.
"""
import hashlib
import json
import logging
import os
import subprocess
import sys
from unittest.mock import MagicMock

import pytest

REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
sys.path.append(REPO_DIR)

import make_view_jsons
import merge_reports_in_sequences
import transfer_annotations
from make_run_summary import write_run_summary
from reindent_outputs import reindent_run

HIT = "sp|P12345|HIT_HUMAN"
NO_HIT = "sp|P99999|NOHIT_HUMAN"
TRANSFER = {"domain": {"PF00001": {"sequence_id": {HIT: {"hit_intervals": {"2-9": {"x": [1, 2.5, "é"]}}}}}}}
VIEW = {"sequence_id": HIT, "domain": {"PF00001": {"2-9": {
    "data": {"hit_start": 2, "hit_end": 9, "donor_identity": {"closest": {"identity": 87.5}},
             "annotations": {"BINDING | ATP": {"5-5": {"hit": {"5": True}, "essentials": {"type": "BINDING"}}}},
             "conservations": {}},
    "indices": {"annotations": {"matches": {"5": ["BINDING | ATP"]}}}}}}}


def build_run(out, readable, executor_layout=False):
    """A finished run of two sequences (one with a hit, one without) in the Nextflow layout (out/sequences/<seq>/)
    or the executor's (out/<seq>/, beside a family folder, batches/ and pipeline_info/)."""
    root = out if executor_layout else os.path.join(out, "sequences")
    os.makedirs(root)
    logger = logging.getLogger("test_reindent_outputs")
    transfer_annotations.write_reports(MagicMock(), MagicMock(), TRANSFER, root, readable_json=readable)
    folders = [HIT.replace("|", "-"), NO_HIT.replace("|", "-")]
    os.makedirs(os.path.join(root, folders[1]))
    for folder in folders:
        merge_reports_in_sequences.merge_sequences(os.path.join(root, folder), MagicMock(), MagicMock(),
                                                   readable_json=readable)
    written = make_view_jsons.write_range_views(VIEW, os.path.join(root, folders[0]), folders[0], logger, MagicMock(),
                                                readable_json=readable)
    make_view_jsons.write_view_summary(os.path.join(root, folders[0]), make_view_jsons.summarise_views(HIT, written))
    make_view_jsons.write_view_summary(os.path.join(root, folders[1]), make_view_jsons.summarise_views(None, {}))
    write_run_summary(root, folders, os.path.join(out, "run_summary.json"))
    os.makedirs(os.path.join(out, "pipeline_info"))
    with open(os.path.join(out, "pipeline_info", "kra_settings.json"), "w", encoding="utf-8") as f:
        json.dump({"identity_detail": "summary"}, f, indent=4)
    if executor_layout:
        os.makedirs(os.path.join(out, "PF00001"))
        with open(os.path.join(out, "PF00001", "domain_info.json"), "w", encoding="utf-8") as f:
            json.dump({"a": 1}, f, indent=4)
        os.makedirs(os.path.join(out, "batches"))
    return out


def listing(top):
    """{relative path: md5} of every file under top"""
    result = {}
    for dirpath, _, filenames in os.walk(top):
        for name in filenames:
            path = os.path.join(dirpath, name)
            with open(path, "rb") as f:
                result[os.path.relpath(path, top)] = hashlib.md5(f.read()).hexdigest()
    return result


@pytest.mark.parametrize("executor_layout", [False, True])
def test_copy_of_compact_run_equals_readable_run(tmp_path, executor_layout):
    compact = build_run(str(tmp_path / "compact"), False, executor_layout)
    readable = build_run(str(tmp_path / "readable"), True, executor_layout)
    assert listing(compact) != listing(readable)  # the two layouts really differ
    before = listing(compact)
    reindent_run(compact, str(tmp_path / "copy"))
    assert listing(str(tmp_path / "copy")) == listing(readable)
    assert listing(compact) == before


def test_view_bytes_follow_the_new_files(tmp_path):
    compact = build_run(str(tmp_path / "compact"), False)
    reindent_run(compact, str(tmp_path / "copy"))
    seq = tmp_path / "copy" / "sequences" / HIT.replace("|", "-")
    with open(seq / "view_summary.json", encoding="utf-8") as f:
        summary = json.load(f)
    size = os.path.getsize(seq / "PF00001_ranges.json")
    assert summary["view_bytes"] == size and summary["families"]["PF00001"]["view_bytes"] == size
    with open(tmp_path / "copy" / "run_summary.json", encoding="utf-8") as f:
        assert json.load(f)["proteins"][HIT.replace("|", "-")]["view_bytes"] == size


def test_readable_run_is_copied_unchanged(tmp_path):
    readable = build_run(str(tmp_path / "readable"), True)
    reindent_run(readable, str(tmp_path / "copy"))
    assert listing(str(tmp_path / "copy")) == listing(readable)


def test_run_without_summary_files_is_reindented(tmp_path):
    """A run from before the summaries (no view_summary.json, no run_summary.json) gets its JSON re-indented only"""
    compact = build_run(str(tmp_path / "compact"), False)
    readable = build_run(str(tmp_path / "readable"), True)
    for run in (compact, readable):
        os.remove(os.path.join(run, "run_summary.json"))
        for folder in os.listdir(os.path.join(run, "sequences")):
            os.remove(os.path.join(run, "sequences", folder, "view_summary.json"))
    reindent_run(compact, str(tmp_path / "copy"))
    assert listing(str(tmp_path / "copy")) == listing(readable)


def test_refuses_an_existing_destination_and_a_missing_source(tmp_path):
    compact = build_run(str(tmp_path / "compact"), False)
    (tmp_path / "copy").mkdir()
    with pytest.raises(FileExistsError):
        reindent_run(compact, str(tmp_path / "copy"))
    with pytest.raises(FileNotFoundError):
        reindent_run(str(tmp_path / "none"), str(tmp_path / "copy2"))
    assert not (tmp_path / "copy2").exists()


def test_refuses_a_destination_inside_the_source(tmp_path):
    compact = build_run(str(tmp_path / "compact"), False)
    before = listing(compact)
    with pytest.raises(ValueError):
        reindent_run(compact, os.path.join(compact, "readable"))
    assert listing(compact) == before


def test_cli(tmp_path):
    compact = build_run(str(tmp_path / "compact"), False)
    readable = build_run(str(tmp_path / "readable"), True)
    script = os.path.join(REPO_DIR, "reindent_outputs.py")
    result = subprocess.run([sys.executable, script, compact, str(tmp_path / "copy")], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    assert listing(str(tmp_path / "copy")) == listing(readable)
    again = subprocess.run([sys.executable, script, compact, str(tmp_path / "copy")], capture_output=True, text=True)
    assert again.returncode == 1 and "reindent_outputs:" in again.stderr
