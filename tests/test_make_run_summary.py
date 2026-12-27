"""
Tests for make_run_summary.py: joins every sequence folder's view_summary.json into one run_summary.json.
"""
import json
import os
import subprocess
import sys

import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from make_run_summary import build_run_summary, write_run_summary

SCRIPT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "make_run_summary.py")


def summary(sequence_id, view_bytes, version=1):
    families = {"PF00001": {"view_bytes": view_bytes, "hits": {}}} if view_bytes else {}
    return {"summary_version": version, "sequence_id": sequence_id, "view_bytes": view_bytes, "types": {},
            "families": families}


def make_folder(root, name, content):
    os.makedirs(os.path.join(root, name))
    if content is not None:
        with open(os.path.join(root, name, "view_summary.json"), "w", encoding="utf-8") as f:
            json.dump(content, f)


def without_version(content):
    return {k: v for k, v in content.items() if k != "summary_version"}


@pytest.fixture
def root(tmp_path):
    root = str(tmp_path / "sequences")
    make_folder(root, "tr-B2-B_HUMAN", summary("tr|B2|B_HUMAN", 20))
    make_folder(root, "sp-A1-A_HUMAN", summary("sp|A1|A_HUMAN", 10))
    make_folder(root, "sp-C3-NOHIT_HUMAN", summary(None, 0))
    return root


def test_joins_folders_sorted_without_their_version(root):
    folders = ["tr-B2-B_HUMAN", "sp-C3-NOHIT_HUMAN", "sp-A1-A_HUMAN"]
    run = build_run_summary(root, folders)
    assert run == {"summary_version": 1, "proteins": {
        "sp-A1-A_HUMAN": without_version(summary("sp|A1|A_HUMAN", 10)),
        "sp-C3-NOHIT_HUMAN": without_version(summary(None, 0)),
        "tr-B2-B_HUMAN": without_version(summary("tr|B2|B_HUMAN", 20)),
    }}
    assert list(run["proteins"]) == ["sp-A1-A_HUMAN", "sp-C3-NOHIT_HUMAN", "tr-B2-B_HUMAN"]


def test_refuses_folders_without_a_summary_naming_them(root):
    make_folder(root, "sp-D4-FAILED_HUMAN", None)
    make_folder(root, "sp-E5-FAILED_HUMAN", None)
    with pytest.raises(ValueError) as error:
        build_run_summary(root, ["sp-A1-A_HUMAN", "sp-E5-FAILED_HUMAN", "sp-D4-FAILED_HUMAN"])
    assert "2 sequence folder(s) without view_summary.json: sp-D4-FAILED_HUMAN, sp-E5-FAILED_HUMAN" in str(error.value)


def test_refuses_another_summary_version_naming_the_folder(root):
    make_folder(root, "sp-F6-OLD_HUMAN", summary("sp|F6|OLD_HUMAN", 5, version=2))
    with pytest.raises(ValueError) as error:
        build_run_summary(root, ["sp-A1-A_HUMAN", "sp-F6-OLD_HUMAN"])
    assert "sp-F6-OLD_HUMAN" in str(error.value) and "summary_version 2" in str(error.value)


def test_write_is_compact_json(root, tmp_path):
    output = str(tmp_path / "run_summary.json")
    write_run_summary(root, ["sp-A1-A_HUMAN"], output)
    with open(output, encoding="utf-8") as f:
        text = f.read()
    assert text == json.dumps(build_run_summary(root, ["sp-A1-A_HUMAN"]), separators=(",", ":"))


def test_cli_joins_every_folder_and_ignores_files(root, tmp_path):
    with open(os.path.join(root, "failed_sequences.txt"), "w", encoding="utf-8") as f:
        f.write("")
    output = str(tmp_path / "run_summary.json")
    result = subprocess.run([sys.executable, SCRIPT, "--sequences-dir", root, "--output", output],
                            capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    with open(output, encoding="utf-8") as f:
        assert list(json.load(f)["proteins"]) == ["sp-A1-A_HUMAN", "sp-C3-NOHIT_HUMAN", "tr-B2-B_HUMAN"]


def test_cli_fails_with_the_reason_and_writes_nothing(root, tmp_path):
    make_folder(root, "sp-D4-FAILED_HUMAN", None)
    output = str(tmp_path / "run_summary.json")
    result = subprocess.run([sys.executable, SCRIPT, "--sequences-dir", root, "--output", output],
                            capture_output=True, text=True, check=False)
    assert result.returncode == 1
    assert result.stderr.strip().splitlines()[-1] == \
        "make_run_summary: 1 sequence folder(s) without view_summary.json: sp-D4-FAILED_HUMAN"
    assert not os.path.exists(output)
