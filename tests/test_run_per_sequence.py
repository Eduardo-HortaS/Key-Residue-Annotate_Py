"""
Tests for bin/run_per_sequence.sh, the parallel per-sequence runner of the MERGE_REPORTS and MAKE_VIEW_JSONS
Nextflow modules (the counterpart of executor.run_per_sequence_step): every sequence runs, several at a time; only
then does the step fail, listing the failed sequences sorted, each with the last non-empty line of its stderr.
"""

import os
import subprocess
import time

import pytest

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HELPER = os.path.join(REPO_DIR, "bin", "run_per_sequence.sh")

# A per-sequence command: records its arguments in the sequence directory, sleeps SLEEP seconds, and fails (exit 1)
# for the names listed in FAIL, writing two reason lines and a blank line to stderr.
FAKE = """#!/usr/bin/env bash
name=$1
dir=$2
printf '%s\\n%s\\n' "$name" "$dir" > "$dir/ran"
sleep "${SLEEP:-0}"
for f in $FAIL; do
    if [ "$f" = "$name" ]; then
        echo "noise for $name" >&2
        echo "reason for $name" >&2
        echo "" >&2
        exit 1
    fi
done
exit 0
"""


def make_sequences(root, names):
    for name in names:
        os.makedirs(os.path.join(root, "sequences", name))
    fake = os.path.join(root, "fake.sh")
    with open(fake, "w", encoding="utf-8") as f:
        f.write(FAKE)
    os.chmod(fake, 0o755)
    return fake


def run_helper(root, *args, fail="", sleep="0"):
    env = dict(os.environ, FAIL=fail, SLEEP=sleep)
    return subprocess.run(["bash", HELPER, *args], cwd=root, env=env, capture_output=True, text=True, check=False)


NAMES = ["sp-P0AAK7-2-NRFC_ECOLI", "tr-A7K9T9-A7K9T9_9PHYC", "custom.name", "sp-Q9NU22-MDN1_HUMAN"]


def test_every_sequence_runs_and_the_step_passes(tmp_path):
    fake = make_sequences(tmp_path, NAMES)
    result = run_helper(tmp_path, "STEP", "3", fake)
    assert result.returncode == 0, result.stderr
    assert result.stderr == ""
    for name in NAMES:
        with open(tmp_path / "sequences" / name / "ran", encoding="utf-8") as f:
            # the name and the directory as the serial loop passed them: sequences/<name>/ with the trailing slash
            assert f.read().splitlines() == [name, f"sequences/{name}/"]
        assert (tmp_path / "errors" / f"{name}.err").exists()
    assert (tmp_path / "failed_sequences.txt").read_text() == ""


@pytest.mark.parametrize("jobs", ["1", "4"])
def test_failures_are_listed_sorted_with_their_reasons_after_every_sequence_ran(tmp_path, jobs):
    fake = make_sequences(tmp_path, NAMES)
    failing = ["tr-A7K9T9-A7K9T9_9PHYC", "custom.name"]
    result = run_helper(tmp_path, "MERGE_REPORTS", jobs, fake, fail=" ".join(failing))
    assert result.returncode == 1
    assert result.stderr.splitlines() == [
        "MERGE_REPORTS: 2 sequence(s) failed:",
        "  custom.name: reason for custom.name",
        "  tr-A7K9T9-A7K9T9_9PHYC: reason for tr-A7K9T9-A7K9T9_9PHYC",
    ]
    assert (tmp_path / "failed_sequences.txt").read_text().splitlines() == sorted(failing)
    for name in NAMES:  # the failures did not stop the other sequences
        assert (tmp_path / "sequences" / name / "ran").exists()


def test_sequences_run_in_parallel(tmp_path):
    names = [f"seq{i}" for i in range(4)]
    fake = make_sequences(tmp_path, names)
    start = time.monotonic()
    result = run_helper(tmp_path, "STEP", "4", fake, sleep="1")
    elapsed = time.monotonic() - start
    assert result.returncode == 0, result.stderr
    assert elapsed < 3, f"4 one-second sequences with 4 jobs took {elapsed:.1f} s"


def test_one_job_runs_one_sequence_at_a_time(tmp_path):
    names = [f"seq{i}" for i in range(3)]
    fake = make_sequences(tmp_path, names)
    start = time.monotonic()
    result = run_helper(tmp_path, "STEP", "1", fake, sleep="1")
    assert result.returncode == 0, result.stderr
    assert time.monotonic() - start >= 3


def test_an_exported_shell_function_can_be_the_command(tmp_path):
    """As the modules call it: a function defined and exported in the task script"""
    make_sequences(tmp_path, ["a", "b"])
    script = f"""
    one() {{ printf '%s %s\\n' "$1" "$2" > "$2/fn"; }}
    export -f one
    bash {HELPER} STEP 2 one
    """
    result = subprocess.run(["bash", "-c", script], cwd=tmp_path, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "sequences" / "a" / "fn").read_text() == "a sequences/a/\n"
    assert (tmp_path / "sequences" / "b" / "fn").read_text() == "b sequences/b/\n"


def test_no_sequence_directory_passes(tmp_path):
    os.makedirs(tmp_path / "sequences")
    result = run_helper(tmp_path, "STEP", "2", "false")
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "failed_sequences.txt").read_text() == ""


@pytest.mark.parametrize("args", [["STEP", "0", "true"], ["STEP", "x", "true"], ["STEP", "2"], ["STEP"]])
def test_usage_errors_exit_2(tmp_path, args):
    result = run_helper(tmp_path, *args)
    assert result.returncode == 2
    assert "usage" in result.stderr
