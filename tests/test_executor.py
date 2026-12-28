"""
Unit tests for executor.py: the per-sequence steps run every sequence, then stop the pipeline with the sorted
list of failed sequences and their reasons.
"""

import os
import sys
from unittest.mock import MagicMock

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

import pytest

from executor import load_config, parse_arguments, run_command_outcome, run_per_sequence_step

OK = [sys.executable, "-c", "pass"]
FAIL_A = [sys.executable, "-c", "import sys; print('reason A', file=sys.stderr); sys.exit(1)"]
FAIL_B = [sys.executable, "-c", "import sys; sys.exit(3)"]


###T run_command_outcome

def test_run_command_outcome():
    """Test that a successful command gives None, a failed one its last stderr line, or its return code when it
    printed nothing"""
    logger = MagicMock()
    assert run_command_outcome(OK, logger) is None
    assert run_command_outcome(FAIL_A, logger) == "reason A"
    assert run_command_outcome(FAIL_B, logger) == "return code 3"


###T run_per_sequence_step

def test_run_per_sequence_step_passes_when_every_sequence_succeeds():
    """Test that a step whose sequences all succeed returns normally"""
    logger = MagicMock()
    run_per_sequence_step("STEP", [OK, OK], ["seq-b", "seq-a"], 1, logger)
    logger.error.assert_not_called()

def test_run_per_sequence_step_runs_all_then_fails_with_the_sorted_list(tmp_path):
    """Test that every sequence runs even after a failure (the last one writes a file), and that the step then
    exits 1 listing the failed sequences, sorted, with their reasons"""
    marker = tmp_path / "last_ran"
    last = [sys.executable, "-c", f"open({str(marker)!r}, 'w').write('x')"]
    logger = MagicMock()
    with pytest.raises(SystemExit) as exc:
        run_per_sequence_step("STEP", [FAIL_A, OK, FAIL_B, last], ["seq-z", "seq-ok", "seq-a", "seq-last"], 1, logger)
    assert exc.value.code == 1
    assert marker.exists()
    message = logger.error.call_args_list[-1][0]
    assert message[1:3] == ("STEP", 2)
    assert message[3] == "  seq-a: return code 3\n  seq-z: reason A"


###T load_config

def test_load_config_debug(tmp_path):
    """Test that [Parameters] debug turns the detailed logs on, and that they are off when it is absent"""
    config = tmp_path / "config.ini"
    config.write_text("[Parameters]\nthreads = 2\n", encoding="utf-8")
    assert load_config(str(config))["debug"] is False
    config.write_text("[Parameters]\nthreads = 2\ndebug = true\n", encoding="utf-8")
    assert load_config(str(config))["debug"] is True


def test_load_config_readable_json(tmp_path):
    """Test that [Parameters] readable_json asks for the indented JSON outputs, and that they are compact when it is
    absent"""
    config = tmp_path / "config.ini"
    config.write_text("[Parameters]\nthreads = 2\n", encoding="utf-8")
    assert load_config(str(config))["readable_json"] is False
    config.write_text("[Parameters]\nthreads = 2\nreadable_json = true\n", encoding="utf-8")
    assert load_config(str(config))["readable_json"] is True


@pytest.mark.parametrize("ini, flag, expected", [
    ("", [], False), ("readable_json = true\n", [], True), ("", ["--readable-json"], True),
    ("readable_json = false\n", ["--readable-json"], True)])
def test_parse_arguments_readable_json(tmp_path, monkeypatch, ini, flag, expected):
    """Test that --readable-json, or readable_json in the INI file, reaches the run's arguments"""
    config = tmp_path / "config.ini"
    config.write_text("[Inputs]\nfasta = f.fasta\nhmm = p.hmm\n[Paths]\niprscan_path = i.sh\nresource_dir = r/\n"
                      "output_dir = o/\n[Parameters]\nthreads = 1\n" + ini, encoding="utf-8")
    monkeypatch.setattr("sys.argv", ["executor.py", "-c", str(config)] + flag)
    assert parse_arguments().readable_json is expected


def test_load_config_min_donor_identity(tmp_path):
    """Test that [Parameters] min_donor_identity defaults to 0.0 and parses numeric thresholds"""
    config = tmp_path / "config.ini"
    config.write_text("[Parameters]\nthreads = 2\n", encoding="utf-8")
    assert load_config(str(config))["min_donor_identity"] == 0.0
    config.write_text("[Parameters]\nthreads = 2\nmin_donor_identity = 40\n", encoding="utf-8")
    assert load_config(str(config))["min_donor_identity"] == 40.0
    config.write_text("[Parameters]\nthreads = 2\nmin_donor_identity = 35.5\n", encoding="utf-8")
    assert load_config(str(config))["min_donor_identity"] == 35.5
