"""
Tests for transferring a family's annotations a group of targets at a time (transfer_annotations.py
--chunk-intervals): how the targets are grouped, the alignment lines each group gets, the family report written
target by target, and the option's validation. That the outputs do not change is tested on the fixture, through
both runners, in test_pipeline_fixture.py.
"""

import json
import os
import sys
from argparse import Namespace
from unittest.mock import patch, MagicMock

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import transfer_annotations
from transfer_annotations import FamilyReportWriter, target_groups, lines_for_targets, write_reports
from utils import validate_chunk_intervals, DEFAULT_CHUNK_INTERVALS

# A miniature hmmalign alignment: target A has two hits, B and C one each, D three; D1 and D2 are donors
ALIGNMENT = [
    "# STOCKHOLM 1.0",
    "",
    "sp|P1|A_HUMANtarget//10-50      AC-DE",
    "#=GR sp|P1|A_HUMANtarget//10-50 PP 99.99",
    "D1_HUMAN/1-40                   ACQDE",
    "sp|P1|A_HUMANtarget//60-99      AC-DF",
    "#=GR sp|P1|A_HUMANtarget//60-99 PP 99.99",
    "tr|P2|B_HUMANtarget//5-45       ACKDE",
    "D2_MOUSE/3-44                   AC.DE",
    "tr|P3|C_HUMANtarget//1-30       AC-DE",
    "sp|P4|D_HUMANtarget//1-30       AC-DE",
    "sp|P4|D_HUMANtarget//40-70      AC-DE",
    "sp|P4|D_HUMANtarget//80-120     AC-DE",
    "#=GC RF                         xx.xx",
    "//",
]
A, B, C, D = "sp|P1|A_HUMAN", "tr|P2|B_HUMAN", "tr|P3|C_HUMAN", "sp|P4|D_HUMAN"


# ------------------------------------------------------------------------------------------------ target_groups

def test_groups_follow_alignment_order_and_capacity():
    assert target_groups(ALIGNMENT, 3) == [
        {"targets": [A, B], "intervals": 3},
        {"targets": [C], "intervals": 1},
        {"targets": [D], "intervals": 3},
    ]


def test_a_target_with_more_intervals_than_the_size_forms_its_own_group():
    groups = target_groups(ALIGNMENT, 1)
    assert groups == [
        {"targets": [A], "intervals": 2},
        {"targets": [B], "intervals": 1},
        {"targets": [C], "intervals": 1},
        {"targets": [D], "intervals": 3},
    ]
    # every target appears exactly once, in order
    assert [t for g in groups for t in g["targets"]] == [A, B, C, D]


@pytest.mark.parametrize("size", [0, 7, 8, 100])
def test_whole_family_when_off_or_large_enough(size):
    assert target_groups(ALIGNMENT, size) == [{"targets": [A, B, C, D], "intervals": 7}]


def test_no_targets_gives_no_groups():
    assert target_groups([line for line in ALIGNMENT if "target/" not in line], 2) == []


def test_alignment_given_as_text():
    assert target_groups("\n".join(ALIGNMENT), 3) == target_groups(ALIGNMENT, 3)


def test_target_names_match_the_transfer_dictionary():
    """The groups name targets as extract_target_info_from_hmmalign does, which keys the transfer dictionary"""
    info = transfer_annotations.extract_target_info_from_hmmalign(MagicMock(), MagicMock(), ALIGNMENT)
    assert [t for g in target_groups(ALIGNMENT, 1) for t in g["targets"]] == list(info)
    assert sum(g["intervals"] for g in target_groups(ALIGNMENT, 1)) == sum(len(v) for v in info.values())


# -------------------------------------------------------------------------------------------- lines_for_targets

def test_group_lines_keep_every_donor_and_column_line_and_only_the_group_targets():
    kept = lines_for_targets(ALIGNMENT, {A})
    assert kept == [
        "# STOCKHOLM 1.0",
        "",
        "sp|P1|A_HUMANtarget//10-50      AC-DE",
        "#=GR sp|P1|A_HUMANtarget//10-50 PP 99.99",
        "D1_HUMAN/1-40                   ACQDE",
        "sp|P1|A_HUMANtarget//60-99      AC-DF",
        "#=GR sp|P1|A_HUMANtarget//60-99 PP 99.99",
        "D2_MOUSE/3-44                   AC.DE",
        "#=GC RF                         xx.xx",
        "//",
    ]


def test_group_lines_give_the_same_target_info_as_the_whole_alignment():
    info = transfer_annotations.extract_target_info_from_hmmalign(MagicMock(), MagicMock(), ALIGNMENT)
    for group in target_groups(ALIGNMENT, 1):
        part = transfer_annotations.extract_target_info_from_hmmalign(
            MagicMock(), MagicMock(), lines_for_targets(ALIGNMENT, set(group["targets"])))
        assert part == {t: info[t] for t in group["targets"]}


# ------------------------------------------------------------------------------------------ FamilyReportWriter

TARGET_DATA = {
    A: {"hit_intervals": {"10-50": {"sequence": "ACDE", "length": 4, "annotations": {"positions": {}},
                                     "note": "quote \" newline \n tab \t unicode é 中", "score": 0.1 + 0.2,
                                     "none": None, "flag": True, "empty_list": [], "empty_dict": {},
                                     "nested": [[1, 2], {"a": [3, {"b": None}]}]}}},
    B: {"annotations": "None"},
    C: {},
    D: {"hit_intervals": {"1-30": {"x": [1.5e-07, -2, 10 ** 20]}}},
}


def whole_family_text(pfam_id, sequences):
    """What write_reports writes for the whole family: json.dump with indent 4"""
    return json.dumps({"domain_id": pfam_id, "sequences": sequences}, indent=4)


@pytest.mark.parametrize("split", [[4], [1, 1, 1, 1], [2, 2], [1, 3]])
def test_writer_gives_the_same_text_as_the_whole_family_dump(tmp_path, split):
    writer = FamilyReportWriter(str(tmp_path))
    names = list(TARGET_DATA)
    position = 0
    for size in split:  # one call of write_reports per group adds that group's targets
        for name in names[position:position + size]:
            writer.add("PF00069", name, TARGET_DATA[name])
        position += size
    writer.close()
    with open(tmp_path / "PF00069" / "PF00069_report.json", encoding="utf-8") as f:
        assert f.read() == whole_family_text("PF00069", TARGET_DATA)


def test_writer_with_one_target(tmp_path):
    writer = FamilyReportWriter(str(tmp_path))
    writer.add("PF00001", C, {})
    writer.close()
    assert (tmp_path / "PF00001" / "PF00001_report.json").read_text(encoding="utf-8") == \
        whole_family_text("PF00001", {C: {}})


def test_writer_without_targets_writes_nothing(tmp_path):
    writer = FamilyReportWriter(str(tmp_path))
    writer.close()
    assert not (tmp_path / "PF00001").exists()


def test_writer_refuses_another_family(tmp_path):
    writer = FamilyReportWriter(str(tmp_path))
    writer.add("PF00001", A, {})
    with pytest.raises(ValueError):
        writer.add("PF00002", B, {})


def transfer_dict_of(names):
    return {"domain": {"PF00069": {"sequence_id": {name: TARGET_DATA[name] for name in names}}}}


def test_write_reports_in_groups_equals_write_reports_whole(tmp_path):
    """The whole family through write_reports, and the same family in groups through a FamilyReportWriter, give the
    same files: the family report and every per-target report"""
    logger, multi_logger = MagicMock(), MagicMock()
    logger.isEnabledFor.return_value = False
    whole, grouped = tmp_path / "whole", tmp_path / "grouped"
    write_reports(logger, multi_logger, transfer_dict_of(TARGET_DATA), str(whole))
    writer = FamilyReportWriter(str(grouped))
    for names in ([A, B], [C], [D]):
        write_reports(logger, multi_logger, transfer_dict_of(names), str(grouped), family_report=writer)
    writer.close()
    files = lambda root: sorted(os.path.relpath(os.path.join(d, f), root) for d, _, fs in os.walk(root) for f in fs)
    assert files(whole) == files(grouped)
    assert len(files(whole)) == 1 + len(TARGET_DATA)
    for rel in files(whole):
        assert (whole / rel).read_bytes() == (grouped / rel).read_bytes(), rel


# ------------------------------------------------------------------------------------------------ the option

@pytest.mark.parametrize("raw, expected", [("0", 0), ("16", 16), (" 3 ", 3), (5, 5), ("007", 7)])
def test_validate_chunk_intervals_valid(raw, expected):
    assert validate_chunk_intervals(raw) == expected


@pytest.mark.parametrize("raw", ["-1", "1.5", "x", "", None, True, False, 2.0, "1e3"])
def test_validate_chunk_intervals_invalid(raw):
    with pytest.raises(ValueError, match="transfer_chunk_intervals must be a whole number"):
        validate_chunk_intervals(raw)


def test_default_is_16():
    assert DEFAULT_CHUNK_INTERVALS == 16


def test_transfer_cli_default_and_value():
    base = ["transfer_annotations.py", "-iA", "x/PF00001_hmmalign.sth", "-r", "r", "-d", "PF00001", "-o", "o"]
    with patch.object(sys, "argv", base):
        assert transfer_annotations.parse_arguments().chunk_intervals == 16
    with patch.object(sys, "argv", base + ["--chunk-intervals", "0"]):
        assert transfer_annotations.parse_arguments().chunk_intervals == 0


@pytest.mark.parametrize("bad", ["-1", "1.5", "x"])
def test_transfer_cli_rejects_bad_values(bad, capsys):
    argv = ["transfer_annotations.py", "-iA", "x/PF00001_hmmalign.sth", "-r", "r", "-d", "PF00001", "-o", "o",
            "--chunk-intervals", bad]
    with patch.object(sys, "argv", argv), pytest.raises(SystemExit):
        transfer_annotations.parse_arguments()
    assert "Invalid --chunk-intervals value" in capsys.readouterr().err


# ------------------------------------------------------------------------------------------------ main()

def test_main_stops_when_a_group_gives_no_transfer_dictionary(tmp_path):
    """A group without results would leave the family report without its targets: main stops instead"""
    args = Namespace(dom_align=str(tmp_path / "PF00001_hmmalign.sth"), resource_dir=str(tmp_path),
                     domain_accession="PF00001", output_dir=str(tmp_path / "out"), eco_codes=[],
                     log=str(tmp_path / "t.log"), chunk_intervals=1)
    logger = MagicMock()
    with patch("transfer_annotations.parse_arguments", return_value=args), \
         patch("transfer_annotations.get_logger", return_value=(logger, None)), \
         patch("transfer_annotations.read_files", return_value=(ALIGNMENT, {"D1_HUMAN": {}})), \
         patch("transfer_annotations.transfer_target_group", return_value={"domain": {"pfam_id": {}}}), \
         patch("transfer_annotations.write_reports") as mock_write, \
         pytest.raises(SystemExit) as exit_info:
        transfer_annotations.main()
    assert exit_info.value.code == 1
    mock_write.assert_not_called()


def test_main_transfers_each_group_with_its_lines_and_sums_the_summary(tmp_path):
    args = Namespace(dom_align=str(tmp_path / "PF00001_hmmalign.sth"), resource_dir=str(tmp_path),
                     domain_accession="PF00001", output_dir=str(tmp_path / "out"), eco_codes=[],
                     log=str(tmp_path / "t.log"), chunk_intervals=3)
    seen = []

    def fake_group(domain_logger, multi_logger, lines, *rest):
        names = list(transfer_annotations.extract_target_info_from_hmmalign(MagicMock(), MagicMock(), lines))
        seen.append(names)
        return {"domain": {"PF00001": {"sequence_id": {n: {"hit_intervals": {}} for n in names}}}}

    logger = MagicMock()
    with patch("transfer_annotations.parse_arguments", return_value=args), \
         patch("transfer_annotations.get_logger", return_value=(logger, None)), \
         patch("transfer_annotations.read_files", return_value=(ALIGNMENT, {"D1_HUMAN": {}})), \
         patch("transfer_annotations.transfer_target_group", side_effect=fake_group):
        transfer_annotations.main()
    assert seen == [[A, B], [C], [D]]
    family = json.loads((tmp_path / "out" / "PF00001" / "PF00001_report.json").read_text(encoding="utf-8"))
    assert list(family["sequences"]) == [A, B, C, D]
    summary = [c for c in logger.info.call_args_list if "SUMMARY" in str(c.args[0])]
    assert summary and summary[-1].args[2] == 4  # targets summed over the groups
