"""
Tests for the per-protein view summary (view_summary.json) that make_view_jsons.py writes beside the range views.

The expected values below are counted by hand from the small views built here, not computed by the code under test.
The summary's marks follow the viewer (kra-electron-app, proteinTracks.ts buildTypeTracks with no identity filter):
one mark per annotation type and position over the whole protein, "all" when every range entry of that type holding
the position has hit true there, "none" when none has, "some" otherwise.
"""
import json
import os
import sys
from unittest.mock import patch

import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

from make_view_jsons import SUMMARY_VERSION, main, summarise_views


def entry(hits, annotation_type=None):
    """A range entry as make_view_jsons writes it: per-position hit map, essentials.type when given"""
    essentials = {"count": {pos: 1 for pos in hits}}
    if annotation_type is not None:
        essentials["type"] = annotation_type
    return {"essentials": essentials, "hit": dict(hits)}


def view(sequence_id, pfam, intervals):
    return {"sequence_id": sequence_id, "domain": {pfam: intervals}}


def interval(start, end, annotations=None, conservations=None, donor_identity="absent"):
    data = {"sequence": "X" * (end - start + 1), "length": end - start + 1, "hit_start": start, "hit_end": end,
            "annotations": annotations or {}, "conservations": conservations or {}}
    if donor_identity != "absent":
        data["donor_identity"] = donor_identity
    return {"data": data, "indices": {}}


SEQ = "sp|P00001|TEST_HUMAN"


@pytest.fixture
def two_family_views():
    """PF00001 one hit; PF00002 two hits, given in reverse order. BINDING at 12 and 13 in both families."""
    pf1 = view(SEQ, "PF00001", {
        "10-20": interval(10, 20, annotations={
            "BINDING | ATP": {"12-13": entry({"12": True, "13": False}, "BINDING")},
            "BINDING | Mg": {"13-13": entry({"13": True}, "BINDING")},
            "DISULFID": {"15-15": entry({"15": False})},  # no essentials.type: taken from the key
        }, conservations={"conserved_positions": {
            "11-11": {"conservation": {"11": 0.9}, "hit": {"11": True}, "cons_residue": {"11": "A"},
                      "target_residue": {"11": "A"}},
            "14-14": {"conservation": {"14": 0.85}, "hit": {"14": False}, "cons_residue": {"14": "G"},
                      "target_residue": {"14": "S"}},
        }}, donor_identity={"closest": {"identity": 55.5, "rep_primary_accession": "P99999",
                                        "rep_mnemo_name": "DONOR_HUMAN", "tier": "seed"}, "donors_compared": 3}),
    })
    pf2 = view(SEQ, "PF00002", {
        "40-50": interval(40, 50, donor_identity={"closest": None, "donors_compared": 0}),
        "12-30": interval(12, 30, annotations={
            "BINDING | X": {"12-12": entry({"12": False}, "BINDING")},
            "Foo | bar": {"20-20": entry({"20": True}, "MOD_RES")},  # essentials.type wins over the key
        }),
    })
    return {"PF00002": (pf2, 222), "PF00001": (pf1, 111)}


def test_summary_counts_marks_ranges_and_conserved(two_family_views):
    summary = summarise_views(SEQ, two_family_views)
    assert summary == {
        "summary_version": 1,
        "sequence_id": SEQ,
        "view_bytes": 333,
        "types": {
            # 12: PF00001 hit, PF00002 miss -> some; 13: ATP miss, Mg hit -> some
            "BINDING": {"ranges": 3, "positions": {"all": 0, "some": 2, "none": 0}},
            "DISULFID": {"ranges": 1, "positions": {"all": 0, "some": 0, "none": 1}},
            "MOD_RES": {"ranges": 1, "positions": {"all": 1, "some": 0, "none": 0}},
        },
        "families": {
            "PF00001": {"view_bytes": 111, "hits": {
                "10-20": {"start": 10, "end": 20, "closest_identity": 55.5,
                          "ranges": {"BINDING": 2, "DISULFID": 1}, "conserved": {"positions": 2, "matched": 1}},
            }},
            "PF00002": {"view_bytes": 222, "hits": {
                "12-30": {"start": 12, "end": 30, "closest_identity": None,
                          "ranges": {"BINDING": 1, "MOD_RES": 1}, "conserved": {"positions": 0, "matched": 0}},
                "40-50": {"start": 40, "end": 50, "closest_identity": None,
                          "ranges": {}, "conserved": {"positions": 0, "matched": 0}},
            }},
        },
    }
    assert SUMMARY_VERSION == 1


def test_summary_orders_types_families_and_hits(two_family_views):
    summary = summarise_views(SEQ, two_family_views)
    assert list(summary["types"]) == ["BINDING", "DISULFID", "MOD_RES"]
    assert list(summary["families"]) == ["PF00001", "PF00002"]
    assert list(summary["families"]["PF00002"]["hits"]) == ["12-30", "40-50"]
    assert list(summary["families"]["PF00001"]["hits"]["10-20"]["ranges"]) == ["BINDING", "DISULFID"]


def test_summary_all_marks_when_every_entry_matches():
    views = {"PF00003": (view(SEQ, "PF00003", {"1-9": interval(1, 9, annotations={
        "ACT_SITE | a": {"3-4": entry({"3": True, "4": True}, "ACT_SITE")},
        "ACT_SITE | b": {"4-4": entry({"4": True}, "ACT_SITE")},
    })}), 10)}
    assert summarise_views(SEQ, views)["types"] == {
        "ACT_SITE": {"ranges": 2, "positions": {"all": 2, "some": 0, "none": 0}}}


def test_summary_without_views():
    assert summarise_views(None, {}) == {"summary_version": 1, "sequence_id": None, "view_bytes": 0,
                                         "types": {}, "families": {}}


###T main: view_summary.json beside the views

AGGREGATED = {SEQ: {"PF00001": {"hit_intervals": {"10-20": {
    "sequence": "X" * 11, "length": 11, "hit_start": 10, "hit_end": 20,
    "annotations": {
        "positions": {
            "12": {"BINDING | ATP": {"essentials": {"type": "BINDING", "description": "ATP", "count": 2,
                                                    "annot_residue": "K", "target_residue": "K"}, "hit": True}},
            "13": {"BINDING | ATP": {"essentials": {"type": "BINDING", "description": "ATP", "count": 1,
                                                    "annot_residue": "R", "target_residue": "S"}, "hit": False}},
        },
        "indices": {"matches": ["12"], "misses": ["13"]},
    },
    "annotation_ranges": {"BINDING | ATP": {"ranges": [[12, 13]]}},
    "conservations": {"positions": {"11": {"conservation": 0.9, "hit": True, "cons_residue": "A",
                                           "target_residue": "A"}},
                      "indices": {"matches": ["11"], "misses": []}},
    "conservation_ranges": {"conserved_positions": {"ranges": [[11, 11]]}},
    "position_conversion": {},
}}}}}


def run_main(sequence_dir, folder, report):
    os.makedirs(sequence_dir, exist_ok=True)
    with open(os.path.join(sequence_dir, "aggregated_report.json"), "w", encoding="utf-8") as f:
        json.dump(report, f)
    argv = ["make_view_jsons.py", "-sD", str(sequence_dir), "-s", folder,
            "-l", os.path.join(str(sequence_dir), "view.log")]
    with patch.object(sys, "argv", argv):
        try:
            main()
        except SystemExit as e:
            return e.code
    return 0


def read_json(path):
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def test_main_writes_the_summary_of_the_views_it_wrote(tmp_path):
    folder = "sp-P00001-TEST_HUMAN"
    sequence_dir = tmp_path / folder
    assert run_main(sequence_dir, folder, AGGREGATED) == 0
    view_path = sequence_dir / "PF00001_ranges.json"
    summary = read_json(sequence_dir / "view_summary.json")
    # the summary of the file as written, with its size on disk
    assert summary == summarise_views(SEQ, {"PF00001": (read_json(view_path), os.path.getsize(view_path))})
    assert summary["view_bytes"] == os.path.getsize(view_path) > 0
    hit = summary["families"]["PF00001"]["hits"]["10-20"]
    assert hit == {"start": 10, "end": 20, "closest_identity": None, "ranges": {"BINDING": 1},
                   "conserved": {"positions": 1, "matched": 1}}
    # one range entry, 12-13: 12 matches, 13 does not, so two marks of one entry each
    assert summary["types"] == {"BINDING": {"ranges": 1, "positions": {"all": 1, "some": 0, "none": 1}}}


def test_main_writes_an_empty_summary_without_domains(tmp_path):
    folder = "sp-P00002-NOHIT_HUMAN"
    sequence_dir = tmp_path / folder
    assert run_main(sequence_dir, folder, {}) == 0
    assert not list(sequence_dir.glob("*_ranges.json"))
    assert read_json(sequence_dir / "view_summary.json") == {
        "summary_version": 1, "sequence_id": None, "view_bytes": 0, "types": {}, "families": {}}


def test_main_writes_no_summary_when_it_fails(tmp_path):
    folder = "sp-P00003-OTHER_HUMAN"
    sequence_dir = tmp_path / folder
    assert run_main(sequence_dir, folder, AGGREGATED) == 1  # its sequence is not in the report
    assert not (sequence_dir / "view_summary.json").exists()
