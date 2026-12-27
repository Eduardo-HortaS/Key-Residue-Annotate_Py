"""
find_and_map_annots reads each annotated donor's alignment lines from a list built in one pass over the alignment,
instead of scanning every alignment line once per annotated donor (each target group repeated that scan).

The results must not change at all: every case below is compared, as JSON text (so key order counts too), with a
copy of the loop as it was before (KRA main 17b70a4), kept here as the reference.
"""

import copy
import json
import logging

import pytest

import transfer_annotations as ta
from utils import validate_min_donor_identity


def reference_find_and_map_annots(logger, multi_logger, hmmalign_lines, annotations, good_eco_codes,
                                  identity_detail="off", min_donor_identity=0.0):
    """find_and_map_annots of KRA main 17b70a4, unchanged apart from calling the module's helpers through ta."""
    min_donor_identity = validate_min_donor_identity(min_donor_identity)
    transfer_dict = {}
    processed_annotations = set()
    target_info = ta.extract_target_info_from_hmmalign(logger, multi_logger, hmmalign_lines)
    if not target_info:
        return transfer_dict
    for entry_mnemo_name, entry_annotations in annotations.items():
        for line in hmmalign_lines:
            if line.startswith("#") or 'target/' in line:
                continue
            splitted = line.split('/')
            entry_mnemo_name_in_line = splitted[0]
            if entry_mnemo_name == entry_mnemo_name_in_line:
                entry_accession = next((annotation.get("entry") for position, position_annotations in entry_annotations.items()
                                        if position != "0" and isinstance(position_annotations, list)
                                        for annotation in position_annotations
                                        if isinstance(annotation, dict) and annotation.get("entry")), None)
                offset_start = int(splitted[1].split('-')[0])
                offset_end = int(splitted[1].split('-')[1].split()[0])
                annot_sequence = splitted[1].split()[1]
                for target_name, target_per_interval in target_info.items():
                    if ta.same_protein(target_name, entry_mnemo_name, entry_accession):
                        continue
                    for target_hit_interval, target_info_list in target_per_interval.items():
                        for target_hit_start, target_hit_end, target_hit_sequence in target_info_list:
                            computed_identity = (ta.alignment_identity(target_hit_sequence, annot_sequence)
                                                 if (identity_detail != "off" or min_donor_identity > 0.0) else None)
                            if min_donor_identity > 0.0 and (
                                    computed_identity is None or computed_identity < min_donor_identity):
                                continue
                            donor_identity = computed_identity if identity_detail != "off" else None
                            ta.map_and_filter_annot_pos(
                                logger=logger, multi_logger=multi_logger, good_eco_codes=good_eco_codes,
                                target_sequence=target_hit_sequence, target_name=target_name,
                                target_hit_start=target_hit_start, target_hit_end=target_hit_end,
                                offset_start=offset_start, offset_end=offset_end, annot_sequence=annot_sequence,
                                entry_mnemo_name=entry_mnemo_name, entry_annotations=copy.deepcopy(entry_annotations),
                                transfer_dict=transfer_dict, processed_annotations=processed_annotations,
                                donor_identity=donor_identity)
    return transfer_dict


@pytest.fixture
def seed_members(monkeypatch):
    """SEED1_X and REP_X are seed donors; any other donor is non_seed"""
    monkeypatch.setattr(ta, "_SEED_MEMBERS", {"SEED1_X", "REP_X"})


def annot(entry, residue, evidence="ECO:0000269|PubMed:1", anno_type="BINDING", description="Site", **extra):
    d = {"type": anno_type, "description": description, "evidence": evidence, "entry": entry, "aminoacid": residue}
    d.update(extra)
    return d


# Donors with one line, a donor with two regions (REP_X), names that are prefixes of each other (D1_X, D1_XY),
# two targets, one with two hits, and lines the loop must skip ('#' lines, target lines, the end line).
ALIGNMENT = [
    "# STOCKHOLM 1.0",
    "#=GF ID DOMAIN",
    "D1_X/1-10                         ACDEFGHIKL",
    "D1_XY/1-10                        ACDEFGHIQQ",
    "SEED1_X/1-10                      ACDEFGQQQQ",
    "REP_X/1-10                        ACDEFGHIQQ",
    "D5_X/3-12                         ACDEQQQQQQ",
    "REP_X/30-39                       ACWWWWWWWW",
    "sp|Q00001|TGT_HUMANtarget//10-19  ACDEFGHIKL",
    "tr|Q00002|TGT2_HUMANtarget//1-10  ACDEFGHIKQ",
    "tr|Q00002|TGT2_HUMANtarget//40-49 ACQEFGHIKL",
    "#=GC RF                           xxxxxxxxxx",
    "//",
]

ANNOTATIONS = {
    "REP_X": {"2": [annot("P30000", "C", evidence="ECO:A")], "6": [annot("P30000", "G", anno_type="ACT_SITE")],
              "31": [annot("P30000", "C", description="Second region")]},
    "D1_X": {"2": [annot("P10000", "C", evidence="ECO:B")], "4": [annot("P10000", "E")]},
    "D1_XY": {"3": [annot("P11000", "D")]},
    "NOLINE_X": {"2": [annot("P99999", "C")]},  # annotated, but not in the alignment
    "SEED1_X": {"5": [annot("P20000", "F", evidence="ECO:A")], "0": {"some": "metadata"}},
    "D5_X": {"4": [annot("P50000", "C")]},
}


def both(lines, annotations, **kwargs):
    logger = logging.getLogger("test_donor_line_index")
    new = ta.find_and_map_annots(logger, lambda *a, **k: None, lines, copy.deepcopy(annotations), [], **kwargs)
    old = reference_find_and_map_annots(logger, lambda *a, **k: None, lines, copy.deepcopy(annotations), [], **kwargs)
    return new, old


def as_text(transfer_dict):
    return json.dumps(ta.convert_sets_and_tuples_to_lists(transfer_dict))


@pytest.mark.parametrize("identity_detail", ["off", "summary", "full"])
@pytest.mark.parametrize("min_donor_identity", [0, 50])
def test_same_results_as_the_scan_per_donor(seed_members, identity_detail, min_donor_identity):
    new, old = both(ALIGNMENT, ANNOTATIONS, identity_detail=identity_detail, min_donor_identity=min_donor_identity)
    assert new, "the case must transfer something"
    assert as_text(new) == as_text(old)


def test_same_results_with_annotations_in_another_order(seed_members):
    reordered = dict(reversed(list(ANNOTATIONS.items())))
    new, old = both(ALIGNMENT, reordered, identity_detail="full")
    assert as_text(new) == as_text(old)
    assert as_text(new) != as_text(both(ALIGNMENT, ANNOTATIONS, identity_detail="full")[0]), \
        "the order of the donors must show in the result, or this case would not test it"


def test_a_donor_in_two_regions_and_a_prefix_name(seed_members):
    """REP_X has two lines (both used, in alignment order); D1_X's lines are not D1_XY's"""
    only = {k: ANNOTATIONS[k] for k in ("REP_X", "D1_X")}
    new, old = both(ALIGNMENT, only, identity_detail="full")
    assert as_text(new) == as_text(old)
    text = as_text(new)
    assert "Second region" in text  # REP_X's second line was used
    assert "P11000" not in text  # D1_XY was not asked for


def test_no_annotated_donor_in_the_alignment(seed_members):
    new, old = both(ALIGNMENT, {"NOLINE_X": ANNOTATIONS["NOLINE_X"]})
    assert new == old == {}


def test_no_target_lines(seed_members):
    lines = [line for line in ALIGNMENT if "target/" not in line]
    new, old = both(lines, ANNOTATIONS)
    assert new == old == {}


def test_a_malformed_donor_line_fails_the_same_way(seed_members):
    lines = [line.replace("D5_X/3-12", "D5_X/3-1x") for line in ALIGNMENT]
    with pytest.raises(ValueError):
        both(lines, {"D5_X": ANNOTATIONS["D5_X"]})
    with pytest.raises(ValueError):
        reference_find_and_map_annots(logging.getLogger("t"), lambda *a, **k: None, lines,
                                      {"D5_X": ANNOTATIONS["D5_X"]}, [])
    # a malformed line of a donor that is not annotated is never read, as before
    new, old = both(lines, {"D1_X": ANNOTATIONS["D1_X"]})
    assert as_text(new) == as_text(old) and new


class CountingLines(list):
    """A list of alignment lines that counts how many times it is iterated"""
    def __init__(self, lines):
        super().__init__(lines)
        self.passes = 0

    def __iter__(self):
        self.passes += 1
        return super().__iter__()


def test_the_alignment_is_read_a_fixed_number_of_times(seed_members):
    """Two passes (target lines, then donor lines), however many donors are annotated: the per-donor scan made one
    pass per annotated donor"""
    many = dict(ANNOTATIONS)
    for i in range(40):
        many[f"EXTRA{i}_X"] = {"2": [annot(f"P{i:05d}", "C")]}
    lines = CountingLines(ALIGNMENT)
    ta.find_and_map_annots(logging.getLogger("t"), lambda *a, **k: None, lines, many, [])
    assert lines.passes == 2
