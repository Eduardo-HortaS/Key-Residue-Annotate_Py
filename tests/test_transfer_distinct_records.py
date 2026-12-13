"""
Tests for transferring every distinct record at a donor position.

processed_annotations keys name a record by its anno_id (type, plus description when it has one), so distinct
records of one type at a donor position (other ligands, other mutations) are each transferred, while an identical
repeat is not counted twice. A pair's partner is the record at the partner position that points back with the
caller's anno_id. A record whose evidence fails good_eco_codes adds nothing and blocks nothing, and a pair whose
partner fails it keeps the caller alone. The evidence of identical repeats (same position, anno_id and partner) is
joined into one evidence string, the donor still counted once.

Donor and target sequences are identical in every case, so every column is a match column: donor positions
10..29 map to target positions 100..119.
"""

import logging
import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from transfer_annotations import (
    annotation_identity,
    record_evidence,
    select_paired_record,
    validate_annotations,
)

SEQUENCE = "ACDEFGHIKLMNPQRSTVWY"
TARGET = "sp|Q00001|TARG_HUMAN"
EXPERIMENTAL = "ECO:0000269|PubMed:1"
SEQUENCE_MODEL = "ECO:0000255|PROSITE-ProRule:PRU00001"


def record(anno_type, description=None, evidence=EXPERIMENTAL, paired_position=None):
    annotation = {"type": anno_type, "evidence": evidence, "entry": "P00001", "aminoacid": "X"}
    if description is not None:
        annotation["description"] = description
    if paired_position is not None:
        annotation["paired_position"] = str(paired_position)
    return annotation


def transfer(positions, good_eco_codes=()):
    """Run validate_annotations for one donor against the target; return
    {target_position: {anno_id: (count, hit, paired target positions, evidence strings)}}."""
    logger = logging.getLogger("test_transfer_distinct_records")
    transfer_dict = {}
    validate_annotations(
        logger=logger,
        multi_logger=lambda *args, **kwargs: None,
        good_eco_codes=list(good_eco_codes),
        target_sequence=SEQUENCE,
        target_name=TARGET,
        target_hit_start=100,
        target_hit_end=119,
        offset_start=10,
        offset_end=29,
        annot_sequence=SEQUENCE,
        entry_mnemo_name="DONOR_HUMAN",
        entry_annotations={**{str(pos): records for pos, records in positions.items()}, "0": {}},
        transfer_dict=transfer_dict,
        processed_annotations=set(),
        counter_target_pos=None,
        counter_annot_pos=None,
    )
    result = {}
    intervals = transfer_dict.get("DOMAIN", {}).get("sequence_id", {}).get(TARGET, {}).get("hit_intervals", {})
    for interval in intervals.values():
        for target_position, annotations in interval["annotations"]["positions"].items():
            result[target_position] = {
                anno_id: (
                    entry["essentials"]["count"],
                    entry["hit"],
                    sorted(entry.get("paired_position", {})),
                    sorted(entry.get("evidence", {})),
                )
                for anno_id, entry in annotations.items()
            }
    return result


def test_annotation_identity():
    assert annotation_identity({"type": "DISULFID"}) == "DISULFID"
    assert annotation_identity({"type": "BINDING", "description": "Interacts with ATP"}) == "BINDING | Interacts with ATP"


def test_select_paired_record_prefers_the_record_pointing_back_with_the_same_anno_id():
    other_ligand = record("BINDING", "Interacts with B", paired_position=20)
    same_ligand = record("BINDING", "Interacts with A", paired_position=12)
    chosen = select_paired_record([other_ligand, same_ligand], "BINDING", "BINDING | Interacts with A", "12")
    assert chosen is same_ligand


def test_select_paired_record_falls_back_to_pointing_back_then_first_of_type():
    pointing_back = record("SITE", "Cleavage; by Y", paired_position=12)
    elsewhere = record("SITE", "Cleavage; by Z", paired_position=30)
    assert select_paired_record([elsewhere, pointing_back], "SITE", "SITE | Cleavage; by X", "12") is pointing_back
    assert select_paired_record([elsewhere], "SITE", "SITE | Cleavage; by X", "12") is elsewhere
    assert select_paired_record([record("MUTAGEN", "D->A")], "SITE", "SITE | Cleavage; by X", "12") is None


def test_distinct_records_of_one_type_are_all_transferred():
    result = transfer({12: [record("BINDING", "Interacts with X"), record("BINDING", "Interacts with Y"),
                            record("MUTAGEN", "D->A: Loss."), record("MUTAGEN", "D->N: No effect.")]})
    assert sorted(result["102"]) == ["BINDING | Interacts with X", "BINDING | Interacts with Y",
                                     "MUTAGEN | D->A: Loss.", "MUTAGEN | D->N: No effect."]
    assert all(value[0] == 1 for value in result["102"].values())


def test_an_identical_repeat_is_counted_once_with_its_evidence_joined():
    result = transfer({12: [record("BINDING", "Interacts with X"),
                            record("BINDING", "Interacts with X", evidence="ECO:0000269|PubMed:2")]})
    assert result == {"102": {"BINDING | Interacts with X": (
        1, True, [], ["ECO:0000269|PubMed:1, ECO:0000269|PubMed:2"])}}


def test_repeats_join_evidence_in_record_order_without_repeated_items():
    result = transfer({12: [record("BINDING", "Interacts with X", evidence="ECO:0000250|UniProtKB:P1"),
                            record("BINDING", "Interacts with X", evidence="ECO:0000269|PubMed:2, ECO:0007744|PDB:1ABC"),
                            record("BINDING", "Interacts with X", evidence="ECO:0000269|PubMed:2")]})
    assert result == {"102": {"BINDING | Interacts with X": (
        1, True, [], ["ECO:0000250|UniProtKB:P1, ECO:0000269|PubMed:2, ECO:0007744|PDB:1ABC"])}}


def test_joined_evidence_is_filtered_item_by_item():
    result = transfer({12: [record("BINDING", "Interacts with X", evidence=SEQUENCE_MODEL),
                            record("BINDING", "Interacts with X", evidence="ECO:0000269|PubMed:2"),
                            record("BINDING", "Interacts with X")]}, good_eco_codes=["ECO:0000269"])
    assert result == {"102": {"BINDING | Interacts with X": (
        1, True, [], ["ECO:0000269|PubMed:2, ECO:0000269|PubMed:1"])}}


def test_a_record_without_repeats_keeps_its_evidence_as_given():
    as_given = "ECO:0000269|PubMed:1, ECO:0000269|PubMed:1"
    result = transfer({12: [record("BINDING", "Interacts with X", evidence=as_given),
                            record("BINDING", "Interacts with Y", evidence="ECO:0000269|PubMed:2")]})
    assert result["102"]["BINDING | Interacts with X"][3] == [as_given]
    assert result["102"]["BINDING | Interacts with Y"][3] == ["ECO:0000269|PubMed:2"]


def test_a_partner_with_repeats_joins_their_evidence():
    result = transfer({12: [record("DISULFID", paired_position=15)],
                       15: [record("DISULFID", paired_position=12),
                            record("DISULFID", evidence="ECO:0007744|PDB:1ABC", paired_position=12)]})
    assert result == {"102": {"DISULFID": (1, True, ["105"], [EXPERIMENTAL])},
                      "105": {"DISULFID": (1, True, ["102"], ["ECO:0000269|PubMed:1, ECO:0007744|PDB:1ABC"])}}


def test_alternative_pairs_are_not_repeats():
    """A cysteine in two disulfides: same anno_id, different partners; their evidence is not joined"""
    cysteine = [record("DISULFID", paired_position=15),
                record("DISULFID", evidence="ECO:0007744|PDB:1ABC", paired_position=18)]
    assert record_evidence(cysteine[0], cysteine) == EXPERIMENTAL
    assert record_evidence(cysteine[1], cysteine) == "ECO:0007744|PDB:1ABC"


def test_record_evidence_reads_listed_evidence_and_ignores_other_records():
    first = record("BINDING", "Interacts with X")
    listed = record("BINDING", "Interacts with X", evidence=["ECO:0000269|PubMed:2"])
    other = record("BINDING", "Interacts with Y", evidence="ECO:0000269|PubMed:3")
    assert record_evidence(first, [first, other, listed]) == "ECO:0000269|PubMed:1, ECO:0000269|PubMed:2"
    assert record_evidence(first, None) == EXPERIMENTAL
    assert record_evidence(first, [record("BINDING", "Interacts with X")]) == EXPERIMENTAL


def test_a_record_failing_the_evidence_filter_does_not_block_later_records():
    identical = transfer({12: [record("BINDING", "Interacts with X", evidence=SEQUENCE_MODEL),
                               record("BINDING", "Interacts with X")]}, good_eco_codes=["ECO:0000269"])
    assert identical == {"102": {"BINDING | Interacts with X": (1, True, [], [EXPERIMENTAL])}}
    distinct = transfer({12: [record("BINDING", "Interacts with X", evidence=SEQUENCE_MODEL),
                              record("BINDING", "Interacts with Y")]}, good_eco_codes=["ECO:0000269"])
    assert distinct == {"102": {"BINDING | Interacts with Y": (1, True, [], [EXPERIMENTAL])}}


def test_a_pair_whose_partner_fails_the_evidence_filter_keeps_the_caller_alone():
    partner_fails = transfer({12: [record("DISULFID", paired_position=15)],
                              15: [record("DISULFID", evidence=SEQUENCE_MODEL, paired_position=12)]},
                             good_eco_codes=["ECO:0000269"])
    assert partner_fails == {"102": {"DISULFID": (1, True, ["0"], [EXPERIMENTAL])}}
    caller_fails = transfer({12: [record("DISULFID", evidence=SEQUENCE_MODEL, paired_position=15)],
                             15: [record("DISULFID", paired_position=12)]},
                            good_eco_codes=["ECO:0000269"])
    assert caller_fails == {"105": {"DISULFID": (1, True, ["0"], [EXPERIMENTAL])}}


def test_a_pair_without_descriptions_is_transferred_as_before():
    result = transfer({12: [record("DISULFID", paired_position=15)], 15: [record("DISULFID", paired_position=12)]})
    assert result == {"102": {"DISULFID": (1, True, ["105"], [EXPERIMENTAL])},
                      "105": {"DISULFID": (1, True, ["102"], [EXPERIMENTAL])}}


def test_the_partner_is_the_record_of_the_same_pair():
    result = transfer({
        12: [record("BINDING", "Interacts with A", paired_position=13)],
        13: [record("BINDING", "Interacts with B", paired_position=20),
             record("BINDING", "Interacts with A", paired_position=12)],
        20: [record("BINDING", "Interacts with B", paired_position=13)],
    })
    assert result == {
        "102": {"BINDING | Interacts with A": (1, True, ["103"], [EXPERIMENTAL])},
        "103": {"BINDING | Interacts with A": (1, True, ["102"], [EXPERIMENTAL]),
                "BINDING | Interacts with B": (1, True, ["110"], [EXPERIMENTAL])},
        "110": {"BINDING | Interacts with B": (1, True, ["103"], [EXPERIMENTAL])},
    }


def test_two_ligands_on_one_two_residue_site_are_both_transferred():
    result = transfer({
        12: [record("BINDING", "Interacts with A", paired_position=13),
             record("BINDING", "Interacts with B", paired_position=13)],
        13: [record("BINDING", "Interacts with A", paired_position=12),
             record("BINDING", "Interacts with B", paired_position=12)],
    })
    for own, partner in (("102", "103"), ("103", "102")):
        assert result[own] == {"BINDING | Interacts with A": (1, True, [partner], [EXPERIMENTAL]),
                               "BINDING | Interacts with B": (1, True, [partner], [EXPERIMENTAL])}
