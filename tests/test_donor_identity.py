"""
Unit tests for donor identity in transfer_annotations.py (--identity-detail off|summary|full) and its range views
in make_view_jsons.py: the identity rule, the per-entry donor bookkeeping, representatives chosen by identity,
the closest donor per domain hit, the summary/full shaping and the per-position views.

Alignments and entries are small and hand-built, so every expected value can be checked by eye. The rule is also
checked against an independent copy of the validation scorer's (Annotation_Utilities_Setup score_set.py).
"""

import copy
import os
import random
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import transfer_annotations as ta
from make_view_jsons import merge_nested_data
from utils import (IDENTITY_LEVELS, IDENTITY_DEFINITION, clean_eco_codes, kra_settings, validate_min_donor_identity,
                   write_kra_settings)


def scorer_identity(target_row: str, donor_row: str):
    """The validation scorer's rule, copied independently (score_set.identity), before rounding."""
    target_residues = same = 0
    for t, d in zip(target_row, donor_row):
        if t == "." or t.islower() or not t.isalpha():
            continue
        target_residues += 1
        same += d.isupper() and t == d
    return 100.0 * same / target_residues if target_residues else None


# ---------------------------------------------------------------- the identity rule

@pytest.mark.parametrize("target, donor, expected", [
    ("ACDEFGHIKL", "ACDEFGHIKL", 100.0),          # identical
    ("ACDEFGHIKL", "ACDEFWWWWW", 50.0),           # half the target's residues
    ("ACDE", "AC--", 50.0),                       # deletions in the donor count as different
    ("ACDE", "ac..", 0.0),                        # lower-case donor letters (insert states) never count
    ("AcDE", "AxDE", 100.0),                      # target insert column (lower case) is not a target residue
    ("A.DE", "AQDE", 100.0),                      # '.' in the target is not a target residue
    ("A-DE", "AQDE", 100.0),                      # nor is a deletion '-' in the target
    ("ACDEFGHIK", "ACDEFGHIQ", 88.89),            # 8/9, rounded to 2 decimals
])
def test_alignment_identity_rule(target, donor, expected):
    assert ta.alignment_identity(target, donor) == expected


def test_alignment_identity_fragment_donor_scores_low():
    """A donor covering only part of the hit is divided by the target's residues, not by the pairs aligned"""
    assert ta.alignment_identity("ACDEFGHIKL", "ACD-------") == 30.0


@pytest.mark.parametrize("target, donor", [("....", "ACDE"), ("----", "ACDE"), ("acde", "ACDE"), ("ACD", "ACDE")])
def test_alignment_identity_none(target, donor):
    """No target residue in a match column, or rows of different length: no identity"""
    assert ta.alignment_identity(target, donor) is None


def test_alignment_identity_equals_scorer_rule_on_random_rows():
    """Same values as the validation scorer's rule (rounded to 2 decimals) on 2,000 random row pairs"""
    rng = random.Random(7)
    alphabet = "ACDEFGHIKLMNPQRSTVWYacdefghiklmnpqrstvwy-."
    for _ in range(2000):
        n = rng.randint(1, 60)
        target = "".join(rng.choice(alphabet) for _ in range(n))
        donor = "".join(rng.choice(alphabet) for _ in range(n))
        expected = scorer_identity(target, donor)
        assert ta.alignment_identity(target, donor) == (None if expected is None else round(expected, 2))


# ---------------------------------------------------------------- per-entry bookkeeping

TARGET = "sp|Q00001|TGT_HUMAN"
INTERVAL = "10-20"


@pytest.fixture
def seed_members(monkeypatch):
    """SEED1_X and SEED2_X are seed donors; any other donor is non_seed"""
    monkeypatch.setattr(ta, "_SEED_MEMBERS", {"SEED1_X", "SEED2_X"})


def empty_transfer_dict():
    return {"DOMAIN": {"sequence_id": {TARGET: {"hit_intervals": {INTERVAL: {
        "sequence": "ACDEFGHIKLM", "length": 11, "hit_start": 10, "hit_end": 20,
        "annotations": {"positions": {}, "indices": {"matches": {}, "misses": {}}},
        "conservations": {"positions": {}, "indices": {"matches": set(), "misses": set()}},
        "position_conversion": {"target_to_aln": {}, "aln_to_target": {}},
        "annotation_ranges": {}, "conservation_ranges": {}}}}}}}


def anno_total(evidence="ECO:0000269|PubMed:1", target_residue="C", annot_residue="C", **extra):
    total = {"type": "BINDING", "description": "Zinc", "count": 1, "evidence": evidence,
             "target_position": "15", "annot_position": "40", "index_position": "7",
             "annot_residue": annot_residue, "target_residue": target_residue}
    total.update(extra)
    return total


def add(td, donor, accession, identity, hit=True, evidence="ECO:0000269|PubMed:1", additional_keys=None, total=None):
    ta._add_single_annotation(
        hit=hit, transfer_dict=td, target_name=TARGET, interval_key=INTERVAL, anno_id="BINDING | Zinc",
        anno_total=total or anno_total(evidence=evidence), entry_mnemo_name=donor, entry_primary_accession=accession,
        additional_keys=additional_keys or {}, donor_identity=identity)


def entry_of(td):
    return td["DOMAIN"]["sequence_id"][TARGET]["hit_intervals"][INTERVAL]["annotations"]["positions"]["15"]["BINDING | Zinc"]


def test_identity_off_adds_nothing_and_keeps_first_rep(seed_members):
    """donor_identity None (identity off): no identity anywhere, representatives are the first donor met (as before)"""
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", None)
    add(td, "OTHER_X", "P00003", None)
    entry = entry_of(td)
    assert "identity" not in entry and "best_identity" not in entry["essentials"]
    assert entry["evidence"]["ECO:0000269|PubMed:1"] == {
        "rep_primary_accession": "P00001", "rep_mnemo_name": "SEED1_X", "count": 2}


def test_best_identity_and_donor_list(seed_members):
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 40.0, evidence="ECO:0000255|PROSITE-ProRule:PRU1")
    add(td, "OTHER_X", "P00003", 90.0, evidence="ECO:0000269|PubMed:1")
    add(td, "SEED2_X", "P00002", 60.0, evidence="ECO:0000250|UniProtKB:P00003")
    entry = entry_of(td)
    assert entry["essentials"] == {"type": "BINDING", "description": "Zinc", "count": 3, "annot_residue": "C",
                                   "target_residue": "C", "best_identity": 90.0}
    assert entry["identity"] == {"SEED1_X": 40.0, "OTHER_X": 90.0, "SEED2_X": 60.0}   # grouped by finalise_identity
    assert entry["evidence"] == {
        "ECO:0000255|PROSITE-ProRule:PRU1": {"rep_primary_accession": "P00001", "rep_mnemo_name": "SEED1_X", "count": 1, "identity": 40.0},
        "ECO:0000269|PubMed:1": {"rep_primary_accession": "P00003", "rep_mnemo_name": "OTHER_X", "count": 1, "identity": 90.0},
        "ECO:0000250|UniProtKB:P00003": {"rep_primary_accession": "P00002", "rep_mnemo_name": "SEED2_X", "count": 1, "identity": 60.0},
    }
    assert entry["essentials"]["best_identity"] == max(rep["identity"] for rep in entry["evidence"].values())


def test_repeat_donor_keeps_highest_and_each_code_its_own_row(seed_members):
    """A donor aligned twice (repeat domains, e.g. JAK kinase JH1 + JH2) is listed once with its highest identity,
    while each code it supplies carries the identity of the row that supplied it"""
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 80.0, evidence="ECO:A")
    add(td, "SEED1_X", "P00001", 30.0, evidence="ECO:B")
    add(td, "SEED2_X", "P00002", 50.0, evidence="ECO:A")
    entry = entry_of(td)
    assert entry["identity"] == {"SEED1_X": 80.0, "SEED2_X": 50.0}
    assert entry["evidence"]["ECO:A"] == {"rep_primary_accession": "P00001", "rep_mnemo_name": "SEED1_X", "count": 2, "identity": 80.0}
    assert entry["evidence"]["ECO:B"] == {"rep_primary_accession": "P00001", "rep_mnemo_name": "SEED1_X", "count": 1, "identity": 30.0}
    assert entry["essentials"]["count"] == 3 and entry["essentials"]["best_identity"] == 80.0


def test_evidence_rep_becomes_most_identical(seed_members):
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 40.0)
    add(td, "SEED2_X", "P00002", 85.0)   # more identical: replaces
    add(td, "OTHER_X", "P00003", 85.0)   # tie: keeps SEED2_X
    add(td, "LOW_X", "P00004", 10.0)     # less identical: keeps SEED2_X
    assert entry_of(td)["evidence"]["ECO:0000269|PubMed:1"] == {
        "rep_primary_accession": "P00002", "rep_mnemo_name": "SEED2_X", "count": 4, "identity": 85.0}


def test_best_identity_tie_and_order(seed_members):
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 70.0)
    add(td, "SEED2_X", "P00002", 70.0)
    entry = entry_of(td)
    assert entry["essentials"]["best_identity"] == 70.0
    assert entry["evidence"]["ECO:0000269|PubMed:1"]["rep_mnemo_name"] == "SEED1_X"
    assert list(entry["essentials"]) == ["type", "description", "count", "annot_residue", "target_residue", "best_identity"]


def test_reps_per_evidence_code_are_independent(seed_members):
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 40.0, evidence="ECO:A")
    add(td, "SEED2_X", "P00002", 90.0, evidence="ECO:B")
    add(td, "OTHER_X", "P00003", 50.0, evidence="ECO:A")
    evidence = entry_of(td)["evidence"]
    assert evidence["ECO:A"] == {"rep_primary_accession": "P00003", "rep_mnemo_name": "OTHER_X", "count": 2, "identity": 50.0}
    assert evidence["ECO:B"] == {"rep_primary_accession": "P00002", "rep_mnemo_name": "SEED2_X", "count": 1, "identity": 90.0}


def test_additional_key_rep_becomes_most_identical(seed_members):
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 40.0, additional_keys={"ligand_id": "ChEBI:CHEBI:29105"})
    add(td, "SEED2_X", "P00002", 95.0, additional_keys={"ligand_id": "ChEBI:CHEBI:29105"})
    add(td, "OTHER_X", "P00003", 20.0, additional_keys={"ligand_id": "ChEBI:CHEBI:29105"})
    rep = entry_of(td)["additional_keys"]["ligand_id"]["ChEBI:CHEBI:29105"]
    assert rep == {"rep_primary_accession": "P00002", "rep_mnemo_name": "SEED2_X", "count": 3, "identity": 95.0}


def test_paired_position_rep_becomes_most_identical(seed_members):
    td = empty_transfer_dict()
    total = lambda: anno_total(paired_target_position="18")
    add(td, "SEED1_X", "P00001", 40.0, total=total())
    add(td, "SEED2_X", "P00002", 95.0, total=total())
    pair = entry_of(td)["paired_position"]["18"]
    assert pair == {"rep_primary_accession": "P00002", "rep_mnemo_name": "SEED2_X", "count": 2, "identity": 95.0}


def test_paired_position_flags_follow_identity(seed_members):
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 40.0, total=anno_total(paired_target_position="18", gapped_paired=True))
    pair = entry_of(td)["paired_position"]["18"]
    assert pair == {"rep_primary_accession": "P00001", "rep_mnemo_name": "SEED1_X", "count": 1, "identity": 40.0,
                    "gapped_target": True}


def test_hit_after_miss_restarts_identity(seed_members):
    """As count and evidence: when a hit replaces earlier misses, best_identity and the donor list restart with it"""
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 95.0, hit=False, total=anno_total(target_residue="S"))
    add(td, "SEED2_X", "P00002", 30.0, hit=True)
    entry = entry_of(td)
    assert entry["hit"] is True
    assert entry["identity"] == {"SEED2_X": 30.0}
    assert entry["essentials"]["best_identity"] == 30.0
    assert entry["evidence"]["ECO:0000269|PubMed:1"]["rep_mnemo_name"] == "SEED2_X"


def test_miss_after_hit_is_not_listed(seed_members):
    """A donor whose residue differs, arriving after a hit, is not counted, so it is not listed either"""
    td = empty_transfer_dict()
    add(td, "SEED1_X", "P00001", 30.0, hit=True)
    add(td, "SEED2_X", "P00002", 99.0, hit=False, total=anno_total(target_residue="S"))
    entry = entry_of(td)
    assert entry["identity"] == {"SEED1_X": 30.0}
    assert entry["essentials"]["count"] == 1 and entry["essentials"]["best_identity"] == 30.0
    assert entry["provenance"]["seed"] == {"hit": True, "miss": True}   # provenance unchanged: it records both


def test_add_to_transfer_dict_passes_identity_to_both_pair_members(seed_members):
    td = empty_transfer_dict()
    main_total = anno_total(paired_target_position="18")
    pair_total = anno_total(target_position="18", annot_position="43", index_position="10", paired_target_position="15")
    ta.add_to_transfer_dict(
        hit=True, multi_logger=lambda *a, **k: None, transfer_dict=td, target_name=TARGET,
        target_sequence_continuous="ACDEFGHIKLM", target_hit_start=10, target_hit_end=20,
        anno_id="BINDING | Zinc", anno_total=main_total, entry_mnemo_name="SEED1_X", entry_primary_accession="P00001",
        paired_position_res_hit=True, paired_anno_id="BINDING | Zinc", paired_anno_total=pair_total,
        donor_identity=64.5)
    positions = td["DOMAIN"]["sequence_id"][TARGET]["hit_intervals"][INTERVAL]["annotations"]["positions"]
    for position in ("15", "18"):
        assert positions[position]["BINDING | Zinc"]["essentials"]["best_identity"] == 64.5
        assert positions[position]["BINDING | Zinc"]["identity"] == {"SEED1_X": 64.5}


# ---------------------------------------------------------------- closest donor per domain hit

ALIGNMENT = [
    "# STOCKHOLM 1.0",
    "SEED1_X/1-10                      ACDEFGHIKL",
    "SEED2_X/5-14                      ACDEFGWWWW",
    "SEED2_X/30-39                     ACDEFGHIKW",       # repeat of SEED2_X: its higher identity counts
    "NOANN_X/1-10                      ACDEFGHIKL",       # in the seed but without annotations: not a donor
    "TGT_HUMAN/1-10                    ACDEFGHIKL",       # the target's own protein as a seed row: excluded
    "sp|Q00001|TGT_HUMANtarget//10-19  ACDEFGHIQQ",
    "sp|Q00009|TWO_HUMANtarget//1-10   ACDEFGHIKW",
    "#=GC RF                           xxxxxxxxxx",
    "//",
]


def annotations_for(*donors):
    """Minimal annotations.json content: one annotated position per donor, with its accession"""
    accessions = {"SEED1_X": "P00001", "SEED2_X": "P00002", "TGT_HUMAN": "Q00001", "OTHER_X": "P00003"}
    return {d: {"5": [{"type": "BINDING", "entry": accessions[d], "evidence": "ECO:0000269"}]} for d in donors}


def test_closest_donors(seed_members):
    logger = ta.logging.getLogger("test")
    closest = ta.closest_donors(logger, lambda *a, **k: None, ALIGNMENT, annotations_for("SEED1_X", "SEED2_X", "TGT_HUMAN"))
    # Q00001: SEED1_X 80.0 (ACDEFGHI of 10), SEED2_X best row 80.0 too -> first met keeps it; TGT_HUMAN is itself
    assert closest[("sp|Q00001|TGT_HUMAN", "10-19")] == {
        "closest": {"identity": 80.0, "rep_primary_accession": "P00001", "rep_mnemo_name": "SEED1_X", "tier": "seed"},
        "donors_compared": 2}
    # Q00009: SEED2_X second row is identical (100.0); TGT_HUMAN is another protein here, so it is compared (90.0)
    assert closest[("sp|Q00009|TWO_HUMAN", "1-10")] == {
        "closest": {"identity": 100.0, "rep_primary_accession": "P00002", "rep_mnemo_name": "SEED2_X", "tier": "seed"},
        "donors_compared": 3}


def test_closest_donors_without_annotations():
    logger = ta.logging.getLogger("test")
    closest = ta.closest_donors(logger, lambda *a, **k: None, ALIGNMENT, {"sequence_id": {}})
    assert closest[("sp|Q00001|TGT_HUMAN", "10-19")] == {"closest": None, "donors_compared": 0}


def test_attach_closest_donors_covers_every_hit():
    td = {"PF00001": {"sequence_id": {
        "sp|Q00001|TGT_HUMAN": {"hit_intervals": {"10-19": {"sequence": "A"}}},
        "sp|Q00009|TWO_HUMAN": {"hit_intervals": {"1-10": {"sequence": "A"}, "50-60": {"sequence": "A"}}}}}}
    closest = {("sp|Q00001|TGT_HUMAN", "10-19"): {"closest": {"identity": 1.0}, "donors_compared": 1},
               ("sp|Q00009|TWO_HUMAN", "1-10"): {"closest": None, "donors_compared": 0}}
    ta.attach_closest_donors(td, "PF00001", closest)
    hits = td["PF00001"]["sequence_id"]
    assert hits["sp|Q00001|TGT_HUMAN"]["hit_intervals"]["10-19"]["donor_identity"]["donors_compared"] == 1
    assert hits["sp|Q00009|TWO_HUMAN"]["hit_intervals"]["50-60"]["donor_identity"] == {"closest": None, "donors_compared": 0}


# ---------------------------------------------------------------- summary / full shaping

def shaped(level, monkeypatch):
    monkeypatch.setattr(ta, "_SEED_MEMBERS", {"A_X", "B_X", "D_X"})
    entry = {"essentials": {"count": 5, "best_identity": 90.0},
             "identity": {"D_X": 50.0, "A_X": 10.0, "C_X": 20.0, "B_X": 50.0, "E_X": 90.0}}
    td = {"domain": {"PF00001": {"sequence_id": {TARGET: {"hit_intervals": {INTERVAL: {
        "annotations": {"positions": {"15": {"BINDING | Zinc": entry}}}}}}}}}}
    ta.finalise_identity(td, level)
    return entry


def test_finalise_summary_drops_donor_list(monkeypatch):
    assert shaped("summary", monkeypatch) == {"essentials": {"count": 5, "best_identity": 90.0}}


def test_finalise_full_groups_by_tier_ordered(monkeypatch):
    identity = shaped("full", monkeypatch)["identity"]
    assert identity == {"seed": {"B_X": 50.0, "D_X": 50.0, "A_X": 10.0}, "non_seed": {"E_X": 90.0, "C_X": 20.0}}
    assert list(identity) == ["seed", "non_seed"]
    # by identity, then name: neither name order nor insertion order gives this
    assert list(identity["seed"]) == ["B_X", "D_X", "A_X"] and list(identity["non_seed"]) == ["E_X", "C_X"]


def test_finalise_full_unknown_tier(monkeypatch):
    monkeypatch.setattr(ta, "_SEED_MEMBERS", None)   # seed alignment unreadable
    entry = {"essentials": {}, "identity": {"A_X": 1.0}}
    td = {"domain": {"PF1": {"sequence_id": {TARGET: {"hit_intervals": {INTERVAL: {
        "annotations": {"positions": {"1": {"X": entry}}}}}}}}}}
    ta.finalise_identity(td, "full")
    assert entry["identity"] == {"unknown": {"A_X": 1.0}}


def test_finalise_off_changes_nothing(monkeypatch):
    assert list(shaped("off", monkeypatch)["identity"]) == ["D_X", "A_X", "C_X", "B_X", "E_X"]


# ---------------------------------------------------------------- range views

def test_view_keeps_best_identity_per_position():
    target = {}
    for position, identity, donor in (("15", 90.0, "A_X"), ("16", 40.0, "B_X")):
        source = {"essentials": {"count": 1, "type": "BINDING", "best_identity": identity}, "hit": True,
                  "evidence": {"ECO:1": {"rep_primary_accession": "P" + donor, "rep_mnemo_name": donor,
                                         "count": 1, "identity": identity}},
                  "identity": {"seed": {donor: identity}}}
        merge_nested_data(source, target, position)
    assert target["essentials"]["best_identity"] == {"15": 90.0, "16": 40.0}
    assert target["essentials"]["count"] == {"15": 1, "16": 1}
    assert "identity" not in target                       # the donor list stays in the reports
    # representatives per position, with their identities (view format 2; before it, the last position's only)
    assert target["evidence"]["ECO:1"]["identity"] == {"15": 90.0, "16": 40.0}
    assert target["evidence"]["ECO:1"]["rep_mnemo_name"] == {"15": "A_X", "16": "B_X"}


def test_view_without_identity_unchanged():
    source = {"essentials": {"count": 2, "type": "BINDING"}, "hit": True,
              "evidence": {"ECO:1": {"rep_primary_accession": "P1", "rep_mnemo_name": "A_X", "count": 2}}}
    target = {}
    merge_nested_data(copy.deepcopy(source), target, "15")
    assert target["essentials"] == {"count": {"15": 2}, "type": "BINDING"}
    assert "identity" not in target and "best_identity" not in target["essentials"]


# ---------------------------------------------------------------- settings

def test_settings_levels_and_file(tmp_path):
    assert IDENTITY_LEVELS == ("off", "summary", "full")
    assert write_kra_settings(str(tmp_path), "off", 0) is None
    assert not (tmp_path / "pipeline_info").exists()
    import json
    off_filtered = write_kra_settings(str(tmp_path / "off_filtered"), "off", 30)
    assert json.load(open(off_filtered)) == {
        "identity_detail": "off", "min_donor_identity": 30.0, "identity_definition": IDENTITY_DEFINITION}
    path = write_kra_settings(str(tmp_path), "full")
    assert json.load(open(path)) == {
        "identity_detail": "full", "min_donor_identity": 0.0, "identity_definition": IDENTITY_DEFINITION}
    assert kra_settings("summary", 40) == {
        "identity_detail": "summary", "min_donor_identity": 40.0, "identity_definition": IDENTITY_DEFINITION}


def test_settings_eco_codes(tmp_path):
    """The ECO codes donors were filtered by are recorded only when given, and alone are enough to write the file"""
    import json
    codes = ["ECO:0000269", "ECO:0007744", "ECO:0000314"]
    for empty in (None, [], ""):
        assert "eco_codes" not in kra_settings("summary", 0, empty)
        assert write_kra_settings(str(tmp_path / "none"), "off", 0, empty) is None
    assert not (tmp_path / "none").exists()
    assert kra_settings("summary", 0, codes) == {
        "identity_detail": "summary", "min_donor_identity": 0.0, "identity_definition": IDENTITY_DEFINITION,
        "eco_codes": codes}
    assert list(kra_settings("summary", 0, codes))[-1] == "eco_codes"
    path = write_kra_settings(str(tmp_path / "codes_only"), "off", 0, codes)
    assert json.load(open(path)) == {
        "identity_detail": "off", "min_donor_identity": 0.0, "identity_definition": IDENTITY_DEFINITION,
        "eco_codes": codes}


@pytest.mark.parametrize("raw, expected", [
    (["ECO:0000269", "ECO:0000314"], ["ECO:0000269", "ECO:0000314"]),
    (['"ECO:0000269",', "[ECO:0000314]"], ["ECO:0000269", "ECO:0000314"]),
    (None, []), ([], []), ("", []),
])
def test_clean_eco_codes(raw, expected):
    assert clean_eco_codes(raw) == expected


def test_transfer_annotations_records_the_codes_it_filters_by(monkeypatch):
    """transfer_annotations.py cleans its --eco-codes with the same function the settings record uses"""
    raw = ['"ECO:0000269",', "[ECO:0000314]"]
    monkeypatch.setattr(sys, "argv", ["transfer_annotations.py", "-iA", "x.sth", "-r", "r", "-d", "PF00001",
                                      "-o", "o", "--eco-codes", *raw])
    assert ta.parse_arguments().eco_codes == clean_eco_codes(raw) == kra_settings(
        "summary", 0, raw)["eco_codes"]


@pytest.mark.parametrize("raw, expected", [
    (0, 0.0), (0.0, 0.0), (-0.0, 0.0), (30, 30.0), (35.5, 35.5), (100, 100.0), ("40", 40.0), ("35.5", 35.5),
])
def test_validate_min_donor_identity_valid(raw, expected):
    val = validate_min_donor_identity(raw)
    assert val == expected and isinstance(val, float)
    if expected == 0.0:
        assert not str(val).startswith("-")


@pytest.mark.parametrize("raw", [
    -0.01, -1, 100.01, 101, "abc", "", True, False, None, float("nan"), float("inf"), float("-inf"),
])
def test_validate_min_donor_identity_invalid(raw):
    with pytest.raises(ValueError):
        validate_min_donor_identity(raw)


# ---------------------------------------------------------------- minimum donor identity filter

FILTER_ALIGNMENT = [
    "# STOCKHOLM 1.0",
    "D100_X/1-10                       ACDEFGHIKL",
    "D80_X/1-10                        ACDEFGHIQQ",
    "D60_X/1-10                        ACDEFGQQQQ",
    "D50_X/1-10                        ACDEFQQQQQ",
    "D40_X/1-10                        ACDEQQQQQQ",
    "D30_X/1-10                        ACQQQQHQQQ",
    "REP_X/1-10                        ACDEFGHIQQ",
    "REP_X/30-39                       ACWWWWWWWW",
    "sp|Q00001|TGT_HUMANtarget//10-19  ACDEFGHIKL",
    "//",
]


def _annot(entry, residue, evidence="ECO:0000269|PubMed:1", anno_type="BINDING", description="Site", **extra):
    d = {"type": anno_type, "description": description, "evidence": evidence, "entry": entry, "aminoacid": residue}
    d.update(extra)
    return d


def _positions_of(transfer_dict):
    return transfer_dict["DOMAIN"]["sequence_id"]["sp|Q00001|TGT_HUMAN"]["hit_intervals"]["10-19"]["annotations"]["positions"]


def test_min_donor_identity_zero_equals_no_option(seed_members):
    logger = ta.logging.getLogger("test")
    annotations = {
        "D100_X": {"2": [_annot("P10000", "C", evidence="ECO:A")]},
        "D40_X": {"2": [_annot("P40000", "C", evidence="ECO:B")]},
    }
    baseline = ta.find_and_map_annots(logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full")
    with_zero = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=0)
    assert with_zero == baseline


def test_min_donor_identity_boundary_and_strict_threshold(seed_members):
    logger = ta.logging.getLogger("test")
    annotations = {
        "D100_X": {"2": [_annot("P10000", "C", evidence="ECO:100", ligand_id="L100")]},
        "D80_X": {"2": [_annot("P80000", "C", evidence="ECO:80", ligand_id="L80")]},
        "D50_X": {"2": [_annot("P50000", "C", evidence="ECO:50", ligand_id="L50")]},
        "D40_X": {"2": [_annot("P40000", "C", evidence="ECO:40", ligand_id="L40")]},
    }
    td_50 = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=50)
    entry_50 = _positions_of(td_50)["11"]["BINDING | Site"]
    assert entry_50["essentials"]["count"] == 3
    assert entry_50["essentials"]["best_identity"] == 100.0
    assert entry_50["identity"] == {"D100_X": 100.0, "D80_X": 80.0, "D50_X": 50.0}
    assert set(entry_50["evidence"]) == {"ECO:100", "ECO:80", "ECO:50"}
    assert set(entry_50["additional_keys"]["ligand_id"]) == {"L100", "L80", "L50"}

    td_above = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=50.01)
    entry_above = _positions_of(td_above)["11"]["BINDING | Site"]
    assert entry_above["identity"] == {"D100_X": 100.0, "D80_X": 80.0}
    assert set(entry_above["evidence"]) == {"ECO:100", "ECO:80"}

    td_100 = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=100)
    entry_100 = _positions_of(td_100)["11"]["BINDING | Site"]
    assert entry_100["identity"] == {"D100_X": 100.0}
    assert set(entry_100["evidence"]) == {"ECO:100"}


def test_min_donor_identity_all_below_disappears_and_miss_fallback(seed_members):
    """Q2=A: position supported only by <X donors disappears; position with <X hit + >=X miss becomes a miss"""
    logger = ta.logging.getLogger("test")
    annotations = {
        "D30_X": {
            "2": [_annot("P30000", "C", evidence="ECO:HIT30", description="OnlyLow")],
            "7": [_annot("P30000", "H", evidence="ECO:HIT30", description="HitThenMiss")],
        },
        "D60_X": {
            "7": [_annot("P60000", "Q", evidence="ECO:MISS60", description="HitThenMiss")],
        },
    }
    td_0 = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=0)
    pos_0 = _positions_of(td_0)
    assert "11" in pos_0
    assert pos_0["16"]["BINDING | HitThenMiss"]["hit"] is True

    td_40 = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=40)
    pos_40 = _positions_of(td_40)
    assert "11" not in pos_40
    miss_entry = pos_40["16"]["BINDING | HitThenMiss"]
    assert miss_entry["hit"] is False
    assert miss_entry["essentials"]["count"] == 1
    assert miss_entry["essentials"]["best_identity"] == 60.0
    assert miss_entry["identity"] == {"D60_X": 60.0}
    assert set(miss_entry["evidence"]) == {"ECO:MISS60"}
    assert miss_entry["provenance"]["non_seed"] == {"hit": False, "miss": True}


def test_min_donor_identity_repeat_donor_filtered_per_row(seed_members):
    """Q3=A: a repeat donor's 80% row transfers while its 20% row is skipped under X=40"""
    logger = ta.logging.getLogger("test")
    annotations = {
        "REP_X": {
            "2": [_annot("P90000", "C", evidence="ECO:ROW1", description="HighRow")],
            "32": [_annot("P90000", "W", evidence="ECO:ROW2", description="LowRow")],
        },
    }
    td_40 = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=40)
    pos_40 = _positions_of(td_40)
    assert "11" in pos_40 and "BINDING | HighRow" in pos_40["11"]
    assert "12" not in pos_40


def test_min_donor_identity_with_identity_detail_off(seed_members):
    """Q1=A: with identity_detail='off' and X>0, below-X donors are skipped without adding identity fields"""
    logger = ta.logging.getLogger("test")
    annotations = {
        "D40_X": {"2": [_annot("P40000", "C", evidence="ECO:LOW")]},
        "D50_X": {"2": [_annot("P50000", "C", evidence="ECO:SHARED")]},
        "D100_X": {"2": [_annot("P10000", "C", evidence="ECO:SHARED")]},
    }
    td = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="off", min_donor_identity=50)
    entry = _positions_of(td)["11"]["BINDING | Site"]
    assert "identity" not in entry
    assert "best_identity" not in entry["essentials"]
    assert entry["essentials"]["count"] == 2
    assert set(entry["evidence"]) == {"ECO:SHARED"}
    # identity_detail='off' preserves first-met representative order (D50_X before D100_X)
    assert entry["evidence"]["ECO:SHARED"] == {
        "rep_primary_accession": "P50000", "rep_mnemo_name": "D50_X", "count": 2}


def test_min_donor_identity_skips_paired_and_none_identity(seed_members):
    logger = ta.logging.getLogger("test")
    annotations = {
        "D30_X": {
            "2": [_annot("P30000", "C", anno_type="DISULFID", description=None, paired_position="5")],
            "5": [_annot("P30000", "Q", anno_type="DISULFID", description=None, paired_position="2")],
        },
        "D100_X": {"1": [_annot("P10000", "A", evidence="ECO:100")]},
    }
    td = ta.find_and_map_annots(
        logger, lambda *a, **k: None, FILTER_ALIGNMENT, annotations, [], identity_detail="full", min_donor_identity=50)
    pos = _positions_of(td)
    assert set(pos) == {"10"}

    lowercase_target_aln = [
        "# STOCKHOLM 1.0",
        "D100_X/1-4                        ACDE",
        "sp|Q00001|TGT_HUMANtarget//10-13  acde",
        "//",
    ]
    td_none = ta.find_and_map_annots(
        logger, lambda *a, **k: None, lowercase_target_aln,
        {"D100_X": {"1": [_annot("P10000", "A")]}}, [], identity_detail="full", min_donor_identity=10)
    assert td_none == {}


def test_caches_are_where_they_belong():
    """Row codes keep a bounded cache; continuous_sequence keeps its own (unbounded, as before)"""
    assert ta._aligned_row_codes.cache_info().maxsize == 4096
    assert not hasattr(ta._aligned_row_codes.__wrapped__, "cache_info")
    assert ta.continuous_sequence.cache_info().maxsize is None
