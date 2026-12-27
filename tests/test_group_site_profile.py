"""Tests for group_site_profile.py on a small synthetic KRA output (one family, five members, two groups), in both
output layouts: executor.py's (<out>/<sequence>/) and the Nextflow pipeline's (<out>/sequences/<sequence>/). The output
holds only per-target reports, no whole-family report."""
import csv
import json
import os
import sys

import pytest

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
import group_site_profile as gsp  # noqa: E402

# Alignment: 6 columns; RF marks column 3 (0-based) as an insert column.
# Annotated column 1 (0-based), donor residue D. Column 4, donor residue K, seed-supported only for s1.
STO_ROWS = {
    "sp|SEED1|SEED_A/1-5": "MDAgKE",       # a seed row: never a member
    "db|S1|S1target//1-5": "MDA.KE",       # match at 1, match at 4
    "db|S2|S2target//1-5": "MNA.RE",       # miss at 1, miss at 4
    "db|S3|S3target//3-7": "-DAvKE",       # match at 1; column 4 present but no entry -> not_transferred
    "db|S4|S4target//1-4": "M-A.KE",       # gap at 1, match at 4
}
RF = "xxx.xx"  # column 3 (0-based) is an insert column


def entry(hit, target, annot, seed_hit=None, seed_miss=None):
    return {"essentials": {"type": "ACT_SITE", "description": "", "annot_residue": annot, "target_residue": target},
            "hit": hit,
            "provenance": {"seed": {"hit": bool(seed_hit), "miss": bool(seed_miss)},
                           "non_seed": {"hit": False, "miss": False}}}


def interval(positions, t2a):
    return {"annotations": {"positions": positions, "indices": {}},
            "position_conversion": {"target_to_aln": t2a, "aln_to_target": {}}}


def write_alignment(path, rows):
    with open(path, "w") as f:
        f.write("# STOCKHOLM 1.0\n\n")
        for name, seq in rows.items():
            f.write(f"{name:40s} {seq}\n")
        f.write(f"{'#=GC RF':40s} {RF}\n//\n")


def sequence_root(kra_out):
    out = kra_out / "out"
    return out / "sequences" if (out / "sequences").is_dir() else out


def target_report(kra_out, sid):
    """Path of one member's per-target report, in whichever layout the fixture made"""
    return sequence_root(kra_out) / sid.replace("|", "-") / "PFTEST_report.json"


def edit_target(kra_out, sid, change):
    """Loads a member's per-target report, applies change(data) to its family data, writes it back"""
    path = target_report(kra_out, sid)
    data = json.load(open(path))
    change(data["domain"]["PFTEST"])
    json.dump(data, open(path, "w"))


@pytest.fixture(params=["executor", "nextflow"])
def kra_out(tmp_path, request):
    fam = tmp_path / "out" / "PFTEST"
    fam.mkdir(parents=True)
    write_alignment(fam / "PFTEST_hmmalign.sth", STO_ROWS)
    report = {"domain_id": "PFTEST", "sequences": {
        "db|S1|S1": {"hit_intervals": {"1-5": interval(
            {"2": {"ACT_SITE": entry(True, "D", "D", seed_hit=True)},
             "4": {"MOD_RES | K": entry(True, "K", "K", seed_hit=True)}}, {"2": "1", "4": "4"})}},
        "db|S2|S2": {"hit_intervals": {"1-5": interval(
            {"2": {"ACT_SITE": entry(False, "N", "D", seed_miss=True)},
             "4": {"MOD_RES | K": entry(False, "R", "K")}}, {"2": "1", "4": "4"})}},
        "db|S3|S3": {"hit_intervals": {"3-7": interval(
            {"4": {"ACT_SITE": entry(True, "D", "D", seed_hit=True)}}, {"4": "1"})}},
        "db|S4|S4": {"hit_intervals": {"1-4": interval(
            {"3": {"MOD_RES | K": entry(True, "K", "K")}}, {"3": "4"})}},
    }}
    root = tmp_path / "out" / "sequences" if request.param == "nextflow" else tmp_path / "out"
    for sid, data in report["sequences"].items():
        folder = root / sid.replace("|", "-")
        folder.mkdir(parents=True)
        with open(folder / "PFTEST_report.json", "w") as f:
            json.dump({"sequence_id": sid, "domain": {"PFTEST": data}}, f, indent=4)
    groups = tmp_path / "groups.tsv"
    groups.write_text("sequence_id\tgroup\ndb|S1|S1\tA\ndb|S2|S2\tA\ndb|S3|S3\tB\ndb|S4|S4\tB\ndb|S5|S5\tB\n")
    return tmp_path


def read(path):
    with open(path) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(kra_out, *extra):
    out = kra_out / "profile"
    gsp.main(["--kra-out", str(kra_out / "out"), "--groups", str(kra_out / "groups.tsv"), "--output-dir", str(out),
              "--min-n", "1", *extra])
    return out


def states(rows, view, column, annotation):
    return {r["sequence_id"]: r["state"] for r in rows
            if r["view"] == view and r["aln_column"] == str(column) and r["annotation"] == annotation}


def test_member_states(kra_out):
    m = read(run(kra_out) / "members.tsv")
    assert states(m, "all", 2, "ACT_SITE") == {"db|S1|S1": "match", "db|S2|S2": "miss", "db|S3|S3": "match",
                                              "db|S4|S4": "gap"}   # no_domain rows are not written
    assert states(m, "all", 5, "MOD_RES | K") == {"db|S1|S1": "match", "db|S2|S2": "miss",
                                                 "db|S3|S3": "not_transferred", "db|S4|S4": "match"}


def test_seed_view_keeps_only_seed_supported_entries(kra_out):
    m = read(run(kra_out) / "members.tsv")
    seed = states(m, "seed", 5, "MOD_RES | K")
    assert seed["db|S1|S1"] == "match"
    assert seed["db|S2|S2"] == "not_transferred"   # entry exists but no seed donor supports it
    assert seed["db|S4|S4"] == "not_transferred"


def test_counts_sum_to_group_size_and_match_state(kra_out):
    u = read(run(kra_out) / "units.tsv")
    for r in u:
        assert sum(int(r[s]) for s in gsp.STATES) == int(r["n"])
    a = [r for r in u if r["view"] == "all" and r["aln_column"] == "2" and r["group"] == "A"][0]
    assert (a["match"], a["miss"], a["n_domain"], a["match_state"]) == ("1", "1", "2", "2")
    k = [r for r in u if r["aln_column"] == "5"][0]
    assert k["match_state"] == "4"   # column 5 (1-based) is the 4th match state: column 4 is an insert


def test_member_link_fields(kra_out):
    m = read(run(kra_out) / "members.tsv")
    s3 = [r for r in m if r["view"] == "all" and r["sequence_id"] == "db|S3|S3" and r["aln_column"] == "2"][0]
    assert (s3["interval"], s3["target_position"], s3["residue"]) == ("3-7", "4", "D")


def test_profile_json(kra_out):
    out = run(kra_out, "--label", "x")
    p = json.load(open(out / "profile.json"))
    assert p["schema_version"] == gsp.SCHEMA_VERSION and p["group_sizes"] == {"A": 2, "B": 3}
    unit = [x for x in p["units"] if x["view"] == "all" and x["aln_column"] == 2][0]
    assert unit["members"]["db|S3|S3"] == ["match", "3-7", 4, "D"] and "db|S5|S5" not in unit["members"]


def test_refuses_existing_output_and_unknown_members(kra_out):
    (kra_out / "profile").mkdir()
    with pytest.raises(SystemExit):
        run(kra_out)
    (kra_out / "groups.tsv").write_text("sequence_id\tgroup\ndb|S1|S1\tA\n")
    with pytest.raises(SystemExit):
        gsp.main(["--kra-out", str(kra_out / "out"), "--groups", str(kra_out / "groups.tsv"),
                  "--output-dir", str(kra_out / "p2")])


def test_report_residue_must_match_alignment(kra_out):
    edit_target(kra_out, "db|S1|S1", lambda d: d["hit_intervals"]["1-5"]["position_conversion"]["target_to_aln"]
                .__setitem__("2", "0"))
    with pytest.raises(SystemExit):
        run(kra_out)


def test_fisher_and_bh():
    assert gsp.fisher_two_sided(3, 1, 1, 3) == pytest.approx(0.4857142857)
    assert gsp.fisher_two_sided(10, 0, 0, 10) == pytest.approx(1.0825088e-05, rel=1e-5)
    assert gsp.bh([0.01, 0.04, 0.03]) == pytest.approx([0.03, 0.04, 0.04])


def test_display_fields(kra_out):
    edit_target(kra_out, "db|S1|S1", lambda d: d["hit_intervals"]["1-5"]["annotations"]["positions"]["2"]["ACT_SITE"]
                .__setitem__("evidence", {"ECO:0000269|PubMed:1": {"rep_primary_accession": "P1", "rep_mnemo_name": "D1_X",
                                                                   "count": 3},
                                          "ECO:0000250": {"rep_primary_accession": "P2", "count": 1}}))
    edit_target(kra_out, "db|S3|S3", lambda d: d["hit_intervals"]["3-7"]["annotations"]["positions"]["4"]["ACT_SITE"]
                .__setitem__("evidence", {"ECO:0000250": {"rep_primary_accession": "P9", "count": 5}}))
    out = run(kra_out)
    p = json.load(open(out / "profile.json"))
    fam = p["families"]["PFTEST"]
    assert fam["model_length"] == 5 and fam["consensus"] == "MDAKE"
    assert fam["group_consensus"] == {"A": "MDAKE", "B": "MDAKE"}       # ties go to the first residue
    assert fam["members_with_domain"] == {"A": 2, "B": 2}
    unit = [x for x in p["units"] if x["view"] == "all" and x["annotation"] == "ACT_SITE"][0]
    assert unit["unit_id"] == "PFTEST_ms2_ACT_SITE"
    assert unit["evidence"] == {"ECO:0000269|PubMed:1": {"count": 3, "donor": "D1_X"},
                                "ECO:0000250": {"count": 5, "donor": "P9"}}   # largest count kept
    k = [x for x in p["units"] if x["annotation"] == "MOD_RES | K"][0]
    assert k["unit_id"] == "PFTEST_ms4_MOD_RES_K"                           # '| ' runs become '_'
    u = read(out / "units.tsv")
    ids = {r["unit_id"] for r in u if r["view"] == "seed"}
    assert ids == {r["unit_id"] for r in u if r["view"] == "all"}            # same ids in both views
    assert [r["evidence"] for r in u if r["annotation"] == "ACT_SITE"][0] == \
        "ECO:0000250 x5 [P9];ECO:0000269|PubMed:1 x3 [D1_X]"


def test_group_consensus_differs(kra_out):
    (kra_out / "groups.tsv").write_text("sequence_id\tgroup\ndb|S1|S1\tA\ndb|S2|S2\tB\ndb|S3|S3\tB\n"
                                        "db|S4|S4\tA\ndb|S5|S5\tA\n")
    p = json.load(open(run(kra_out) / "profile.json"))
    assert p["families"]["PFTEST"]["group_consensus"] == {"A": "MDAKE", "B": "MDAKE"}
    (kra_out / "groups.tsv").write_text("sequence_id\tgroup\ndb|S2|S2\tA\ndb|S1|S1\tB\ndb|S3|S3\tB\n"
                                        "db|S4|S4\tB\ndb|S5|S5\tB\n")
    import shutil; shutil.rmtree(kra_out / "profile")
    p = json.load(open(run(kra_out) / "profile.json"))
    assert p["families"]["PFTEST"]["group_consensus"]["A"] == "MNARE"


def files_of(folder):
    return {name: open(os.path.join(folder, name), "rb").read() for name in sorted(os.listdir(folder))}


def test_whole_family_report_is_not_read(kra_out):
    """A whole-family report, even an unreadable one, changes nothing: only the per-target reports are read"""
    first = files_of(run(kra_out))
    (kra_out / "out" / "PFTEST" / "PFTEST_report.json").write_text("not json")
    gsp.main(["--kra-out", str(kra_out / "out"), "--groups", str(kra_out / "groups.tsv"),
              "--output-dir", str(kra_out / "p2"), "--min-n", "1"])
    assert files_of(kra_out / "p2") == first   # same --kra-out, so profile.json is equal too


def test_empty_target_counts_as_without_entries(kra_out):
    """An empty target's per-target report holds {"annotations": "None"}: its residues count as not_transferred or gap"""
    path = target_report(kra_out, "db|S4|S4")
    json.dump({"sequence_id": "db|S4|S4", "domain": {"PFTEST": {"annotations": "None"}}}, open(path, "w"))
    m = read(run(kra_out) / "members.tsv")
    assert states(m, "all", 5, "MOD_RES | K")["db|S4|S4"] == "not_transferred"   # K there, no entry any more
    assert states(m, "all", 2, "ACT_SITE")["db|S4|S4"] == "gap"


def test_missing_target_report_is_refused(kra_out):
    os.remove(target_report(kra_out, "db|S2|S2"))
    with pytest.raises(SystemExit, match="no per-target report"):
        run(kra_out)


def test_target_report_of_another_sequence_is_refused(kra_out):
    path = target_report(kra_out, "db|S1|S1")
    data = json.load(open(path))
    data["sequence_id"] = "db|S2|S2"
    json.dump(data, open(path, "w"))
    with pytest.raises(SystemExit, match="names sequence"):
        run(kra_out)


def test_target_report_without_the_family_is_refused(kra_out):
    path = target_report(kra_out, "db|S1|S1")
    data = json.load(open(path))
    data["domain"] = {"PFOTHER": data["domain"]["PFTEST"]}
    json.dump(data, open(path, "w"))
    with pytest.raises(SystemExit, match="has no PFTEST"):
        run(kra_out)


def test_ties_follow_sequence_name_order(kra_out):
    """Evidence counts that tie keep the donor of the first member in sequence name order, whatever the order of the
    alignment rows (here S3's row comes before S1's)"""
    rows = dict(reversed(list(STO_ROWS.items())))
    write_alignment(kra_out / "out" / "PFTEST" / "PFTEST_hmmalign.sth", rows)
    for sid, interval, pos, donor in (("db|S3|S3", "3-7", "4", "DONOR_OF_S3"), ("db|S1|S1", "1-5", "2", "DONOR_OF_S1")):
        edit_target(kra_out, sid, lambda d, i=interval, p=pos, n=donor: d["hit_intervals"][i]["annotations"]["positions"][p]
                    ["ACT_SITE"].__setitem__("evidence", {"ECO:0000269|PubMed:1": {"rep_mnemo_name": n, "count": 2}}))
    p = json.load(open(run(kra_out) / "profile.json"))
    unit = [x for x in p["units"] if x["view"] == "all" and x["annotation"] == "ACT_SITE"][0]
    assert unit["evidence"] == {"ECO:0000269|PubMed:1": {"count": 2, "donor": "DONOR_OF_S1"}}
