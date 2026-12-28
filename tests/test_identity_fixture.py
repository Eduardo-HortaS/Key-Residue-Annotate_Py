"""
Integration tests for donor identity (--identity-detail off|summary|full) on the real fixture (tests/fixture/),
through executor.py and Nextflow, without and with extra donors.

tests/fixture/reference_outputs_main_1a03516.tar.gz holds every per-family report, range view and aggregated report
that KRA main 1a03516 (before identity existed) wrote on this fixture, through executor.py, which equals Nextflow's
(checked when the archive was made). Against it:
- off reproduces those outputs exactly, key order included, apart from the order of GO terms inside a GO block
  (main wrote them from a set, in an order that changed from run to run; they are now sorted);
- summary and full change nothing but the identity fields they add (essentials.best_identity, "identity" on each
  representative, the donor list at full, donor_identity per domain hit), the representatives (rep_*) of each
  group, now the most identical donor row, and the GO blocks keyed by those representatives.
Since view format 2 (view_version 2) and the donor accession in each GO block, the outputs are compared with the
archive in format 1 (as_format_1): each GO block without its accession, each view without its version and with every
value that format 1 kept from the last position of a range taken from that position. That this is all format 2
changes, and that it keeps every position's value, is checked against the reports (test_views_hold_every_position).
Identity values are recomputed here from each run's own alignment, with an independent copy of the validation
scorer's rule, and the closest donor from the fixture's annotations, so the reports are checked at the depth a
consumer reads them.
"""

import glob
import json
import os
import tarfile

import pytest

from test_pipeline_fixture import (FIXTURE_DIR, FIXTURE_RESOURCES, HMMER_AVAILABLE, NEXTFLOW_AVAILABLE,
                                   compare_outputs, executor_only_files, output_files,
                                   run_executor_on_fixture, run_nextflow_on_fixture)
from test_donor_identity import scorer_identity
from utils import kra_settings

REFERENCE = os.path.join(FIXTURE_DIR, "reference_outputs_main_1a03516.tar.gz")
ARMS = {"off": False, "on": True}
NEW_KEYS = ("identity", "donor_identity", "best_identity")


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    """run(path, arm, level, min_donor_identity=None) -> output folder, each run made once per module"""
    cache = {}

    def run(path, arm, level, min_donor_identity=None):
        key = (path, arm, level, min_donor_identity)
        if key not in cache:
            if not HMMER_AVAILABLE or (path == "nextflow" and not NEXTFLOW_AVAILABLE):
                pytest.skip("HMMER or Nextflow not found")
            suffix = "" if min_donor_identity is None else f"_min{min_donor_identity}"
            folder = str(tmp_path_factory.mktemp(f"{path}_{arm}_{level}{suffix}"))
            runner = run_executor_on_fixture if path == "executor" else run_nextflow_on_fixture
            cache[key] = runner(
                folder, extra_donors=ARMS[arm], identity_detail=level, min_donor_identity=min_donor_identity)
        return cache[key]
    return run


@pytest.fixture(scope="module")
def reference():
    """{arm: {relative path: JSON}} of KRA main 1a03516 on the fixture"""
    data = {"off": {}, "on": {}}
    with tarfile.open(REFERENCE) as archive:
        for member in archive.getmembers():
            if member.isfile():
                arm, relative = member.name.split("/", 1)
                data[arm][relative] = json.load(archive.extractfile(member))
    return data


def report_outputs(output_dir):
    """{relative path: JSON} of the files in the reference: per-family reports, range views, aggregated reports"""
    wanted = ("_report.json", "_ranges.json", "aggregated_report.json")
    return {rel: json.load(open(path, encoding="utf-8")) for (kind, rel), path in output_files(output_dir).items()
            if kind == "sequence" and rel.endswith(wanted)}


def without_identity(data, drop_reps=False):
    """The data without the identity fields; with drop_reps, also without rep_* names and GO blocks"""
    if isinstance(data, dict):
        return {k: without_identity(v, drop_reps) for k, v in data.items()
                if k not in NEW_KEYS and not (drop_reps and (k.startswith("rep_") or k == "GO"))}
    if isinstance(data, list):
        return [without_identity(v, drop_reps) for v in data]
    return data


def report_entries(outputs):
    """(sequence file, family, interval, position, annotation id) -> (entry, interval dict), per-family reports only"""
    entries = {}
    for rel, data in outputs.items():
        if not rel.endswith("_report.json") or rel.endswith("aggregated_report.json"):
            continue
        for family, body in data["domain"].items():
            for interval_key, interval in (body.get("hit_intervals") or {}).items():
                for position, by_id in ((interval.get("annotations") or {}).get("positions") or {}).items():
                    for anno_id, entry in by_id.items():
                        entries[(rel, family, interval_key, position, anno_id)] = (entry, interval)
    return entries


# ---------------------------------------------------------------- format 1 (the archive's)

# Kept per position in format 1 already: never collapsed
FORMAT_1_PER_POSITION = ("hit", "count", "annot_residue", "target_residue", "best_identity", "GO")


def _collapse_entry(node, parent=None):
    """A format 2 range entry in format 1: every {position: value} map that format 1 held as one value (the last
    position's) collapsed to that value; type and description are single values already"""
    out = {}
    for key, value in node.items():
        if key in FORMAT_1_PER_POSITION or (parent == "essentials" and key in ("type", "description")):
            out[key] = value
        elif isinstance(value, dict) and value and all(k.isdigit() for k in value) \
                and not any(isinstance(v, dict) for v in value.values()):
            out[key] = value[max(value, key=int)]
        elif isinstance(value, dict):
            out[key] = _collapse_entry(value, key)
        else:
            raise AssertionError(f"single value {key} in a format 2 range entry")
    return out


def _without_go_accessions(node):
    if isinstance(node, dict):
        return {k: ({donor: {f: x for f, x in block.items() if f != "rep_primary_accession"}
                     for donor, block in v.items()} if k == "GO" and all(isinstance(b, dict) and "terms" in b
                                                                          for b in v.values())
                    else _without_go_accessions(v))
                for k, v in node.items()}
    if isinstance(node, list):
        return [_without_go_accessions(v) for v in node]
    return node


def as_format_1(rel, data):
    """An output of this KRA as format 1 wrote it: GO blocks without rep_primary_accession; a view also without
    view_version and with its range entries collapsed (_collapse_entry)"""
    if not rel.endswith("_ranges.json"):
        return _without_go_accessions(data)
    assert list(data)[0] == "view_version" and data["view_version"] == 2, rel
    view = {k: v for k, v in data.items() if k != "view_version"}
    for by_interval in view["domain"].values():
        for interval in by_interval.values():
            annotations = (interval.get("data") or {}).get("annotations") or {}
            for anno_id, by_range in annotations.items():
                for range_key, entry in by_range.items():
                    entry = _collapse_entry(entry)
                    for donors in (entry.get("GO") or {}).values():
                        for block in donors.values():
                            block.pop("rep_primary_accession", None)
                    by_range[range_key] = entry
    return view


def test_as_format_1_collapses_to_the_last_position():
    entry = {"essentials": {"type": "BINDING", "description": "ATP", "count": {"9": 1, "10": 2}},
             "hit": {"9": True, "10": False},
             "evidence": {"ECO:1": {"rep_mnemo_name": {"9": "A_X", "10": "B_X"}, "count": {"9": 1, "10": 1}}},
             "provenance": {"seed": {"hit": {"9": True, "10": False}, "miss": {"9": False, "10": True}}},
             "GO": {"9": {"A_X": {"rep_primary_accession": "P1", "terms": {"BP": {}, "MF": {}}, "status": "normal"}}}}
    view = {"view_version": 2, "sequence_id": "s", "domain": {"PF1": {"1-20": {"data": {"annotations": {
        "BINDING | ATP": {"9-10": entry}}}}}}}
    out = as_format_1("s/PF1_ranges.json", view)
    assert list(out) == ["sequence_id", "domain"]
    got = out["domain"]["PF1"]["1-20"]["data"]["annotations"]["BINDING | ATP"]["9-10"]
    assert got["evidence"]["ECO:1"] == {"rep_mnemo_name": "B_X", "count": {"9": 1, "10": 1}}
    assert got["provenance"]["seed"] == {"hit": {"9": True, "10": False}, "miss": True}
    assert got["essentials"] == entry["essentials"] and got["hit"] == entry["hit"]
    assert got["GO"] == {"9": {"A_X": {"terms": {"BP": {}, "MF": {}}, "status": "normal"}}}
    report = {"GO": {"A_X": {"rep_primary_accession": "P1", "terms": {"BP": {}, "MF": {}}}}, "x": 1}
    assert as_format_1("s/PF1_report.json", report) == {"GO": {"A_X": {"terms": {"BP": {}, "MF": {}}}}, "x": 1}
    with pytest.raises(AssertionError):
        as_format_1("s/PF1_ranges.json", {"sequence_id": "s", "domain": {}})


# ---------------------------------------------------------------- off = main before identity

def go_terms_sorted(data):
    """The data with only the GO term maps (GO -> donor -> terms -> BP/MF) sorted, every other order kept: KRA
    iterates a set of GO term strings when it writes them, so their order follows Python's per-process string
    hashing and differs between any two runs, of main as well"""
    if isinstance(data, dict):
        return {k: ({ns: dict(sorted(t.items())) for ns, t in v.items()}
                    if k == "terms" and isinstance(v, dict) and set(v) <= {"BP", "MF"} else go_terms_sorted(v))
                for k, v in data.items()}
    if isinstance(data, list):
        return [go_terms_sorted(v) for v in data]
    return data


@pytest.mark.parametrize("path", ["executor", "nextflow"])
@pytest.mark.parametrize("arm", ["off", "on"])
def test_off_reproduces_main_exactly(runs, reference, path, arm):
    outputs = report_outputs(runs(path, arm, "off"))
    assert set(outputs) == set(reference[arm])
    for rel in reference[arm]:
        # order-sensitive: the same keys in the same order, as text, GO term order aside
        assert (json.dumps(go_terms_sorted(as_format_1(rel, outputs[rel])))
                == json.dumps(go_terms_sorted(reference[arm][rel]))), rel
    assert not os.path.exists(os.path.join(runs(path, arm, "off"), "pipeline_info", "kra_settings.json"))


# ---------------------------------------------------------------- summary and full only add

@pytest.mark.parametrize("path", ["executor", "nextflow"])
@pytest.mark.parametrize("arm", ["off", "on"])
@pytest.mark.parametrize("level", ["summary", "full"])
def test_levels_change_only_identity_reps_and_go(runs, reference, path, arm, level):
    outputs = report_outputs(runs(path, arm, level))
    assert set(outputs) == set(reference[arm])
    for rel in reference[arm]:
        assert (json.dumps(go_terms_sorted(without_identity(as_format_1(rel, outputs[rel]), drop_reps=True)))
                == json.dumps(go_terms_sorted(without_identity(reference[arm][rel], drop_reps=True)))), rel


@pytest.mark.parametrize("level", ["off", "summary", "full"])
def test_go_terms_are_sorted(runs, level):
    """GO terms are written sorted. The fixture's GO blocks hold at most one term each, so this guards the format
    only; blocks with several terms are checked on real data (identity_dev compare_levels.py)"""
    checked = 0
    for rel, data in report_outputs(runs("executor", "on", level)).items():
        stack = [data]
        while stack:
            node = stack.pop()
            if isinstance(node, dict):
                terms = node.get("terms")
                if isinstance(terms, dict) and set(terms) <= {"BP", "MF"}:
                    for by_term in terms.values():
                        assert list(by_term) == sorted(by_term), rel
                        checked += 1
                stack.extend(node.values())
            elif isinstance(node, list):
                stack.extend(node)
    assert checked > 0


@pytest.mark.parametrize("arm", ["off", "on"])
def test_reps_and_go_follow_identity(runs, reference, arm):
    """GO blocks are keyed by the evidence representatives, start with that representative's accession and, for a
    donor main also compared, hold the same comparison; representatives do change on the fixture"""
    full = report_entries(report_outputs(runs("executor", arm, "full")))
    main = report_entries(reference[arm])
    changed = 0
    for key, (entry, _) in full.items():
        old_entry = main[key][0]
        assert set(entry["evidence"]) == set(old_entry["evidence"]), key
        reps = {rep["rep_mnemo_name"]: rep["rep_primary_accession"] for rep in entry["evidence"].values()}
        assert set(entry.get("GO", {})) <= set(reps), key
        for donor, go in entry.get("GO", {}).items():
            assert list(go)[0] == "rep_primary_accession" and go["rep_primary_accession"] == reps[donor], (key, donor)
            if donor in old_entry.get("GO", {}):
                comparison = {k: v for k, v in go.items() if k != "rep_primary_accession"}
                assert go_terms_sorted(comparison) == go_terms_sorted(old_entry["GO"][donor]), (key, donor)
        changed += sum(rep["rep_mnemo_name"] != old_entry["evidence"][code]["rep_mnemo_name"]
                       for code, rep in entry["evidence"].items())
    assert changed > 0


@pytest.mark.parametrize("path", ["executor", "nextflow"])
@pytest.mark.parametrize("arm", ["off", "on"])
def test_summary_is_full_without_donor_lists(runs, path, arm):
    summary = report_outputs(runs(path, arm, "summary"))
    full = report_outputs(runs(path, arm, "full"))

    def drop_donor_lists(data):
        # the entry-level donor list, {tier: {donor: identity}}, is the only "identity" holding dicts (the views keep
        # each representative's identity per position, {position: identity}, at both levels)
        if isinstance(data, dict):
            return {k: drop_donor_lists(v) for k, v in data.items()
                    if not (k == "identity" and isinstance(v, dict) and any(isinstance(x, dict) for x in v.values()))}
        if isinstance(data, list):
            return [drop_donor_lists(v) for v in data]
        return data
    for rel in full:
        assert json.dumps(summary[rel]) == json.dumps(drop_donor_lists(full[rel])), rel


# ---------------------------------------------------------------- identity values at consumer depth

def alignment_rows(output_dir, family):
    """({target name: {interval: row}}, {donor mnemonic: [rows]}) from the run's own hmmalign alignment"""
    path = glob.glob(os.path.join(output_dir, family, f"{family}_hmmalign.sth"))[0]
    targets, donors = {}, {}
    for line in open(path, encoding="utf-8"):
        if not line.strip() or line.startswith("#") or line.startswith("//"):
            continue
        name, row = line.split()[:2]
        if "target/" in name:
            target, interval = name.split("target/")[0], name.split("/")[-1]
            targets.setdefault(target, {})[interval] = row
        else:
            donors.setdefault(name.split("/")[0], []).append(row)
    return targets, donors


def annotated_donors(family, extras):
    """{mnemonic: accession} of the donors with annotations: annotations.json, plus extra_donors.json with extras"""
    donors = {}
    files = ["annotations.json"] + (["extra_donors.json"] if extras else [])
    for name in files:
        path = os.path.join(FIXTURE_RESOURCES, family, name)
        if not os.path.isfile(path):
            continue
        data = json.load(open(path, encoding="utf-8"))
        if data == {"sequence_id": {}}:
            continue
        for mnemo, positions in data.items():
            accession = next((a.get("entry") for pos, annotations in positions.items() if pos != "0" and isinstance(annotations, list)
                              for a in annotations if isinstance(a, dict) and a.get("entry")), None)
            donors.setdefault(mnemo, accession)
    return donors


def rep_groups(entry):
    """Every representative of an entry: evidence codes, paired positions, additional-key values"""
    groups = list((entry.get("evidence") or {}).values()) + list((entry.get("paired_position") or {}).values())
    for by_value in (entry.get("additional_keys") or {}).values():
        groups += list(by_value.values())
    return groups


@pytest.mark.parametrize("arm", ["off", "on"])
def test_identity_values_recomputed_from_alignment(runs, reference, arm):
    """At full: every identity in the reports is the identity of one of that donor's rows to the target's row,
    recomputed from the run's alignment; donor lists, best_identity, representatives and the closest donor agree"""
    output_dir = runs("executor", arm, "full")
    main = report_entries(reference[arm])
    outputs = report_outputs(output_dir)
    checked = {"donors": 0, "reps": 0, "hits": 0, "reps_vs_main": 0}
    tiers = ("seed", "non_seed") if ARMS[arm] else ("seed",)
    for rel, data in outputs.items():
        if not rel.endswith("_report.json") or rel.endswith("aggregated_report.json"):
            continue
        target = data["sequence_id"]
        accession, mnemonic = target.split("|")[1], target.split("|")[2]
        for family, body in data["domain"].items():
            targets, rows = alignment_rows(output_dir, family)
            candidates = {m: a for m, a in annotated_donors(family, ARMS[arm]).items()
                          if m in rows and a != accession and m != mnemonic}
            for interval_key, interval in body["hit_intervals"].items():
                target_row = targets[target][interval_key]
                row_ids = {m: [round(scorer_identity(target_row, r), 2) for r in rows[m]] for m in rows}
                per_donor = {m: max(row_ids[m]) for m in candidates}
                donor_identity = interval["donor_identity"]
                assert donor_identity["donors_compared"] == len(candidates), (rel, interval_key)
                if candidates:
                    closest = donor_identity["closest"]
                    assert closest["identity"] == max(per_donor.values()), (rel, interval_key)
                    assert per_donor[closest["rep_mnemo_name"]] == closest["identity"]
                    assert closest["rep_primary_accession"] == candidates[closest["rep_mnemo_name"]]
                else:
                    assert donor_identity["closest"] is None
                checked["hits"] += 1
                for position, by_id in ((interval.get("annotations") or {}).get("positions") or {}).items():
                    for anno_id, entry in by_id.items():
                        donors = {}
                        assert set(entry["identity"]) <= set(tiers)
                        for tier, by_donor in entry["identity"].items():
                            assert list(by_donor) == sorted(by_donor, key=lambda m: (-by_donor[m], m))
                            for m, identity in by_donor.items():
                                assert m in candidates and identity in row_ids[m], (rel, m, identity)
                                donors[m] = identity
                                checked["donors"] += 1
                        best = entry["essentials"]["best_identity"]
                        assert best == max(donors.values()) <= donor_identity["closest"]["identity"]
                        assert len(donors) <= entry["essentials"]["count"]
                        for rep in rep_groups(entry):
                            m = rep["rep_mnemo_name"]
                            assert m in donors and rep["identity"] in row_ids[m] and rep["identity"] <= donors[m]
                            assert rep["rep_primary_accession"] == candidates[m]
                            checked["reps"] += 1
                        assert best == max(rep["identity"] for rep in entry["evidence"].values())
                        # a representative never less identical than main's, where main's donor has one row
                        old = main[(rel, family, interval_key, position, anno_id)][0]["evidence"]
                        for code, rep in entry["evidence"].items():
                            old_donor = old[code]["rep_mnemo_name"]
                            if len(rows.get(old_donor, [])) == 1:
                                assert rep["identity"] >= row_ids[old_donor][0], (rel, position, code)
                                checked["reps_vs_main"] += 1
    assert all(checked.values()), checked


# ---------------------------------------------------------------- views

@pytest.mark.parametrize("arm", ["off", "on"])
@pytest.mark.parametrize("level", ["summary", "full"])
def test_views_follow_reports_per_position(runs, arm, level):
    outputs = report_outputs(runs("executor", arm, level))
    entries = report_entries(outputs)
    checked = 0
    for rel, view in outputs.items():
        if not rel.endswith("_ranges.json"):
            continue
        report_rel = rel.replace("_ranges.json", "_report.json")
        for family, by_interval in view["domain"].items():
            for interval_key, interval_view in by_interval.items():
                for anno_id, by_range in ((interval_view.get("data") or {}).get("annotations") or {}).items():
                    for range_data in by_range.values():
                        assert "identity" not in range_data   # donor lists stay in the reports
                        for position in range_data.get("hit", {}):
                            entry = entries[(report_rel, family, interval_key, position, anno_id)][0]
                            assert range_data["essentials"]["best_identity"][position] == entry["essentials"]["best_identity"]
                            checked += 1
    assert checked > 0


def _leaves(node, path=()):
    """{path: value} of every non-dict value under node"""
    out = {}
    for key, value in node.items():
        if isinstance(value, dict):
            out.update(_leaves(value, path + (key,)))
        else:
            out[path + (key,)] = value
    return out


@pytest.mark.parametrize("arm", ["off", "on"])
@pytest.mark.parametrize("level", ["off", "summary", "full"])
def test_views_hold_every_position(runs, arm, level):
    """View format 2 at consumer depth: each range entry holds, for every position of the range, that position's
    report values, each at {position: value} under the report's own path (type and description once, GO under the
    position, the donor-list identity left out), and nothing else"""
    outputs = report_outputs(runs("executor", arm, level))
    entries = report_entries(outputs)
    checked = {"positions": 0, "values": 0}
    for rel, view in outputs.items():
        if not rel.endswith("_ranges.json"):
            continue
        assert view["view_version"] == 2, rel
        report_rel = rel.replace("_ranges.json", "_report.json")
        for family, by_interval in view["domain"].items():
            for interval_key, interval_view in by_interval.items():
                for anno_id, by_range in ((interval_view.get("data") or {}).get("annotations") or {}).items():
                    for range_key, range_data in by_range.items():
                        start, end = map(int, range_key.split("-"))
                        positions = [str(p) for p in range(start, end + 1)
                                     if (report_rel, family, interval_key, str(p), anno_id) in entries]
                        assert positions and sorted(range_data["hit"], key=int) == positions, (rel, range_key)
                        expected = {}
                        for position in positions:
                            entry = dict(entries[(report_rel, family, interval_key, position, anno_id)][0])
                            entry.pop("identity", None) if isinstance(entry.get("identity"), dict) else None
                            go = entry.pop("GO", None)
                            if go is not None:
                                expected[("GO", position)] = go
                            for path, value in _leaves(entry).items():
                                if path in (("essentials", "type"), ("essentials", "description")):
                                    assert expected.setdefault(path, value) == value, (rel, range_key, path)
                                else:
                                    expected[path + (position,)] = value
                            checked["positions"] += 1
                        got = {path: value for path, value in _leaves(range_data).items()
                               if path[0] != "GO"}
                        got.update({("GO", p): blocks for p, blocks in (range_data.get("GO") or {}).items()})
                        assert got == expected, (rel, range_key)
                        checked["values"] += len(got)
    # The fixture's ranges are all one position long, so no value differs between positions here: that case is
    # checked by test_make_view_jsons (test_merge_nested_data_keeps_every_value_per_position) and on real data
    assert checked["positions"] and checked["values"], checked


@pytest.mark.parametrize("arm", ["off", "on"])
@pytest.mark.parametrize("level", ["off", "summary", "full"])
def test_go_blocks_name_their_donor_accession(runs, arm, level):
    """Every GO block, in the per-family and aggregated reports and in the views, starts with rep_primary_accession,
    the accession of the evidence representative its key names (the fixture donors' accessions)"""
    outputs = report_outputs(runs("executor", arm, level))
    families = {f for rel, data in outputs.items() if rel.endswith("_report.json") for f in data.get("domain", {})}
    accession_of = {}
    for family in families:
        accession_of.update(annotated_donors(family, ARMS[arm]))
    checked = 0
    for rel, data in outputs.items():
        stack = [data]
        while stack:
            node = stack.pop()
            if isinstance(node, dict):
                for key, value in node.items():
                    if key == "GO" and isinstance(value, dict):
                        blocks = value.values() if rel.endswith("_report.json") else \
                            [b for by_donor in value.values() for b in by_donor.values()]
                        names = value if rel.endswith("_report.json") else \
                            {d for by_donor in value.values() for d in by_donor}
                        evidence_names = {r["rep_mnemo_name"] for r in (node.get("evidence") or {}).values()
                                          if isinstance(r.get("rep_mnemo_name"), str)}
                        if rel.endswith("_report.json"):
                            assert set(names) <= evidence_names, (rel, names)
                        for donor, block in ((value.items()) if rel.endswith("_report.json") else
                                             [(d, b) for by_donor in value.values() for d, b in by_donor.items()]):
                            assert list(block)[0] == "rep_primary_accession", (rel, donor)
                            assert block["rep_primary_accession"] == accession_of[donor], (rel, donor)
                            checked += 1
                    else:
                        stack.append(value)
            elif isinstance(node, list):
                stack.extend(node)
    assert checked > 0


# ---------------------------------------------------------------- settings and both paths

@pytest.mark.parametrize("path", ["executor", "nextflow"])
@pytest.mark.parametrize("level", ["summary", "full"])
def test_settings_file(runs, path, level):
    with open(os.path.join(runs(path, "off", level), "pipeline_info", "kra_settings.json"), encoding="utf-8") as f:
        assert json.load(f) == kra_settings(level)


@pytest.mark.parametrize("level", ["summary", "full"])
def test_executor_pipeline_info_holds_only_settings(runs, level):
    """pipeline_info/ is not a sequence folder: the executor writes only kra_settings.json there, as Nextflow does
    (its merge and view steps once took it for a sequence and left an aggregated_report.json in it)"""
    assert os.listdir(os.path.join(runs("executor", "off", level), "pipeline_info")) == ["kra_settings.json"]


@pytest.mark.parametrize("level", ["off", "full"])
def test_run_summary_closest_identity_follows_level(runs, level):
    """Each hit's closest_identity in run_summary.json is the view's donor_identity closest identity, and null when
    identity detail is off (no donor_identity at all)"""
    out = runs("executor", "on", level)
    with open(os.path.join(out, "run_summary.json"), encoding="utf-8") as f:
        proteins = json.load(f)["proteins"]
    checked = 0
    for folder, protein in proteins.items():
        for pfam, family in protein["families"].items():
            with open(os.path.join(out, folder, f"{pfam}_ranges.json"), encoding="utf-8") as f:
                intervals = json.load(f)["domain"][pfam]
            for key, hit in family["hits"].items():
                data = intervals[key]["data"]
                if level == "off":
                    assert "donor_identity" not in data and hit["closest_identity"] is None
                else:
                    closest = data["donor_identity"]["closest"]
                    assert hit["closest_identity"] == (closest["identity"] if closest else None)
                checked += 1
    assert checked >= 8
    if level == "full":
        assert any(h["closest_identity"] is not None
                   for p in proteins.values() for fam in p["families"].values() for h in fam["hits"].values())


@pytest.mark.parametrize("arm", ["off", "on"])
@pytest.mark.parametrize("level", ["off", "full"])
def test_nextflow_reproduces_executor(runs, arm, level):
    """summary is covered by test_pipeline_fixture (the default level)"""
    comparison = compare_outputs(runs("executor", arm, level), runs("nextflow", arm, level))
    assert comparison["different"] == []
    assert comparison["only_nextflow"] == []
    assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files


def test_executor_rejects_unknown_level(tmp_path):
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    with pytest.raises(AssertionError, match="Invalid identity_detail value: 'partial'"):
        run_executor_on_fixture(str(tmp_path), identity_detail="partial")
    assert not os.path.exists(os.path.join(str(tmp_path), "out", "pipeline_info", "kra_settings.json"))


def test_nextflow_rejects_unknown_level(tmp_path):
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    with pytest.raises(AssertionError, match="--identity_detail must be off, summary or full"):
        run_nextflow_on_fixture(str(tmp_path), identity_detail="partial")


# ---------------------------------------------------------------- minimum donor identity (--min_donor_identity)

def _has_any_identity_key(node):
    if isinstance(node, dict):
        if any(k in NEW_KEYS for k in node):
            return True
        return any(_has_any_identity_key(v) for v in node.values())
    if isinstance(node, list):
        return any(_has_any_identity_key(v) for v in node)
    return False


def _intervals_by_report(outputs):
    intervals = {}
    for rel, data in outputs.items():
        if not rel.endswith("_report.json") or rel.endswith("aggregated_report.json"):
            continue
        for family, body in data["domain"].items():
            for interval_key, interval in (body.get("hit_intervals") or {}).items():
                intervals[(rel, family, interval_key)] = interval
    return intervals


@pytest.mark.parametrize("path", ["executor", "nextflow"])
@pytest.mark.parametrize("arm", ["off", "on"])
@pytest.mark.parametrize("level", ["off", "summary"])
def test_min_donor_identity_zero_equals_no_option(runs, path, arm, level):
    baseline = report_outputs(runs(path, arm, level))
    with_zero = report_outputs(runs(path, arm, level, 0))
    assert set(with_zero) == set(baseline)
    for rel in baseline:
        assert json.dumps(with_zero[rel]) == json.dumps(baseline[rel]), rel
    settings_path = os.path.join(runs(path, arm, level, 0), "pipeline_info", "kra_settings.json")
    if level == "off":
        assert not os.path.exists(settings_path)
    else:
        assert json.load(open(settings_path, encoding="utf-8")) == kra_settings(level, 0)


@pytest.mark.parametrize("path", ["executor", "nextflow"])
def test_min_donor_identity_100_keeps_only_identical_and_preserves_intervals(runs, path):
    base_dir = runs(path, "on", "full")
    high_dir = runs(path, "on", "full", 100)
    base_intervals = _intervals_by_report(report_outputs(base_dir))
    high_intervals = _intervals_by_report(report_outputs(high_dir))
    assert set(high_intervals) == set(base_intervals)
    for key, base_iv in base_intervals.items():
        high_iv = high_intervals[key]
        assert high_iv["donor_identity"] == base_iv["donor_identity"], key
        assert high_iv["conservations"] == base_iv["conservations"], key
    for entry, _ in report_entries(report_outputs(high_dir)).values():
        assert entry["essentials"]["best_identity"] == 100.0
        for by_donor in entry["identity"].values():
            assert all(identity == 100.0 for identity in by_donor.values())
    if path == "nextflow":
        comparison = compare_outputs(runs("executor", "on", "full", 100), high_dir)
        assert comparison["different"] == []
        assert comparison["only_nextflow"] == []
        assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files


@pytest.mark.parametrize("path", ["executor", "nextflow"])
def test_min_donor_identity_intermediate_threshold(runs, path):
    threshold = 50
    base_dir = runs(path, "on", "full")
    filt_dir = runs(path, "on", "full", threshold)
    base_outputs = report_outputs(base_dir)
    filt_outputs = report_outputs(filt_dir)

    base_intervals = _intervals_by_report(base_outputs)
    filt_intervals = _intervals_by_report(filt_outputs)
    assert set(filt_intervals) == set(base_intervals) and len(filt_intervals) > 0
    for key, base_iv in base_intervals.items():
        assert filt_intervals[key]["donor_identity"] == base_iv["donor_identity"], key
        assert filt_intervals[key]["conservations"] == base_iv["conservations"], key

    base_entries = report_entries(base_outputs)
    filt_entries = report_entries(filt_outputs)
    assert set(filt_entries) <= set(base_entries)

    surviving_donors = 0
    filtered_positions = len(base_entries) - len(filt_entries)
    for entry, _ in filt_entries.values():
        assert entry["essentials"]["best_identity"] >= threshold
        for by_donor in entry["identity"].values():
            for identity in by_donor.values():
                assert identity >= threshold
                surviving_donors += 1
        for rep in rep_groups(entry):
            assert rep["identity"] >= threshold
    assert surviving_donors > 0
    assert filtered_positions > 0 or any(
        filt_entries[k][0]["essentials"]["count"] < base_entries[k][0]["essentials"]["count"]
        for k in filt_entries
    )
    assert json.load(open(os.path.join(filt_dir, "pipeline_info", "kra_settings.json"), encoding="utf-8")) == kra_settings("full", threshold)
    if path == "nextflow":
        comparison = compare_outputs(runs("executor", "on", "full", threshold), filt_dir)
        assert comparison["different"] == []
        assert comparison["only_nextflow"] == []
        assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files


@pytest.mark.parametrize("path", ["executor", "nextflow"])
def test_min_donor_identity_with_identity_detail_off_on_fixture(runs, path):
    """Q1=A: off + X>0 filters donors, omits report identity fields, and writes kra_settings.json"""
    threshold = 50
    off_dir = runs(path, "on", "off", threshold)
    summary_dir = runs(path, "on", "summary", threshold)
    off_outputs = report_outputs(off_dir)
    summary_outputs = report_outputs(summary_dir)

    assert set(off_outputs) == set(summary_outputs)
    for rel in off_outputs:
        assert not _has_any_identity_key(off_outputs[rel]), rel
        assert (json.dumps(without_identity(off_outputs[rel], drop_reps=True))
                == json.dumps(without_identity(summary_outputs[rel], drop_reps=True))), rel
    assert json.load(open(os.path.join(off_dir, "pipeline_info", "kra_settings.json"), encoding="utf-8")) == kra_settings("off", threshold)
    if path == "nextflow":
        comparison = compare_outputs(runs("executor", "on", "off", threshold), off_dir)
        assert comparison["different"] == []
        assert comparison["only_nextflow"] == []
        assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files


@pytest.mark.parametrize("bad_value", ["-1", "101", "abc"])
def test_executor_rejects_bad_min_donor_identity(tmp_path, bad_value):
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    with pytest.raises(AssertionError, match="Invalid min_donor_identity value"):
        run_executor_on_fixture(str(tmp_path), min_donor_identity=bad_value)
    assert not os.path.exists(os.path.join(str(tmp_path), "out", "pipeline_info", "kra_settings.json"))


@pytest.mark.parametrize("bad_value", ["-1", "101", "abc"])
def test_nextflow_rejects_bad_min_donor_identity(tmp_path, bad_value):
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    with pytest.raises(AssertionError, match="--min_donor_identity must be a number between 0 and 100"):
        run_nextflow_on_fixture(str(tmp_path), min_donor_identity=bad_value)
    assert not os.path.exists(os.path.join(str(tmp_path), "results", "pipeline_info", "kra_settings.json"))
