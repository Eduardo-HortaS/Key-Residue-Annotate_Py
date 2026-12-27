"""
group_site_profile.py

Copyright 2026 Eduardo Horta Santos <GitHub: Eduardo-HortaS>

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
MA 02110-1301, USA.

Group site profile over one KRA run: for every annotated alignment column of every family, how many members of each
user-defined group keep the donor residue, change it, have no residue there, or lack the domain; each group is
contrasted with the rest of the run (its background). Post-processing only: reads KRA's published output and never
writes into it.

Inputs
  --kra-out   a KRA output folder (the Nextflow --outdir or the executor's output): one <PF>/ folder per family with
              <PF>_hmmalign.sth, and each member's per-target report <sequence>/<PF>_report.json (<sequence> is the
              sequence_id with '|' as '-'), under sequences/ in the Nextflow layout and at the top in the executor's.
              The members of a family are its alignment's target rows; their reports are read one at a time, in
              sequence_id order (sorted), so memory follows one member, not the family. A whole-family report
              <PF>/<PF>_report.json, if present, is not read. Every member of a family is aligned in the same hmmalign
              call, so alignment columns are shared within one run (not between runs).
  --groups    TSV with columns sequence_id and group; sequence_id exactly as in the FASTA header KRA was given.
              Every sequence of the run must be in exactly one group.

States, per (family, alignment column, annotation key) unit and member (names follow make_view_jsons.py):
  match            KRA entry, hit: the member has the donor residue
  miss             KRA entry, miss: the member has another residue
  not_transferred  the member has a residue at the column but KRA wrote no entry for that annotation there
  gap              the member has the domain but no residue at the column
  no_domain        no hit interval of the family in the member
A member with several intervals of a family counts once, by priority match > miss > not_transferred > gap.

Where members disagree, the first member in sequence_id order decides: the representative donor of an evidence code
whose largest count ties, and the unit's annotation type and donor residue when they tie. Earlier versions read the
whole-family report in its own order, so their profiles may differ from today's only there.

Views: "all" uses every entry; "seed" uses only entries a seed donor supports (provenance.seed hit or miss), as the
annotations_seed index of make_view_jsons.py. Other entries count as not_transferred in the seed view.

Contrast (descriptive only): Fisher's exact test, two-sided, match versus the other states among members with the
domain, group versus background; Benjamini-Hochberg within (view, family). A unit is flagged characteristic of a
group when q < --max-q, |fraction matched minus background| >= --min-diff and the group has at least --min-n members
with the domain. Groups that follow lineage show lineage residues: read the flags with the group sizes.

Display (profile.json, for a Nightingale viewer): the stable axis is the HMM match state. Per family: model_length,
consensus (majority residue of all members at each match state; ties to the alphabetically first residue; '-' where no
member has a residue) and one consensus per group, so a sequence track can show them. Per unit: unit_id, built from
family, match state (or alignment column for insert columns) and annotation key, with every character outside
[A-Za-z0-9_-] replaced by '_' (safe as an HTML id and a Nightingale feature accession), so it is the same across runs; and the donor
evidence (code -> largest donor count and its representative donor). Member links: interval and target_position
index the member's own view, sequences/<sequence_id with '|' as '-'>/<family>_ranges.json.

Outputs (in --output-dir, which must not exist): units.tsv (one row per unit, view and group), members.tsv (one row
per unit, view and member with the domain, with the member's interval and position to link to its own
<PF>_ranges.json view; members without the domain are implied by the groups file),
group_summary.tsv, profile.json (the same content, versioned, for display tools).
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict

SCHEMA_VERSION = "1.1"
STATES = ("match", "miss", "not_transferred", "gap", "no_domain")
PRIORITY = {"match": 0, "miss": 1, "not_transferred": 2, "gap": 3}
VIEWS = ("all", "seed")


def parse_arguments(argv=None):
    p = argparse.ArgumentParser(description="Per-group site profile over one KRA run's output.")
    p.add_argument("--kra-out", required=True, help="KRA output folder with one <PF>/ folder per family")
    p.add_argument("--groups", required=True, help="TSV with columns sequence_id and group")
    p.add_argument("--output-dir", required=True, help="New folder for the outputs (refused if it exists)")
    p.add_argument("--label", default="", help="Free text stored in profile.json, e.g. the run's arm")
    p.add_argument("--min-n", type=int, default=5, help="Minimum group members with the domain to flag a unit")
    p.add_argument("--min-diff", type=float, default=0.30, help="Minimum |fraction matched - background|")
    p.add_argument("--max-q", type=float, default=0.05, help="Maximum Benjamini-Hochberg q")
    return p.parse_args(argv)


# ---------- statistics (standard library only) ----------

def _logc(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def fisher_two_sided(a, b, c, d):
    """Two-sided Fisher's exact p for [[a, b], [c, d]]: sum of the tables at most as probable as the observed one."""
    r1, c1, n = a + b, a + c, a + b + c + d
    if n == 0 or r1 == 0 or r1 == n or c1 == 0 or c1 == n:
        return 1.0
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    logp = {x: _logc(c1, x) + _logc(n - c1, r1 - x) - _logc(n, r1) for x in range(lo, hi + 1)}
    obs = logp[a]
    p = sum(math.exp(v) for v in logp.values() if v <= obs + 1e-9)
    return min(1.0, p)


def bh(pvalues):
    """Benjamini-Hochberg q values, in the input order."""
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    q = [1.0] * m
    running = 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * m / rank)
        q[i] = running
    return q


# ---------- reading KRA output ----------

def read_groups(path):
    groups = {}
    with open(path, encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        if not {"sequence_id", "group"} <= set(reader.fieldnames or []):
            sys.exit(f"group_site_profile: {path} needs columns sequence_id and group")
        for row in reader:
            sid = row["sequence_id"].strip()
            if sid in groups:
                sys.exit(f"group_site_profile: {sid} appears twice in {path}")
            groups[sid] = row["group"].strip()
    if not groups:
        sys.exit(f"group_site_profile: no rows in {path}")
    return groups


def read_stockholm(path):
    """Member rows and the RF line. Member rows are named <sequence_id>target/<...>/<start>-<end> by KRA; seed and
    extra-donor rows are not members. Returns ({(sequence_id, 'start-end'): row}, rf)."""
    rows, rf = {}, ""
    with open(path, encoding="utf-8") as f:
        for line in f:
            if line.startswith("#=GC RF"):
                rf += line.split()[-1]
                continue
            if not line.strip() or line.startswith("#") or line.startswith("//"):
                continue
            name, seq = line.split()[0], line.split()[-1]
            if "target/" not in name:
                continue
            sid, rest = name.rsplit("target/", 1)
            key = (sid, rest.rsplit("/", 1)[-1])
            rows[key] = rows.get(key, "") + seq
    return rows, rf


def match_states(rf):
    """Column index (0-based) -> HMM match state (1-based), None for insert columns."""
    out, k = [], 0
    for ch in rf:
        if ch not in ".-":
            k += 1
            out.append(k)
        else:
            out.append(None)
    return out


def seed_state(entry):
    prov = (entry.get("provenance") or {}).get("seed") or {}
    if prov.get("hit") is True:
        return "match"
    if prov.get("miss") is True:
        return "miss"
    return None


def sequence_root(kra_out):
    """Folder holding the per-target <sequence>/ folders: sequences/ in the Nextflow layout, else the output itself"""
    nextflow = os.path.join(kra_out, "sequences")
    return nextflow if os.path.isdir(nextflow) else kra_out


def target_reports(kra_out, family, sids):
    """(sequence_id, family data) of each member's per-target report, one file at a time, in sorted sequence_id order.
    An empty target's report holds {"annotations": "None"}, which has no hit_intervals, as an empty target in the
    whole-family report."""
    root = sequence_root(kra_out)
    for sid in sorted(sids):
        path = os.path.join(root, sid.replace("|", "-"), f"{family}_report.json")
        if not os.path.isfile(path):
            sys.exit(f"group_site_profile: no per-target report {path} for {sid}, a member of {family}")
        with open(path, encoding="utf-8") as f:
            report = json.load(f)
        if report.get("sequence_id") != sid:
            sys.exit(f"group_site_profile: {path} names sequence {report.get('sequence_id')!r}, expected {sid!r}")
        data = (report.get("domain") or {}).get(family)
        if not isinstance(data, dict):
            sys.exit(f"group_site_profile: {path} has no {family} data")
        yield sid, data


def profile_family(kra_out, family, sth_path, groups):
    """Units of one family: {(column, annotation key): {'annot_residues': Counter, 'type': str,
    'members': {view: {sequence_id: (state, interval, position, residue)}}}}, plus the member rows found."""
    rows, rf = read_stockholm(sth_path)
    members = {s for s, _ in rows}
    unknown = sorted(members - set(groups))
    if unknown:
        sys.exit(f"group_site_profile: {len(unknown)} sequences of {sth_path} are not in the groups file, e.g. {unknown[:3]}")

    # entries[(col, aid)][sid] = list of (interval, position, state_all, state_seed, target_residue)
    entries = defaultdict(lambda: defaultdict(list))
    unit_meta = {}
    for sid, sv in target_reports(kra_out, family, members):
        for interval, data in (sv.get("hit_intervals") or {}).items():
            if (sid, interval) not in rows:
                sys.exit(f"group_site_profile: no alignment row for {sid} {interval} in {sth_path}")
            row = rows[(sid, interval)]
            t2a = (data.get("position_conversion") or {}).get("target_to_aln") or {}
            for pos, ents in ((data.get("annotations") or {}).get("positions") or {}).items():
                col = int(t2a[pos])
                for aid, e in ents.items():
                    ess = e.get("essentials") or {}
                    tres = ess.get("target_residue", "")
                    if row[col].upper() != str(tres).upper():
                        sys.exit(f"group_site_profile: {sid} {interval} position {pos}: column {col} holds "
                                 f"{row[col]!r}, the report says {tres!r}")
                    meta = unit_meta.setdefault((col, aid), {"type": ess.get("type", aid.split(" | ")[0]),
                                                             "annot_residues": Counter(), "evidence": {}})
                    meta["annot_residues"][ess.get("annot_residue", "")] += 1
                    for code, ev in (e.get("evidence") or {}).items():
                        cnt = ev.get("count") if isinstance(ev.get("count"), int) else 0
                        donor = ev.get("rep_mnemo_name") or ev.get("rep_primary_accession") or ""
                        if code not in meta["evidence"] or cnt > meta["evidence"][code][0]:
                            meta["evidence"][code] = (cnt, donor)
                    state_all = "match" if e.get("hit") is True else "miss"
                    entries[(col, aid)][sid].append((interval, int(pos), state_all, seed_state(e), tres))

    # every member's best state per unit and view
    member_intervals = defaultdict(list)
    for (sid, interval), row in rows.items():
        member_intervals[sid].append((interval, row))
    units = {}
    for (col, aid), by_sid in entries.items():
        per_view = {v: {} for v in VIEWS}
        for sid in groups:
            if sid not in member_intervals:
                for v in VIEWS:
                    per_view[v][sid] = ("no_domain", "", None, "")
                continue
            for v in VIEWS:
                best = None
                for interval, row in member_intervals[sid]:
                    ch = row[col]
                    found = [x for x in by_sid.get(sid, []) if x[0] == interval]
                    if found:
                        st = found[0][2] if v == "all" else (found[0][3] or "not_transferred")
                        cand = (st, interval, found[0][1], ch.upper())
                    elif ch.isalpha():
                        cand = ("not_transferred", interval, None, ch.upper())
                    else:
                        cand = ("gap", interval, None, "")
                    if best is None or PRIORITY[cand[0]] < PRIORITY[best[0]]:
                        best = cand
                per_view[v][sid] = best
        units[(col, aid)] = {**unit_meta[(col, aid)], "members": per_view}
    return units, rf


# ---------- counting and contrast ----------

def count(states):
    c = Counter(s[0] for s in states)
    res = Counter(s[3] for s in states if s[3])
    n_dom = len(states) - c["no_domain"]
    return c, res, n_dom


def sanitize(value):
    """Safe as an HTML id and a Nightingale feature accession: every run of characters outside [A-Za-z0-9_-] becomes '_'."""
    return re.sub(r"[^a-zA-Z0-9_-]+", "_", value)


def evidence_text(evidence):
    return ";".join(f"{code} x{cnt} [{donor}]" for code, (cnt, donor) in
                    sorted(evidence.items(), key=lambda x: (-x[1][0], x[0])))


def consensus(rows, rf):
    """Majority residue at each match state over the given alignment rows; ties to the alphabetically first
    residue; '-' where no row has a residue."""
    out = []
    for i, ch in enumerate(rf):
        if ch in ".-":
            continue
        c = Counter(r[i].upper() for r in rows if i < len(r) and r[i].isalpha())
        out.append(min(c, key=lambda x: (-c[x], x)) if c else "-")
    return "".join(out)


def unit_ids(family, units, rf):
    """Stable unit identifiers: family, match state (or column for insert columns) and annotation key."""
    ms = match_states(rf)
    ids, seen = {}, Counter()
    for (col, aid) in sorted(units):
        pos = f"ms{ms[col]}" if col < len(ms) and ms[col] else f"col{col + 1}"
        base = sanitize(f"{family}_{pos}_{aid}")
        seen[base] += 1
        ids[(col, aid)] = base if seen[base] == 1 else f"{base}_{seen[base]}"
    return ids


def residue_text(counter):
    return ",".join(f"{r}:{n}" for r, n in sorted(counter.items(), key=lambda x: (-x[1], x[0])))


def build_rows(family, units, rf, groups, args):
    ms = match_states(rf)
    group_names = sorted(set(groups.values()))
    members_by_group = defaultdict(list)
    for sid, g in groups.items():
        members_by_group[g].append(sid)
    uid = unit_ids(family, units, rf)
    unit_rows, member_rows = [], []
    for view in VIEWS:
        block = []
        for (col, aid), u in sorted(units.items()):
            states = u["members"][view]
            annot = u["annot_residues"].most_common(1)[0][0]
            for g in group_names:
                ing = [states[s] for s in members_by_group[g]]
                bg = [states[s] for s in groups if groups[s] != g]
                c, res, n_dom = count(ing)
                bc, bres, bn_dom = count(bg)
                frac = c["match"] / n_dom if n_dom else None
                bfrac = bc["match"] / bn_dom if bn_dom else None
                p = fisher_two_sided(c["match"], n_dom - c["match"], bc["match"], bn_dom - bc["match"])
                block.append({
                    "view": view, "unit_id": uid[(col, aid)], "evidence": evidence_text(u["evidence"]),
                    "evidence_map": {code: {"count": cnt, "donor": donor} for code, (cnt, donor) in u["evidence"].items()},
                    "family": family, "aln_column": col + 1, "match_state": ms[col] if col < len(ms) else None,
                    "annotation": aid, "type": u["type"], "annot_residue": annot,
                    "annot_residues_seen": residue_text(u["annot_residues"]), "group": g, "n": len(ing),
                    "n_domain": n_dom, **{s: c[s] for s in STATES},
                    "frac_match": frac, "residues": residue_text(res),
                    "bg_n_domain": bn_dom, "bg_match": bc["match"], "bg_frac_match": bfrac,
                    "bg_residues": residue_text(bres),
                    "diff": (frac - bfrac) if frac is not None and bfrac is not None else None, "p": p})
            for sid, st in sorted(states.items()):
                if st[0] == "no_domain":
                    continue  # implied by the groups file; keeps members.tsv proportional to the hits
                member_rows.append({"view": view, "family": family, "aln_column": col + 1, "annotation": aid,
                                    "sequence_id": sid, "group": groups[sid], "state": st[0], "interval": st[1],
                                    "target_position": st[2], "residue": st[3]})
        for r, q in zip(block, bh([r["p"] for r in block])):
            r["q"] = q
            r["characteristic"] = bool(q < args.max_q and r["diff"] is not None and abs(r["diff"]) >= args.min_diff
                                       and r["n_domain"] >= args.min_n)
        unit_rows.extend(block)
    return unit_rows, member_rows


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt(v):
    if v is None:
        return ""
    if isinstance(v, float):
        return f"{v:.6g}"
    return str(v)


def write_tsv(path, rows, fields):
    with open(path, "w", encoding="utf-8", newline="") as f:
        f.write("\t".join(fields) + "\n")
        for r in rows:
            f.write("\t".join(fmt(r.get(k)) for k in fields) + "\n")


def main(argv=None):
    args = parse_arguments(argv)
    if os.path.exists(args.output_dir):
        sys.exit(f"group_site_profile: {args.output_dir} exists; give a new folder")
    groups = read_groups(args.groups)
    families = sorted(d for d in os.listdir(args.kra_out)
                      if os.path.isfile(os.path.join(args.kra_out, d, f"{d}_hmmalign.sth")))
    if not families:
        sys.exit(f"group_site_profile: no <PF>/<PF>_hmmalign.sth under {args.kra_out}")
    all_units, all_members, fam_domain, fam_display = [], [], {}, {}
    for fam in families:
        units, rf = profile_family(args.kra_out, fam, os.path.join(args.kra_out, fam, f"{fam}_hmmalign.sth"), groups)
        rows, _ = read_stockholm(os.path.join(args.kra_out, fam, f"{fam}_hmmalign.sth"))
        fam_domain[fam] = {s for s, _ in rows}
        by_group = defaultdict(list)
        for (sid, _), row in rows.items():
            by_group[groups[sid]].append(row)
        fam_display[fam] = {"model_length": sum(1 for x in match_states(rf) if x),
                            "consensus": consensus(list(rows.values()), rf),
                            "group_consensus": {g: consensus(by_group[g], rf) for g in sorted(by_group)},
                            "members_with_domain": {g: len({s for (s, _) in rows if groups[s] == g}) for g in sorted(by_group)}}
        if not units:
            continue
        u, m = build_rows(fam, units, rf, groups, args)
        all_units.extend(u)
        all_members.extend(m)

    os.makedirs(args.output_dir)
    unit_fields = ["view", "family", "aln_column", "match_state", "annotation", "type", "annot_residue",
                   "annot_residues_seen", "group", "n", "n_domain", *STATES, "frac_match", "residues", "bg_n_domain",
                   "bg_match", "bg_frac_match", "bg_residues", "diff", "p", "q", "characteristic", "unit_id", "evidence"]
    member_fields = ["view", "family", "aln_column", "annotation", "sequence_id", "group", "state", "interval",
                     "target_position", "residue"]
    write_tsv(os.path.join(args.output_dir, "units.tsv"), all_units, unit_fields)
    write_tsv(os.path.join(args.output_dir, "members.tsv"), all_members, member_fields)
    sizes = Counter(groups.values())
    summary = []
    for g in sorted(sizes):
        row = {"group": g, "n": sizes[g]}
        for fam in families:
            row[fam] = sum(1 for s in fam_domain[fam] if groups.get(s) == g)
        summary.append(row)
    write_tsv(os.path.join(args.output_dir, "group_summary.tsv"), summary, ["group", "n", *families])

    by_unit = defaultdict(lambda: {"groups": {}})
    for r in all_units:
        k = (r["view"], r["family"], r["aln_column"], r["annotation"])
        u = by_unit[k]
        u.update({k2: r[k2] for k2 in ("unit_id", "view", "family", "aln_column", "match_state", "annotation", "type",
                                       "annot_residue", "annot_residues_seen")})
        u["evidence"] = r["evidence_map"]
        u["groups"][r["group"]] = {k2: r[k2] for k2 in ("n", "n_domain", *STATES, "frac_match", "residues",
                                                       "bg_frac_match", "diff", "p", "q", "characteristic")}
    members_json = defaultdict(dict)
    for r in all_members:
        k = (r["view"], r["family"], r["aln_column"], r["annotation"])
        members_json[k][r["sequence_id"]] = [r["state"], r["interval"], r["target_position"], r["residue"]]
    profile = {
        "schema_version": SCHEMA_VERSION,
        "label": args.label,
        "inputs": {"kra_out": os.path.abspath(args.kra_out), "groups_md5": md5(args.groups)},
        "parameters": {"min_n": args.min_n, "min_diff": args.min_diff, "max_q": args.max_q},
        "states": list(STATES),
        "member_fields": ["state", "interval", "target_position", "residue"],
        "group_sizes": dict(sorted(sizes.items())),
        "families": fam_display,
        "member_view": "sequences/<sequence_id with '|' replaced by '-'>/<family>_ranges.json; interval is its interval key, target_position its position",
        "units": [{**u, "members": members_json[k]} for k, u in by_unit.items()],
    }
    with open(os.path.join(args.output_dir, "profile.json"), "w", encoding="utf-8") as f:
        json.dump(profile, f)
    flagged = sum(1 for r in all_units if r["characteristic"])
    print(f"group_site_profile: {len(families)} families, {len(by_unit)} unit-views, {len(all_units)} unit-group rows, "
          f"{flagged} flagged characteristic -> {args.output_dir}")


if __name__ == "__main__":
    main()
