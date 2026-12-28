"""
reindent_outputs.py

Copyright 2025 Eduardo Horta Santos <GitHub: Eduardo-HortaS>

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

Writes a readable copy of a finished KRA run: the same files, with the per-target reports (PF*_report.json) and
aggregated reports indented by 4 spaces and the range views (PF*_ranges.json) by 2, as KRA writes them with
--readable-json. Each view_summary.json then records the new views' sizes, and run_summary.json is joined again from
them. The data is unchanged, and the run that is read is never changed.

Works on both layouts: Nextflow's (OUT/sequences/<sequence>/) and executor.py's (OUT/<sequence>/, the sequence
folders being those executor.py makes views for). A run without the summary files (from before them) only has its
JSON re-indented.

    reindent_outputs.py OUT NEW_OUT     (NEW_OUT must not exist; exit 1 with the reason on any error)
"""

import argparse
import json
import os
import shutil
import sys

from make_run_summary import write_run_summary
from make_view_jsons import VIEW_SUMMARY, write_view_summary
from utils import json_layout

REPORT_INDENT = 4  # PF*_report.json and aggregated_report.json, as transfer_annotations.py and
                   # merge_reports_in_sequences.py write them with --readable-json
VIEW_INDENT = 2    # PF*_ranges.json, as make_view_jsons.py writes them with --readable-json


def sequence_folders(out: str) -> tuple:
    """(root of the sequence folders, their names) in either layout"""
    nextflow_root = os.path.join(out, "sequences")
    if os.path.isdir(nextflow_root):
        return nextflow_root, sorted(name for name in os.listdir(nextflow_root)
                                     if os.path.isdir(os.path.join(nextflow_root, name)))
    return out, sorted(name for name in os.listdir(out)
                       if os.path.isdir(os.path.join(out, name)) and not name.startswith("PF")
                       and name not in ("batches", "pipeline_info"))


def _rewrite(path: str, indent: int) -> None:
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, **json_layout(True, indent))


def reindent_run(out: str, new_out: str) -> None:
    """Copies the run at out to new_out (which must not exist, nor lie inside out) and re-indents the copy."""
    if not os.path.isdir(out):
        raise FileNotFoundError(f"no run folder {out}")
    if os.path.lexists(new_out):
        raise FileExistsError(f"{new_out} exists")
    real_out, real_new = os.path.realpath(out), os.path.realpath(new_out)
    if real_new == real_out or real_new.startswith(real_out + os.sep):
        raise ValueError(f"{new_out} lies inside {out}")
    shutil.copytree(out, new_out, symlinks=True)

    root, folders = sequence_folders(new_out)
    for folder in folders:
        folder_path = os.path.join(root, folder)
        for name in sorted(os.listdir(folder_path)):
            path = os.path.join(folder_path, name)
            if name.endswith("_report.json"):  # PF*_report.json and aggregated_report.json
                _rewrite(path, REPORT_INDENT)
            elif name.endswith("_ranges.json"):
                _rewrite(path, VIEW_INDENT)
        summary_path = os.path.join(folder_path, VIEW_SUMMARY)
        if os.path.isfile(summary_path):
            with open(summary_path, encoding="utf-8") as f:
                summary = json.load(f)
            for family, entry in summary.get("families", {}).items():
                entry["view_bytes"] = os.path.getsize(os.path.join(folder_path, f"{family}_ranges.json"))
            summary["view_bytes"] = sum(entry["view_bytes"] for entry in summary.get("families", {}).values())
            write_view_summary(folder_path, summary)
    run_summary = os.path.join(new_out, "run_summary.json")
    if os.path.isfile(run_summary):
        write_run_summary(root, folders, run_summary)


def main():
    parser = argparse.ArgumentParser(description="Write a readable copy of a finished KRA run (indented JSON)")
    parser.add_argument("out", help="The run's output folder (read, never changed)")
    parser.add_argument("new_out", help="Where to write the copy (must not exist)")
    args = parser.parse_args()
    try:
        reindent_run(args.out, args.new_out)
    except (OSError, ValueError, KeyError) as e:  # ValueError includes a file that is not valid JSON
        print(f"reindent_outputs: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
