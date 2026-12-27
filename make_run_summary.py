"""
make_run_summary.py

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

Joins every sequence folder's view_summary.json (written by make_view_jsons.py) into one run_summary.json, so that a
whole run can be counted and searched without reading its view files:

    {"summary_version": 1, "proteins": {"<sequence folder>": <its view_summary.json without summary_version>}}

Folders are keyed and sorted by name. A folder without a view_summary.json, or with another summary version, stops
the join with every such folder named, and nothing is written. The file is compact JSON (one line).

    make_run_summary.py --sequences-dir DIR --output FILE    (every directory of DIR is a sequence folder)

executor.py calls write_run_summary with its own list of sequence folders.
"""

import argparse
import json
import os
import sys

from make_view_jsons import SUMMARY_VERSION, VIEW_SUMMARY


def build_run_summary(root: str, folders: list) -> dict:
    """The run summary of the given sequence folders under root; ValueError naming any folder whose
    view_summary.json is missing or of another version."""
    proteins, missing, other_version = {}, [], []
    for folder in sorted(folders):
        path = os.path.join(root, folder, VIEW_SUMMARY)
        if not os.path.isfile(path):
            missing.append(folder)
            continue
        with open(path, encoding="utf-8") as f:
            summary = json.load(f)
        version = summary.get("summary_version")
        if version != SUMMARY_VERSION:
            other_version.append(f"{folder} (summary_version {version})")
            continue
        proteins[folder] = {key: value for key, value in summary.items() if key != "summary_version"}
    problems = []
    if missing:
        problems.append(f"{len(missing)} sequence folder(s) without {VIEW_SUMMARY}: {', '.join(missing)}")
    if other_version:
        problems.append(f"{len(other_version)} sequence folder(s) not at summary_version {SUMMARY_VERSION}: "
                        f"{', '.join(other_version)}")
    if problems:
        raise ValueError("; ".join(problems))
    return {"summary_version": SUMMARY_VERSION, "proteins": proteins}


def write_run_summary(root: str, folders: list, output_path: str) -> None:
    """Writes the run summary of the given sequence folders to output_path, as compact JSON."""
    run_summary = build_run_summary(root, folders)
    with open(output_path, "w", encoding="utf-8") as f:
        json.dump(run_summary, f, separators=(",", ":"))


def main():
    parser = argparse.ArgumentParser(description="Join every sequence folder's view_summary.json into run_summary.json")
    parser.add_argument("--sequences-dir", required=True, help="Folder whose directories are the sequence folders")
    parser.add_argument("--output", required=True, help="Path of the run_summary.json to write")
    args = parser.parse_args()
    try:
        folders = [name for name in os.listdir(args.sequences_dir)
                   if os.path.isdir(os.path.join(args.sequences_dir, name))]
        write_run_summary(args.sequences_dir, folders, args.output)
    except (OSError, ValueError) as e:  # ValueError includes a view_summary.json that is not valid JSON
        print(f"make_run_summary: {e}", file=sys.stderr)
        sys.exit(1)


if __name__ == "__main__":
    main()
