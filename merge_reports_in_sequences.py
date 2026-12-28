"""
merge_reports_in_sequences.py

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

This script merges multiple domain-specific PF*_report.json files for a sequence
into a single aggregated_report.json file. It is designed to run after transfer_annotations.py.

The main function:
merge_sequences - combines a sequence's domain reports into a single JSON with structure:
report[sequence][domain] = {<pair's data>} and stores as aggregated_report.json in the sequence directory.

Required command-line arguments:
- sequence: Sequence identifier for scoped logging
- sequence-dir: Path to the sequence directory containing PF*_report.json files
"""

import os
import sys
import argparse
import logging
import json
from typing import Callable
from utils import get_logger, get_multi_logger, json_layout

def parse_arguments():
    """
    Parse command-line arguments for merging a sequence's
    PF*_report.json files into a single JSON, with structure:
    report[sequence][domain] = {<pair's data>}
    and stores in the sequence directory.

    Returns:
        argparse.Namespace: Parsed command-line arguments.
    """

    parser = argparse.ArgumentParser(description=
    "Merges a sequence's PF*_report.json files into a single JSON, with structure: \
    report[sequence][domain] = {<pair's data>} in the sequence directory.")
    parser.add_argument("-s", "--sequence", help="Sequence identifier for scoped logging", required=True, type=str)
    parser.add_argument("-sd", "--sequence-dir", help="Sequence directory within output dir", required=True, type=str)
    parser.add_argument("--readable-json", action="store_true", required=False,
                        help="Write aggregated_report.json indented by 4 spaces, as before this option, instead of compact JSON (no whitespace, about a quarter of the size). The data is the same either way.")
    parser.add_argument("--debug", action="store_true", required=False,
                        help="Write the detailed DEBUG log (every annotation, alignment window and intermediate value; very large on big families). By default the log is INFO: what each step did, its counts, warnings and errors")
    parser.add_argument("-l", "--log", help="Log path", required=False, type=str, default="logs/merge_sequences.log")
    return parser.parse_args()

class MergeError(Exception):
    """A sequence's reports cannot be merged; the step must not produce a partial aggregated report."""


def merge_sequences(sequence_dir: str, multi_logger: Callable, logger: logging.Logger,
                    readable_json: bool = False) -> str:
    """Merges a sequence's PF*_report.json files into a single aggregated_report JSON, with structure:
    report[sequence][domain] = {<pair's data>} in the sequence directory.
    Returns the path to aggregated_report.json. Compact JSON by default; readable_json indents by 4 spaces, as
    before the option (utils.json_layout).

    Outcomes: the reports merged (a sequence without reports gets an empty report: it had no domain hits);
    otherwise MergeError, never a partial report: a report that cannot be read, an aggregated_report.json
    already present (it would match *_report.json and be merged into itself; this step runs once, after
    transfer_annotations.py) or a failure to write."""

    aggregated_report_path = os.path.join(sequence_dir, "aggregated_report.json")

    if os.path.exists(aggregated_report_path):
        raise MergeError(f"{aggregated_report_path} already exists; this step runs once, after "
                         "transfer_annotations.py (remove it to run again)")

    aggregated_report = {}

    for file in sorted(os.listdir(sequence_dir)):
        if file.endswith("_report.json"):
            report_path = os.path.join(sequence_dir, file)
            try:
                with open(report_path, 'r', encoding='utf-8') as report_file:
                    sequence_report = json.load(report_file)
                sequence_name = sequence_report["sequence_id"]
                domain_data = sequence_report["domain"]
            except (OSError, ValueError, KeyError, TypeError) as e:
                raise MergeError(f"cannot read {report_path}: {type(e).__name__}: {e}") from e
            aggregated_report.setdefault(sequence_name, {})
            aggregated_report[sequence_name].update(domain_data)

    try:
        with open(aggregated_report_path, "w", encoding="utf-8") as aggregated_report_file:
            json.dump(aggregated_report, aggregated_report_file, **json_layout(readable_json, 4))
    except OSError as e:
        raise MergeError(f"cannot write {aggregated_report_path}: {e}") from e
    logger.info("Successfully wrote aggregated report for sequence to %s", aggregated_report_path)

    return aggregated_report_path

def main():
    """Main function, initializes this script"""
    args = parse_arguments()
    sequence_dir = args.sequence_dir
    main_logger, _ = get_logger(args.log, scope="main", debug=getattr(args, "debug", False))
    sequence_logger, _ = get_logger(args.log, scope="sequence", identifier=args.sequence, debug=getattr(args, "debug", False))
    log_to_both = get_multi_logger([main_logger, sequence_logger])

    log_to_both("info", "MERGE_SEQUENCES --- Running merge_sequences with arguments: %s", args)
    try:
        merge_sequences(sequence_dir, log_to_both, sequence_logger, getattr(args, "readable_json", False))
    except Exception as e:  # any failure is this sequence's error outcome: exit 1, with the reason
        log_to_both("error", "MERGE_SEQUENCES --- %s: %s", args.sequence, e)
        print(f"merge_reports_in_sequences: {e}", file=sys.stderr)  # the reason the step reports for this sequence
        sys.exit(1)

if __name__ == '__main__':
    main()
