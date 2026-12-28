"""
make_view_jsons.py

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

This script transforms position-based annotation data into range-based JSON structures
formatted for visualization in Nightingale components.

The script:
1. Reads aggregated_report.json files containing position-specific annotations
2. Converts individual position annotations into continuous ranges
3. Aggregates annotation data (including residues, counts, and metadata) for each range
4. Organizes outputs by domain and range coordinates
5. Writes domain-specific JSON files compatible with Nightingale visualization

Functions:
1. process_sequence_report: Reads per-sequence report JSONs and processes annotations
2. transform_to_ranges: Converts position-based annotations to range-based format
3. aggregate_range_positions: Combines annotation data for continuous ranges
4. write_range_views: Outputs domain-specific JSONs for Nightingale visualization
5. summarise_views: Counts what the views hold, for view_summary.json

Input: aggregated_report.json containing position-based annotation data
Output: Domain-specific *_ranges.json files for Nightingale visualization, and view_summary.json with their counts
(make_run_summary.py joins every sequence's into the run's run_summary.json)

View format 2 ("view_version": 2 at the top of each *_ranges.json): a range entry keeps every value per position,
{position: value}: hit, counts and residues as before, and now also the representatives (rep_primary_accession,
rep_mnemo_name), their identities, the seed/non-seed/unknown misses and the paired-position flags, which the earlier,
unversioned format kept from the last position of the range only. essentials.type and essentials.description, the
same at every position of a range, stay single values; GO stays {position: {donor: block}}.
"""


import os
import sys
import json
import logging
import argparse
from collections import defaultdict
from typing import Tuple, Dict, Callable
from utils import convert_lists_to_original_types, convert_sets_and_tuples_to_lists, convert_defaultdict_to_dict, get_logger, get_multi_logger, json_layout

# view_summary.json and run_summary.json format version: raise it when their keys or meaning change
SUMMARY_VERSION = 1
VIEW_SUMMARY = "view_summary.json"
# *_ranges.json format version, written as "view_version" at the top of each view: raise it when their keys or meaning
# change. 2: every value of a range entry per position (see above); the views before it carried no version
VIEW_VERSION = 2
# Kept per position by track_position_data, called on the dict that holds them
TRACKED_KEYS = ("count", "annot_residue", "target_residue", "best_identity")
# essentials keys written once per range entry: the same at every position of a range
SINGLE_VALUE_KEYS = ("type", "description")

def parse_arguments():
    """Parse command line arguments."""
    parser = argparse.ArgumentParser(description="Transform position-based annotations into range-based views")
    parser.add_argument("-sD", "--sequence-dir", help="Path to sequence directory with report.jsons", required=True)
    parser.add_argument("-s", "--sequence", help="Sequence to process", required=True)
    parser.add_argument("--readable-json", action="store_true", required=False,
                        help="Write the range views indented by 2 spaces, as before this option, instead of compact JSON (no whitespace, about a third of the size). The data is the same either way.")
    parser.add_argument("--debug", action="store_true", required=False,
                        help="Write the detailed DEBUG log (every annotation, alignment window and intermediate value; very large on big families). By default the log is INFO: what each step did, its counts, warnings and errors")
    parser.add_argument("-l", "--log", help="Log file path", default="logs/make_views_jsons.log")
    return parser.parse_args()

def track_position_data(target: Dict, key: str, pos_str: str, value: Dict, track_key: str) -> None:
    """Helper to track per-position data for counts and residues."""
    if track_key not in target[key]:
        target[key][track_key] = {}
    target[key][track_key][pos_str] = value[track_key]

def merge_nested_data(source: Dict, target: Dict, pos_str: str, parent: str = None) -> None:
    """Recursively merge one position's annotation entry (source) into its range entry (target), keeping each value
    per position: {position: value} (view format 2). essentials.type and essentials.description are written as they
    are; GO as {position: {donor: block}}. parent: the key source sits under (None for the entry itself)."""
    if "hit" in source:
        if "hit" not in target:
            target["hit"] = {}
        target["hit"][pos_str] = source["hit"]

    for key, value in source.items():
        if key == "identity" and isinstance(value, dict):
            # Every supporting donor's identity (transfer_annotations.py --identity-detail full) stays in the
            # per-family report only; essentials.best_identity is kept per position below, like count
            continue
        if isinstance(value, dict):
            if key not in target:
                target[key] = defaultdict(dict)

            # Track position-specific count, residue and identity data
            for track_key in TRACKED_KEYS:
                if track_key in value:
                    track_position_data(target, key, pos_str, value, track_key)

            if key == "GO":
                if pos_str not in target["GO"]:
                    target["GO"][pos_str] = {}
                target["GO"][pos_str].update(value)
                continue

            # Recurse for nested structures
            merge_nested_data(value, target[key], pos_str, key)
        elif key in TRACKED_KEYS or key in ("hit", "GO"):
            continue  # kept per position above (hit, tracked keys) or never a single value (GO)
        elif parent == "essentials" and key in SINGLE_VALUE_KEYS:
            target[key] = value
        else:
            # Every other value per position: representatives, identities, misses, paired-position flags
            if key not in target:
                target[key] = {}
            target[key][pos_str] = value

def aggregate_range_positions(interval_dict: Dict, range_id: str, range_tuple: Tuple[int, int],
                          data_type: str) -> Dict:
    """Aggregate position data and metadata for a range."""
    start, end = range_tuple
    aggregated = defaultdict(lambda: defaultdict(dict))

    # Process positions
    if data_type == "annotations":
        for pos in range(start, end + 1):
            pos_str = str(pos)
            if pos_str not in interval_dict["annotations"]["positions"]:
                continue
            pos_data = interval_dict["annotations"]["positions"][pos_str]
            if range_id not in pos_data:
                continue
            merge_nested_data(pos_data[range_id], aggregated, pos_str)

    elif data_type == "conservations":
        for pos in range(start, end + 1):
            pos_str = str(pos)
            if pos_str in interval_dict["conservations"]["positions"]:
                cons_pos_data = interval_dict["conservations"]["positions"][pos_str]
                # Track per-position conservation, hit and residue data
                if "conservation" not in aggregated:
                    aggregated["conservation"] = {}
                if "hit" not in aggregated:
                    aggregated["hit"] = {}
                if "cons_residue" not in aggregated:
                    aggregated["cons_residue"] = {}
                if "target_residue" not in aggregated:
                    aggregated["target_residue"] = {}

                aggregated["conservation"][pos_str] = cons_pos_data["conservation"]
                aggregated["hit"][pos_str] = cons_pos_data["hit"]
                aggregated["cons_residue"][pos_str] = cons_pos_data["cons_residue"]
                aggregated["target_residue"][pos_str] = cons_pos_data["target_residue"]

    return dict(aggregated)

def transform_to_ranges(interval_dict: Dict, multi_logger: Callable) -> Dict:
    """Transform position-based data to range-based format."""
    range_based = {
        "data": {},
        "indices": {}
    }

    if not interval_dict:
        return {}

    # Let's identify out annotation/conversation range_id values:
    # those that aren't standard structural keys
    structural_keys = {"annotations", "conservations", "annotation_ranges",
    "conservation_ranges", "position_conversion"}

    # Place annotation types and conserved_positions (range_id's) in the data section
    for key in interval_dict:
        if key not in structural_keys:
            range_based["data"][key] = interval_dict[key]

    # Process annotations and conservations
    for data_type, ranges_field in [
        ("annotations", "annotation_ranges"),
        ("conservations", "conservation_ranges")
    ]:
        ranges_dict = interval_dict.get(ranges_field, {})

        # Initialize data section to be filled in the iteration over ranges_dict
        if data_type not in range_based["data"]:
            range_based["data"][data_type] = {}

        # Place indices per data_type in the indices section
        if data_type in interval_dict and "indices" in interval_dict[data_type]:
            if data_type not in range_based["indices"]:
                range_based["indices"][data_type] = {}
            range_based["indices"][data_type] = interval_dict[data_type]["indices"]

            # Seed-only view: annotations supported by a seed donor, as a hit or as a miss
            if data_type == "annotations":
                seed_matches = {}
                seed_misses = {}
                positions_dict = interval_dict["annotations"].get("positions", {})
                if isinstance(positions_dict, dict):
                    for pos_str, pos_entries in positions_dict.items():
                        if not isinstance(pos_entries, dict):
                            continue
                        for anno_id, entry_data in pos_entries.items():
                            if not isinstance(entry_data, dict):
                                continue
                            prov = entry_data.get("provenance")
                            if not isinstance(prov, dict):
                                continue
                            seed_prov = prov.get("seed")
                            if not isinstance(seed_prov, dict):
                                continue
                            if seed_prov.get("hit") is True:
                                seed_matches.setdefault(pos_str, set()).add(anno_id)
                            elif seed_prov.get("miss") is True:
                                seed_misses.setdefault(pos_str, set()).add(anno_id)
                range_based["indices"]["annotations_seed"] = {
                    "matches": seed_matches,
                    "misses": seed_misses,
                }

        # Process ranges
        for range_id, ranges_data in ranges_dict.items():
            ranges_list = ranges_data.get("ranges", [])

            if not isinstance(ranges_list, list):
                multi_logger(
                    "warning", "MAKE_VIEW - TRANSFORM_2_RANGES - %s invalid format for %s",
                    ranges_field, range_id
                )
                continue

            try:
                # Process each range in the ranges list
                for start, end in ranges_list:
                    range_key = f"{start}-{end}"

                    # Get both position data and metadata
                    position_data = aggregate_range_positions(
                        interval_dict, range_id, (start, end), data_type
                    )

                    # Store position data under data.annotations/conservations.range_id.range_key
                    if range_id not in range_based["data"][data_type]:
                        range_based["data"][data_type][range_id] = {}

                    range_based["data"][data_type][range_id][range_key] = position_data

            except (TypeError, ValueError) as e:
                multi_logger(
                    "warning", "MAKE_VIEW - TRANSFORM_2_RANGES - Range processing error for %s: %s",
                    range_id, e
                )
                continue

    return range_based

def process_sequence_report(report_path: str, sequence_id: str, logger: logging.Logger, multi_logger: Callable) -> Dict:
    """Process the aggregated report file for a specific sequence.

    Args:
        report_path: Path to aggregated_report.json
        sequence_id: ID of sequence to process from aggregated report
        logger: Logger instance
        multi_logger: Multi-logger callable
    """
    logger.info("MAKE_VIEW - PROC_SEQ_REP - Starting to process report: %s", report_path)

    try:
        with open(report_path, 'r', encoding='utf-8') as f:
            # Convert lists to original types for processing
            data = convert_lists_to_original_types(json.load(f))
    except (FileNotFoundError, IOError) as e:
        multi_logger("error", "MAKE_VIEW - PROC_SEQ_REP - Failed to open report file %s: %s", report_path, e)
        raise

    if not data:
        multi_logger("warning", "MAKE_VIEW - PROC_SEQ_REP - Empty report for sequence %s - no domains were found", sequence_id)
        return None

    if sequence_id not in data:
        # The ID may come from a directory name, where '|' became '-'; headers that contain dashes
        # cannot be recovered from it, so the header is found by comparing that form instead.
        matches = [key for key in data if key.replace("|", "-") == sequence_id.replace("|", "-")]
        if len(matches) != 1:
            multi_logger("error", "MAKE_VIEW - PROC_SEQ_REP - Sequence %s not found in report", sequence_id)
            raise ValueError(f"Sequence {sequence_id} not found in aggregated report")
        sequence_id = matches[0]

    transformed = {
        "sequence_id": sequence_id,
        "domain": {}
    }

    sequence_data = data[sequence_id]
    for domain_id, domain_data in sequence_data.items():
        transformed["domain"][domain_id] = {}

        for interval_key, interval_data in domain_data.get("hit_intervals", {}).items():
            transformed["domain"][domain_id][interval_key] = transform_to_ranges(interval_data, multi_logger)
            logger.info(
                "MAKE_VIEW - PROC_SEQ_REP - Processed %s - %s - %s",
                sequence_id, domain_id, interval_key
            )
            # The full view (the content of the range file written next) only in the DEBUG log
            if logger.isEnabledFor(logging.DEBUG):
                transformed_data = transformed["domain"][domain_id][interval_key]
                transformed_data_to_list = convert_sets_and_tuples_to_lists(transformed_data)
                # Convert defaultdict to dict for logging
                transformed_data_dict = convert_defaultdict_to_dict(transformed_data_to_list)
                # Log the transformed data as a JSON-formatted string
                logger.debug(
                    "MAKE_VIEW - PROC_SEQ_REP - Transformed data: %s",
                    json.dumps(transformed_data_dict, indent=2)
                )

    return transformed

def write_range_views(transformed_data: Dict, sequence_dir: str, clean_sequence_id: str, logger: logging.Logger, multi_logger: Callable,
                      readable_json: bool = False) -> Dict:
    """Write range-based views to files, each starting with "view_version" (VIEW_VERSION); returns {domain_id: (the
    view as written, its size in bytes)}. Compact JSON by default; readable_json indents by 2 spaces, as before the
    option (utils.json_layout)."""

    written = {}
    try:
        logger.info("MAKE VIEW - Writing range views for sequence %s", clean_sequence_id)
        for domain_id in transformed_data["domain"]:
            domain_data = {
                "view_version": VIEW_VERSION,
                "sequence_id": transformed_data["sequence_id"],
                "domain": {
                    domain_id: transformed_data["domain"][domain_id]
                }
            }
            output_path = os.path.join(sequence_dir, f"{domain_id}_ranges.json")
            logger.debug("MAKE VIEW - Writing data to: %s", output_path)
            cleaned_domain_data = convert_sets_and_tuples_to_lists(domain_data)
            with open(output_path, 'w', encoding='utf-8') as f:
                json.dump(cleaned_domain_data, f, **json_layout(readable_json, 2))
            written[domain_id] = (cleaned_domain_data, os.path.getsize(output_path))
            logger.info("MAKE VIEW - Successfully wrote range view for %s - %s", clean_sequence_id, domain_id)

    except (PermissionError, OSError) as e:
        multi_logger("error", "MAKE VIEW - Failed to write range view for %s: %s", clean_sequence_id, e)
        raise
    return written

def _annotation_type(key: str, entry: Dict) -> str:
    """An annotation's type: essentials.type, else its key before " | " (as the viewer reads it)."""
    essentials = entry.get("essentials") if isinstance(entry, dict) else None
    if isinstance(essentials, dict) and isinstance(essentials.get("type"), str):
        return essentials["type"]
    return key.split(" | ", 1)[0]

def summarise_views(sequence_id, views: Dict) -> Dict:
    """Counts of a protein's views, as written to view_summary.json.

    views: {domain_id: (the view as written, its size in bytes)}; sequence_id None for a protein without views.
    - types: per annotation type, its range entries and its marks, one per (type, position) over the whole protein
      as the viewer draws them with no identity filter: "all" when every range entry of the type holding the
      position has hit true there, "none" when none has, "some" otherwise;
    - families: per Pfam family, its view's size and per hit interval the span, the closest donor's identity (None
      without donor_identity or without a compared donor), range entries per type and the conserved positions
      stored (fraction >= 0.8) with how many of them the target matches.
    Types, families and range types are sorted by name, hits by start then key.
    """
    marks = defaultdict(dict)  # type -> position -> [range entries, matching ones]
    ranges_by_type = defaultdict(int)
    families = {}
    for domain_id in sorted(views):
        view, view_bytes = views[domain_id]
        hits = []
        for interval_key, interval in view["domain"][domain_id].items():
            data = interval["data"]
            hit_ranges = defaultdict(int)
            for key, by_range in (data.get("annotations") or {}).items():
                for entry in by_range.values():
                    annotation_type = _annotation_type(key, entry)
                    hit_ranges[annotation_type] += 1
                    ranges_by_type[annotation_type] += 1
                    for pos_str, hit in (entry.get("hit") or {}).items():
                        mark = marks[annotation_type].setdefault(int(pos_str), [0, 0])
                        mark[0] += 1
                        if hit is True:
                            mark[1] += 1
            conserved = matched = 0
            for by_range in (data.get("conservations") or {}).values():
                for range_data in by_range.values():
                    range_hits = range_data.get("hit") or {}
                    for pos_str in range_data.get("conservation") or {}:
                        conserved += 1
                        if range_hits.get(pos_str) is True:
                            matched += 1
            closest = (data.get("donor_identity") or {}).get("closest")
            hits.append((data["hit_start"], interval_key, {
                "start": data["hit_start"],
                "end": data["hit_end"],
                "closest_identity": closest.get("identity") if isinstance(closest, dict) else None,
                "ranges": dict(sorted(hit_ranges.items())),
                "conserved": {"positions": conserved, "matched": matched},
            }))
        hits.sort(key=lambda hit: (hit[0], hit[1]))
        families[domain_id] = {"view_bytes": view_bytes, "hits": {key: hit for _, key, hit in hits}}

    types = {}
    for annotation_type in sorted(marks):
        positions = {"all": 0, "some": 0, "none": 0}
        for annotations, matching in marks[annotation_type].values():
            if matching == annotations:
                positions["all"] += 1
            elif matching == 0:
                positions["none"] += 1
            else:
                positions["some"] += 1
        types[annotation_type] = {"ranges": ranges_by_type[annotation_type], "positions": positions}
    return {
        "summary_version": SUMMARY_VERSION,
        "sequence_id": sequence_id,
        "view_bytes": sum(view_bytes for _, view_bytes in views.values()),
        "types": types,
        "families": families,
    }

def write_view_summary(sequence_dir: str, summary: Dict) -> None:
    """Writes the summary to <sequence_dir>/view_summary.json."""
    with open(os.path.join(sequence_dir, VIEW_SUMMARY), 'w', encoding='utf-8') as f:
        json.dump(summary, f, indent=2)

def main():
    """Main execution function."""
    args = parse_arguments()
    main_logger, _ = get_logger(args.log, scope="main", debug=getattr(args, "debug", False))
    clean_sequence_id = args.sequence
    sequence_id = clean_sequence_id.replace("-", "|")
    sequence_logger, _ = get_logger(args.log, scope="sequence", identifier=clean_sequence_id, debug=getattr(args, "debug", False))
    sequence_dir = args.sequence_dir
    sequence_logger.info("MAKE VIEW - Will process aggregated_report.json in %s", sequence_dir)

    log_to_both = get_multi_logger([main_logger, sequence_logger])

    aggregated_report = os.path.join(sequence_dir, "aggregated_report.json")
    if not os.path.exists(aggregated_report):
        log_to_both("error", "MAKE VIEW - No aggregated_report.json found at %s", aggregated_report)
        print(f"make_view_jsons: no aggregated_report.json at {aggregated_report}", file=sys.stderr)
        sys.exit(1)

    try:
        transformed_data = process_sequence_report(
            aggregated_report,
            sequence_id,
            sequence_logger,
            log_to_both
        )

        if transformed_data is None:
            log_to_both("info", "MAKE_VIEW - No domains were found for sequence %s - skipping view generation", clean_sequence_id)
            # Its summary still says so: the run summary lists every sequence folder
            write_view_summary(sequence_dir, summarise_views(None, {}))
            sys.exit(0)  # Exit cleanly, this is not an error case

        written = write_range_views(transformed_data, sequence_dir, clean_sequence_id, sequence_logger, log_to_both,
                                    getattr(args, "readable_json", False))
        write_view_summary(sequence_dir, summarise_views(transformed_data["sequence_id"], written))

    except Exception as e:  # any failure is this sequence's error outcome (e.g. the sequence missing from its own
        # report raised ValueError and escaped as a traceback): exit 1, with the reason
        log_to_both("error", "Error processing aggregated report: %s", str(e))
        print(f"make_view_jsons: {type(e).__name__}: {e}", file=sys.stderr)  # the reason the step reports
        sys.exit(1)

if __name__ == '__main__':
    main()