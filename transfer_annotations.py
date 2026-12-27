"""
transfer_annotations.py

Copyright 2025 Eduardo Horta Santos <GitHub: Eduardo-HortaS>

This program is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 3 of the License, or
(at your option) any pairedr version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program; if not, write to the Free Software
Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston,
MA 02110-1301, USA.

This script contains all functions dealing directly with transferring annotations.

Intended usage:

Runs for a single domain with 3 required arguments:
paths to the domain's hmmalign result and resource and output dirs.
Optionally takes a list of desired ECO codes to filter annotations.
Execution begins by calling find_and_map_annots with 2 arguments:
a list of hmmalign result lines and the loaded annotations dict.

The function call order is as follows:
parse_arguments -> get_logger -> get_multi_logger ->
get_pfam_id_from_hmmalign_result -> get_annotation_filepath -> read_files ->

(Annotations file missing?)
YES -> annotations = {"sequence_id": {}} -> setup_for_conservations_only -> extract_target_info_from_hmmalign ->
cleanup_improve_transfer_dict -> read_conservations_and_annotations -> get_alignment_sequences ->
populate_conservation -> gather_go_terms_for_target -> populate_go_data_for_annotations -> write_reports

NO -> find_and_map_annots -> extract_target_info_from_hmmalign -> map_and_filter_annot_pos ->
validate_annotations -> iterate_aligned_sequences -> process_annotation -> make_anno_total_dict

(Anno_Total is None?)
YES -> DO NOTHING, JUST TRACK --- position effectively skipped

NO -> PROCEED CHECK PAIREABLE ANNOTATIONS

(paireable annotation?)
NO -> add_to_transfer_dict -> _add_single_annotation ->
update_position_ranges -> merge_adjacent_ranges

YES -> map_and_filter_annot_pos -> validate_paired_annotations ->
iterate_aligned_sequences -> make_anno_total_dict -> process_annotation -> add_to_transfer_dict ->
_add_single_annotation -> update_position_ranges -> merge_adjacent_ranges

ANNOTATIONS PRESENT FINAL STEPS -> cleanup_improve_transfer_dict -> read_conservations_and_annotations ->
get_alignment_sequences -> populate_conservation -> gather_go_terms_for_target
-> populate_go_data_for_annotations -> load_go_ontology -> prepare_go_set -> calculate_bma_similarity -> write_reports

"""

import os
import sys
import json
import re
import argparse
import logging
import traceback
import copy
import datetime
import functools
import time
from collections import Counter, defaultdict
from typing import Any, Dict, Optional, Generator, Tuple, Callable
from goatools.base import download_go_basic_obo
from goatools.obo_parser import GODag
from goatools.semsim.termwise.wang import SsWang
import numpy as np
import pandas as pd
from utils import (get_logger, get_multi_logger, IDENTITY_LEVELS, IDENTITY_DEFINITION, validate_min_donor_identity,
                   clean_eco_codes, DEFAULT_CHUNK_INTERVALS, validate_chunk_intervals)
# from modules.decorators import measure_time_and_memory
# from memory_profiler import profile


def parse_arguments():
    """Parse command-line arguments for transferring annotations
    per domain using its hmmalign alignment.
    Generates PF*_report.json for each domain found, in every sequence.
    Also needs paths to output and resource directories.

    Returns:
        argparse.Namespace: Parsed command-line arguments.
    """
    parser = argparse.ArgumentParser(description=
    "Generates a temporary multifasta for running hmmalign using a hits per domain JSON.")
    parser.add_argument("-iA", "--dom-align", required=True, type=str, help="Path to domain's hmmalign alignment")
    parser.add_argument("-r", "--resource-dir", required=True, type=str, help="Resource dir path")
    parser.add_argument("-d", "--domain-accession", help="Domain accession for scoped logging", required=True, type=str)
    parser.add_argument("-o", "--output-dir", required=True, type=str, help="Output dir path")
    parser.add_argument("-e", "--eco-codes", required=False, default=[], nargs="*", help="Space-separated ECO codes to filter annotations")
    parser.add_argument("-x", "--extra-donors", action="store_true",
        help="Merge <resource_dir>/<PF>/extra_donors.json into the donor set. "
             "Pair this with the same flag on prepare_fasta_per_domain.py: "
             "without their sequences in the alignment these donors are inert.")
    parser.add_argument("--identity-detail", choices=IDENTITY_LEVELS, default="summary",
        help="Donor identity in the reports. summary (default): the representatives of evidence codes, paired "
             "positions and additional keys become the most identical donor of their group and carry its 'identity'; "
             "each annotation gets essentials.best_identity, and each domain hit the closest donor of the family "
             "('donor_identity'). full: also every supporting donor's identity, by tier ('identity'). "
             "off: no identity at all, outputs as before this option existed. " + IDENTITY_DEFINITION)
    parser.add_argument("--min-donor-identity", type=str, default="0",
        help="Minimum percentage identity (0-100, default 0 = off) required for an aligned donor row to "
             "transfer annotations to a target domain hit. " + IDENTITY_DEFINITION)
    parser.add_argument("--chunk-intervals", type=str, default=str(DEFAULT_CHUNK_INTERVALS),
        help="How many domain hits (hit intervals) of the family to process at once (default "
             f"{DEFAULT_CHUNK_INTERVALS}; 0 = the whole family). Memory grows with them, and the results do not "
             "depend on it; a target's hits are never split, so a target with more forms its own group.")
    parser.add_argument("--debug", action="store_true", required=False,
                        help="Write the detailed DEBUG log (every annotation, alignment window and intermediate value; very large on big families). By default the log is INFO: what each step did, its counts, warnings and errors")
    parser.add_argument("-l", "--log", required=False, default="logs/transfer_annotations.log", type=str, help="Log path")

    args = parser.parse_args()

    try:
        args.min_donor_identity = validate_min_donor_identity(args.min_donor_identity)
    except ValueError as exc:
        parser.error(f"Invalid --min-donor-identity value '{args.min_donor_identity}': {exc}")
    try:
        args.chunk_intervals = validate_chunk_intervals(args.chunk_intervals)
    except ValueError as exc:
        parser.error(f"Invalid --chunk-intervals value '{args.chunk_intervals}': {exc}")

    # Clean eco codes - remove any quotes, brackets and commas
    if args.eco_codes:
        args.eco_codes = clean_eco_codes(args.eco_codes)

    return args

def get_pfam_id_from_hmmalign_result(hmmalign_result: str) -> str:
    """
    Extracts the Pfam ID from the hmmalign result filename.

    Args:
        hmmalign_result: Path to the hmmalign result file.

    Returns:
        str: Pfam ID extracted from the filename.
    """
    return os.path.splitext(os.path.basename(hmmalign_result))[0].split('_')[-2]

def get_annotation_filepath(resource_dir: str, pfam_id: str) -> str:
    """
    Constructs and returns the filepaths for annotations JSON based on the Pfam ID.

    Args:
        resource_dir: Resource directory path
        pfam_id: Pfam domain accession

    Returns:
        str: Filepath for the annotations JSON file
    """
    base_dir = os.path.join(resource_dir, pfam_id)
    annotations_filepath = os.path.join(base_dir, "annotations.json")
    conservations_filepath = os.path.join(base_dir, "conservations.json")
    return annotations_filepath, conservations_filepath

def read_files(hmmalign_result: str, annotations_filepath: str) -> tuple[list[str], dict]:
    """
    Reads and returns the content of the hmmalign result and annotations files,
    respectively, as lists of lines and a loaded JSON object.

    Args:
        hmmalign_result: Path to the hmmalign result file
        annotations_filepath: Path to the annotations JSON file

    Returns:
        tuple: (hmmalign_lines, annotations)
    """
    with open(hmmalign_result, 'r', encoding="utf-8") as hmmaligned_file:
        hmmalign_lines = [line.rstrip('\n') for line in hmmaligned_file]

    try:
        with open(annotations_filepath, 'r', encoding="utf-8") as annotations_file:
            annotations = json.load(annotations_file)
    except (FileNotFoundError, IOError):
        annotations = {"sequence_id": {}}

    return hmmalign_lines, annotations

def same_protein(target_name: str, entry_mnemo_name: str, entry_accession: str = None) -> bool:
    """
    Checks if a target and a donor are the same protein, so that no protein annotates itself.
    They are taken as the same if either their accessions or their names match. Accessions catch
    entries renamed between the target's and the donor's releases; names catch entries whose
    accession changed (merged entries) and targets without a UniProt header.
    Accessions are compared when the target header follows UniProt (sp|P0AAK7|NRFC_ECOLI) and the
    donor's accession is known; an isoform (sp|P0AAK7-2|NRFC_ECOLI) counts as its canonical entry.
    Names: every '|'-separated field of the target is compared with the donor's mnemonic.

    Args:
        target_name: Target name, as in the input FASTA header
        entry_mnemo_name: Donor's UniProt mnemonic
        entry_accession: Donor's UniProt accession, if known

    Returns:
        bool: True if the donor is the target itself
    """
    fields = [part.strip() for part in str(target_name).split("|")]
    if entry_accession and len(fields) == 3 and fields[1]:
        if fields[1].split("-")[0] == str(entry_accession).strip().split("-")[0]:
            return True
    mnemo = str(entry_mnemo_name).strip()
    if not mnemo:
        return False
    if str(target_name).strip() == mnemo:
        return True
    return mnemo in [part.strip() for part in str(target_name).split("|")]

# Seed members of the family being processed. transfer_annotations.py runs one family
# per invocation, so this describes that family only. None when the seed is unreadable.
_SEED_MEMBERS = None

def load_seed_members(resource_dir: str, dom_accession: str) -> Optional[set]:
    """
    Reads the mnemonics of the family's seed members from alignment.seed, the same file
    hmmalign receives in --mapali. Names are cut at '/', as the seed names its rows
    MNEMO/start-end while annotations are keyed by the bare mnemonic.

    Args:
        resource_dir: Resource directory path
        dom_accession: Pfam domain accession

    Returns:
        set: Seed member mnemonics, or None if alignment.seed cannot be read
    """
    path = os.path.join(resource_dir, dom_accession, "alignment.seed")
    names = set()
    try:
        with open(path, encoding="utf-8", errors="replace") as seed_file:
            for line in seed_file:
                line = line.rstrip("\n")
                if not line or line.startswith("//"):
                    continue
                if line.startswith("#=GS "):
                    parts = line.split()
                    if len(parts) >= 2:
                        names.add(parts[1].split("/")[0])
                    continue
                if line.startswith("#"):
                    continue
                parts = line.split()
                if parts:
                    names.add(parts[0].split("/")[0])
    except OSError:
        return None
    return names or None

def donor_tier(entry_mnemo_name: str) -> str:
    """
    Classifies a donor as 'seed' or 'non_seed', or 'unknown' if the seed could not be read.
    """
    if _SEED_MEMBERS is None:
        return "unknown"
    return "seed" if str(entry_mnemo_name).split("/")[0] in _SEED_MEMBERS else "non_seed"

def _blank_provenance() -> dict:
    return {"seed": {"hit": False, "miss": False},
            "non_seed": {"hit": False, "miss": False},
            "unknown": {"hit": False, "miss": False}}

def record_provenance(entry: dict, entry_mnemo_name: str, hit: bool) -> None:
    """
    Records on an annotation entry that a donor of this tier supported it, as a hit or
    as a miss. Called on every path, including when the contribution is discarded because
    the entry is already a hit, so the seed-only view can be rebuilt from the entry.
    """
    prov = entry.get("provenance")
    if not isinstance(prov, dict):
        prov = _blank_provenance()
        entry["provenance"] = prov
    layer = prov.setdefault(donor_tier(entry_mnemo_name), {"hit": False, "miss": False})
    layer["hit" if hit else "miss"] = True

### New Helper Functions
@functools.lru_cache(maxsize=4096)
def _aligned_row_codes(aligned_row: str) -> np.ndarray:
    """An aligned row as an array of character codes (cached: each target row is compared with every donor)."""
    return np.frombuffer(aligned_row.encode("ascii"), dtype=np.uint8)


def alignment_identity(target_row: str, donor_row: str) -> Optional[float]:
    """Identity of a donor to a target's domain hit, from their rows in the same hmmalign alignment.

    Of the target's residues in match columns (upper-case letters; insert columns are lower case or '.',
    deletions '-'), the percentage the donor has identical (the same upper-case letter) in the same column,
    rounded to 2 decimals. None when the rows differ in length or the target has no match-column residue.
    The same rule as the validation scorer (Annotation_Utilities_Setup score_set.py), so figures carry over.
    """
    if len(target_row) != len(donor_row):
        return None
    target = _aligned_row_codes(target_row)
    donor = _aligned_row_codes(donor_row)
    target_residues = (target >= 65) & (target <= 90)
    total = int(target_residues.sum())
    if total == 0:
        return None
    same = int((target_residues & (target == donor)).sum())
    return round(100.0 * same / total, 2)


@functools.lru_cache(maxsize=None)
def continuous_sequence(aligned_sequence: str) -> str:
    """The residues of an aligned sequence, upper-cased, without gap characters. Cached, since it is asked for
    once per annotation mapped onto a target and depends only on the target's aligned sequence."""
    return ''.join([char.upper() for char in aligned_sequence if char.isalpha()])

def iterate_aligned_sequences(
    source_sequence: str,
    target_sequence: str,
    source_start: int,
    target_start: int,
    source_end: int,
    target_end: int
) -> Generator[Tuple[int, Optional[int], Optional[int], str, str], None, None]:
    """
    Yields index, current positions (source_pos, target_pos), and characters (source_char, target_char).
    Positions are incremented only when the respective character is alphabetic.
    For target sequence, positions are None when encountering deletion relative to consensus ('-') or insertion gap markers ('.').

    Args:
        source_sequence: Source sequence to iterate over
        target_sequence: Target sequence to iterate over
        source_start: Start position of the source sequence (UniProt)
        target_start: Start position of the target sequence (UniProt)
        source_end: End position of the source sequence (UniProt)
        target_end: End position of the target sequence (UniProt)

    Yields:
        Tuple: (index, source_pos, target_pos, source_char, target_char)
    """
    source_pos = None
    target_pos = None
    last_valid_target_pos = None
    last_valid_source_pos = None

    for index, (source_char, target_char) in enumerate(zip(source_sequence, target_sequence)):
        # Increment counters for any letter
        # Handle conservation or annotated sequence
        if source_char.isalpha():
            source_pos = source_start if last_valid_source_pos is None else last_valid_source_pos + 1
            last_valid_source_pos = source_pos
        else: # Gap character in source, set to None
            source_pos = None

        if target_char.isalpha():
            target_pos = target_start if last_valid_target_pos is None else last_valid_target_pos + 1
            last_valid_target_pos = target_pos
        else: # Deletion ("-") or Insertion (".") gap - set None
            target_pos = None

        yield index, source_pos, target_pos, source_char, target_char

        if (source_pos is not None and source_pos == source_end) or (last_valid_target_pos is not None and last_valid_target_pos == target_end):
            break

def extract_target_info_from_hmmalign(logger: logging.Logger, multi_logger: Callable, hmmalign_lines: list) -> dict:
    """Extracts target sequence information from hmmalign lines for both annotations and conservations.

    Args:
        hmmalign_lines: List of lines from the hmmalign alignment file.
        logger: logger object to log info and debug messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level

    Returns:
        dict: Format {target_name: {target_hit_interval: [(target_hit_start, target_hit_end, target_hit_sequence),...]}}
        where target_hit_interval is "start-end"
    """
    target_info = {}
    for line in hmmalign_lines:
        if "target/" in line and not line.startswith("#"):
            logger.debug("TRANSFER_ANNOTS --- EXTRACT_TARGET_INFO --- Target Line: \n %s", line)
            try:
                parts = line.split("target/")
                target_name = parts[0].strip()
                target_relevant = parts[1].strip()
                target_parts = target_relevant.split()
                if len(target_parts) >= 2:
                    target_hit_interval = target_parts[0].split("/")[1]
                    target_hit_start = int(target_hit_interval.split("-")[0])
                    target_hit_end = int(target_hit_interval.split("-")[1])
                    target_hit_sequence = target_parts[1]
                    if target_name not in target_info:
                        target_info[target_name] = {}
                        if len(str(target_name).split("|")) != 3:
                            multi_logger(
                                "warning",
                                "TRANSFER_ANNOTS --- EXTRACT_TARGET_INFO --- Target header '%s' does not follow the 3-field UniProt 'db|accession|mnemonic' format; self-annotation guard will compare all '|'-separated fields",
                                target_name,
                            )
                    if target_hit_interval not in target_info[target_name]:
                        target_info[target_name][target_hit_interval] = []
                    target_info[target_name][target_hit_interval].append(
                        (target_hit_start, target_hit_end, target_hit_sequence)
                    )
            except(IndexError, ValueError) as e:
                multi_logger("warning", "TRANSFER_ANNOTS --- EXTRACT_TARGET_INFO --- Invalid format in line: %s. Error: %s", line, e)
                continue
    return target_info

def setup_for_conservations_only(logger: logging.Logger, multi_logger: Callable, hmmalign_lines: list, pfam_id: str) -> dict:
    """Creates transfer dictionary structure for cases where only conservation data is available.

    Args:
        logger: Logger object for logging info and debug messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        hmmalign_lines: List of lines from the hmmalign alignment file
        pfam_id: Pfam domain accession being processed

    Returns:
        dict: Transfer dict with necessary keys for conservations: sequence_id, hit_intervals,
        sequence, length, hit_start/end, annotations (stays empty later),
        conservations, position_conversion, annotation_ranges.
    """

    transfer_dict = { pfam_id: {"sequence_id": {}}}
    target_info = extract_target_info_from_hmmalign(logger, multi_logger, hmmalign_lines)

    if not target_info:
        multi_logger("error", "TRANSFER_ANNOTS --- SETUP_CONS_ONLY --- No target sequences found in hmmalign lines!")
        transfer_dict = {}
        return transfer_dict

    for target_name, target_hit_interval in target_info.items():
        if target_name not in transfer_dict[pfam_id]["sequence_id"]:
            transfer_dict[pfam_id]["sequence_id"][target_name] = {"hit_intervals": {}}

        for interval_key, target_info_list in target_hit_interval.items():
            for target_hit_start, target_hit_end, target_sequence in target_info_list:
                target_sequence_continuous = continuous_sequence(target_sequence)
                interval_dict = {
                    "sequence": target_sequence_continuous,
                    "length": len(target_sequence_continuous),
                    "hit_start": target_hit_start,
                    "hit_end": target_hit_end,
                    "annotations": {},
                    "conservations": {
                        "positions": {},
                        "indices": {"matches": set(), "misses": set()}
                    },
                    "position_conversion": {
                        "target_to_aln": {},
                        "aln_to_target": {}
                    },
                    "annotation_ranges": {},
                    "conservation_ranges": {}
                }
                transfer_dict[pfam_id]["sequence_id"][target_name]["hit_intervals"][interval_key] = interval_dict

    return transfer_dict

#@measure_time_and_memory
#@profile
def find_and_map_annots(
    logger: logging.Logger,
    multi_logger: Callable,
    hmmalign_lines: list,
    annotations: dict,
    good_eco_codes: list,
    identity_detail: str = "off",
    min_donor_identity: float = 0.0) -> dict:
    """
    -> extract_target_info_from_hmmalign() = From the hmmalign alignment lines,
    finds target lines and stores data for them in target_info,
    organized by target name and hit interval. Then, finds seed sequences in hmmalign alignment
    for which we have annotations and calls map_and_filter_annot_pos() to map positions
    by iterating on both target and seed sequences. Makes processed_annotations set
    to keep track of visited positions across calls, where relevant, and sends it to map_and_filter_annot_pos.

    Args:
        logger: Logger object for logging info and debug messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        hmmalign_lines: List of lines from the hmmalign alignment file
        annotations: Loaded annotations JSON object
        good_eco_codes: List of ECO codes to filter annotations
        identity_detail: "off" (no identity, today's outputs) or "summary"/"full": each donor row's
            identity to each target hit (alignment_identity) is passed down with its annotations
        min_donor_identity: Minimum percentage identity (0-100, 0 = off) required for an aligned donor
            row to transfer annotations to a target domain hit.

    Returns:
        dict: Transfer dictionary containing annotations for each sequence-domain pair.
    """
    min_donor_identity = validate_min_donor_identity(min_donor_identity)
    transfer_dict = {}
    processed_annotations = set()

    target_info = extract_target_info_from_hmmalign(logger, multi_logger, hmmalign_lines)

    if not target_info:
        multi_logger("error", "TRANSFER_ANNOTS --- FIND_AND_MAP --- No target sequences found in hmmalign lines!")
        return transfer_dict

    # Each annotated donor's alignment lines, split on '/', in alignment order, from one pass over the alignment
    # (scanning every line once per donor cost about 10 CPU s per target group in PF00069)
    donor_lines = {}
    for line in hmmalign_lines:
        if line.startswith("#") or 'target/' in line:
            continue
        splitted = line.split('/')
        if splitted[0] in annotations:
            donor_lines.setdefault(splitted[0], []).append(splitted)

    for entry_mnemo_name, entry_annotations in annotations.items():
        for splitted in donor_lines.get(entry_mnemo_name, ()):
            entry_accession = next((annotation.get("entry") for position, position_annotations in entry_annotations.items()
                                    if position != "0" and isinstance(position_annotations, list)
                                    for annotation in position_annotations
                                    if isinstance(annotation, dict) and annotation.get("entry")), None)
            offset_start = int(splitted[1].split('-')[0])
            offset_end = int(splitted[1].split('-')[1].split()[0])
            annot_sequence = splitted[1].split()[1]
            for target_name, target_per_interval in target_info.items():
                if same_protein(target_name, entry_mnemo_name, entry_accession):
                    continue
                for target_hit_interval, target_info_list in target_per_interval.items():
                    for target_hit_start, target_hit_end, target_hit_sequence in target_info_list:
                        computed_identity = (alignment_identity(target_hit_sequence, annot_sequence)
                                             if (identity_detail != "off" or min_donor_identity > 0.0) else None)
                        if min_donor_identity > 0.0 and (
                                computed_identity is None or computed_identity < min_donor_identity):
                            continue
                        donor_identity = computed_identity if identity_detail != "off" else None
                        entry_annotations_copy = copy.deepcopy(entry_annotations)
                        map_and_filter_annot_pos(
                            logger=logger,
                            multi_logger=multi_logger,
                            good_eco_codes=good_eco_codes,
                            target_sequence=target_hit_sequence,
                            target_name=target_name,
                            target_hit_start=target_hit_start,
                            target_hit_end=target_hit_end,
                            offset_start=offset_start,
                            offset_end=offset_end,
                            annot_sequence=annot_sequence,
                            entry_mnemo_name=entry_mnemo_name,
                            entry_annotations=entry_annotations_copy,
                            transfer_dict=transfer_dict,
                            processed_annotations=processed_annotations,
                            donor_identity=donor_identity
                        )
                        if logger.isEnabledFor(logging.DEBUG):
                            logger.debug(f"TRANSFER_ANNOTS --- FIND_AND_MAP --- Mapped, filtered and possibly added to transfer_dict: target {target_name} and annotated {entry_mnemo_name} at target hit interval {target_hit_interval}")
    return transfer_dict

def closest_donors(logger: logging.Logger, multi_logger: Callable, hmmalign_lines: list, annotations: dict) -> dict:
    """For every target domain hit in the alignment, the most identical donor among all the family's donors
    with annotations (seed, plus extra donors when merged), excluding the target's own protein, whether or not
    it supports any annotation there. A donor aligned more than once counts with its highest identity; ties
    keep the donor met first.

    Returns {(target_name, "start-end"): {"closest": {identity, rep_primary_accession, rep_mnemo_name, tier}
    or None, "donors_compared": number of distinct donors compared}}.
    """
    target_info = extract_target_info_from_hmmalign(logger, multi_logger, hmmalign_lines)
    donor_rows = []
    if annotations and annotations != {"sequence_id": {}}:
        for line in hmmalign_lines:
            if line.startswith("#") or line.startswith("//") or "target/" in line or "/" not in line:
                continue
            parts = line.split("/")
            mnemo = parts[0]
            if mnemo not in annotations:
                continue
            fields = parts[1].split()
            if len(fields) < 2:
                continue
            accession = next((annotation.get("entry") for position, position_annotations in annotations[mnemo].items()
                              if position != "0" and isinstance(position_annotations, list)
                              for annotation in position_annotations
                              if isinstance(annotation, dict) and annotation.get("entry")), None)
            donor_rows.append((mnemo, accession, fields[1]))
    result = {}
    for target_name, per_interval in target_info.items():
        for interval_key, info_list in per_interval.items():
            best, compared = None, set()
            for _, _, target_row in info_list:
                for mnemo, accession, donor_row in donor_rows:
                    if same_protein(target_name, mnemo, accession):
                        continue
                    identity = alignment_identity(target_row, donor_row)
                    if identity is None:
                        continue
                    compared.add(mnemo)
                    if best is None or identity > best["identity"]:
                        best = {"identity": identity, "rep_primary_accession": accession,
                                "rep_mnemo_name": mnemo, "tier": donor_tier(mnemo)}
            result[(target_name, interval_key)] = {"closest": best, "donors_compared": len(compared)}
    return result


def attach_closest_donors(transfer_dict: dict, pfam_id: str, closest: dict) -> None:
    """Adds "donor_identity" (closest_donors) to every domain hit of the transfer dictionary; a hit the
    alignment comparison did not cover gets {"closest": None, "donors_compared": 0}."""
    body = transfer_dict.get(pfam_id) or transfer_dict.get("DOMAIN") or {}
    for target_name, target_body in (body.get("sequence_id") or {}).items():
        for interval_key, interval_dict in (target_body.get("hit_intervals") or {}).items():
            if isinstance(interval_dict, dict):
                interval_dict["donor_identity"] = closest.get(
                    (target_name, interval_key), {"closest": None, "donors_compared": 0})


TIER_ORDER = ("seed", "non_seed", "unknown")


def finalise_identity(transfer_dict: dict, identity_detail: str) -> None:
    """Shapes each annotation's donor list for the chosen level: "summary" drops it (essentials.best_identity and
    the representatives' identities remain); "full" groups it by tier (seed, non_seed, unknown; empty tiers
    omitted), each tier's donors ordered by identity (highest first), then by name."""
    if identity_detail == "off":
        return
    for domain_body in (transfer_dict.get("domain") or {}).values():
        for target_body in ((domain_body or {}).get("sequence_id") or {}).values():
            for interval_dict in ((target_body or {}).get("hit_intervals") or {}).values():
                positions = ((interval_dict or {}).get("annotations") or {}).get("positions") or {}
                for entries in positions.values():
                    for entry in entries.values():
                        donors = entry.get("identity")
                        if not isinstance(donors, dict):
                            continue
                        if identity_detail == "summary":
                            del entry["identity"]
                            continue
                        grouped = {tier: {} for tier in TIER_ORDER}
                        for mnemo, identity in sorted(donors.items(), key=lambda item: (-item[1], item[0])):
                            grouped[donor_tier(mnemo)][mnemo] = identity
                        entry["identity"] = {tier: by_donor for tier, by_donor in grouped.items() if by_donor}


def read_conservations_and_annotations(conservations_filepath: str, annotations_filepath: str) -> tuple[dict, dict]:
    """Reads conservations and annotations JSON files.

    Args:
        conservations_filepath: Path to conservations JSON
        annotations_filepath: Path to annotations JSON

    Returns:
        tuple: (conservations, annotations) where:
            conservations: {"sequence_id/start-end": {"position": score}}
            annotations: {"sequence_id": {"position": [{"type": str}]}}

    Note:
        Returns empty structures for missing or invalid files
    """
    try:
        with open(conservations_filepath, 'r', encoding="utf-8") as conservations_file:
            conservations = json.load(conservations_file)
            if not conservations:
                conservations = {"sequence_id/range": {}}
    except (FileNotFoundError, IOError):
        conservations = {"sequence_id/range": {}}

    try:
        with open(annotations_filepath, 'r', encoding="utf-8") as annotations_file:
            annotations = json.load(annotations_file)
            if not annotations:
                annotations = {"sequence_id": {}}
    except (FileNotFoundError, IOError):
        annotations = {"sequence_id": {}}

    return conservations, annotations

def parse_go_annotations(go_column: str) -> list:
    """Extracts GO terms from InterProScan TSV column.

    Args:
        go_column: GO terms string (e.g., "GO:0005515|GO:0006302")

    Returns:
        list: Clean GO terms (e.g., ["GO:0005515", "GO:0006302"])
    """
    if not go_column or go_column == "-" or not go_column.strip():
        return []

    return [
        term.split("(")[0].strip()
        for term in go_column.split("|") if term
    ]

# NOTE: May be adjusted to improve matching accuracy later, based on empirical testing.
def check_interval_overlap(
    multi_logger: Callable, iprscan_start: int, iprscan_end: int,
    hit_start: int, hit_end: int, margin_percent: float = 0.1) -> bool:
    """
    Checks if iprscan interval substantially overlaps with hit interval.
    Uses percentage-based margins for flexibility in interval matching,
    considering the different algorithms used by iprscan to find domains.

    Args:
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        iprscan_start: Start position from InterProScan
        iprscan_end: End position from InterProScan
        hit_start: Start position from HMMER hit
        hit_end: End position from HMMER hit
        margin_percent: Allowed margin as fraction of hit length (default 10%)

    Returns:
        bool: True if intervals overlap, False otherwise
    """
    if not all(isinstance(x, (int, float)) and x >= 0
              for x in [iprscan_start, iprscan_end, hit_start, hit_end, margin_percent]):
        multi_logger("error", "TRANSFER_ANNOTS --- CHECK_INTERVAL --- All positions must be non-negative numbers")
        return False

    if not isinstance(margin_percent, float) or margin_percent <= 0 or margin_percent > 1:
        multi_logger("error", "TRANSFER_ANNOTS --- CHECK_INTERVAL --- margin_percent must be a float between 0 and 1 (exclusive, inclusive)")
        return False

    hit_length = hit_end - hit_start + 1
    margin = int(hit_length * margin_percent)

    # Check if iprscan interval substantially overlaps with hit interval
    return (iprscan_start >= hit_start - margin and
            iprscan_end <= hit_end + margin)

def gather_go_terms_for_target(
    multi_logger: Callable, target_name: str, pfam_id: str,
    go_terms_dir: str, interpro_conv_id: str, hit_start: int,
    hit_end: int) -> set:
    """
    Gathers GO terms for a single target sequence from iprscan.tsv if
    adequate (meet at least one of 3 conditions) lines are present.
    Note: GO terms are kept as a string with them separated by "|".
    The GO terms base dir is expected to be the same as the output dir,
    since this function requires the previous scripts to have been run.\
    Checks for:
    - Matching InterProScan lines with the Pfam ID or InterPro ID.
    - Matching intervals with the hit start and end.

    Args:
        multi_logger: callable to log to multiple loggers - use for warning+ level
        target_name: Target sequence name.
        pfam_id: Pfam domain accession being processed.
        go_terms_dir: Directory containing target sequence subdirs where iprscan.tsv lies.
        interpro_conv_id: InterPro ID that corresponds to the Pfam ID.
        hit_start: Start position of the hit.
        hit_end: End position of the hit.

    Returns:
        set: GO terms found for the target sequence.
    """
    sanitized_target_name = target_name.replace("|", "-")
    go_term_filepath = os.path.join(go_terms_dir, sanitized_target_name, "iprscan.tsv")
    target_go_set = set()

    if not os.path.exists(go_term_filepath):
        multi_logger(
            "warning",
            "TRANSFER_ANNOTS --- GO_TERMS_TARGET --- Missing iprscan.tsv file for Pfam ID %s and Target Name %s at %s",
            pfam_id, sanitized_target_name, go_term_filepath
        )
        return target_go_set

    found_matching_accession = False
    found_matching_interval = False

    with open(go_term_filepath, 'r', encoding="utf-8") as go_term_file:
        iprscan_df = pd.read_csv(go_term_file, sep='\t', header=None)
        iprscan_df.columns = [
            "Protein Accession", "Sequence MD5 digest", "Sequence Length", "Analysis",
            "Signature Accession", "Signature Description", "Start Location", "Stop Location",
            "Score", "Status", "Date", "InterPro Accession", "InterPro Description",
            "GO Annotations", "Pathways Annotations"
        ]

        for _, row in iprscan_df.iterrows():
            if interpro_conv_id:
                matches_accession = (row["Signature Accession"] == pfam_id or
                                    row["InterPro Accession"] == interpro_conv_id)
            else:
                matches_accession = row["Signature Accession"] == pfam_id

            matches_interval = check_interval_overlap(
                multi_logger, row["Start Location"], row["Stop Location"], hit_start, hit_end
            )

            # Track if we found any matches
            found_matching_accession = found_matching_accession or matches_accession
            found_matching_interval = found_matching_interval or matches_interval

            if matches_accession or matches_interval:
                if not pd.isna(row["GO Annotations"]) and not row["GO Annotations"].strip() == "-":
                    target_go_set.update(
                        parse_go_annotations(row["GO Annotations"])
                        )

    if not (found_matching_accession or found_matching_interval):
        multi_logger(
            "warning",
            "TRANSFER_ANNOTS --- GO_TERMS_TARGET --- No usable InterProScan lines in iprscan.tsv for %s-%s",
            pfam_id, sanitized_target_name
        )
        return set()

    return target_go_set

def get_alignment_sequences(
    hmmalign_lines: list, target_id: str, conservation_id: str,
    logger: logging.Logger, multi_logger: Callable
    ) -> tuple[str | None, str | None]:
    """From hmmalign_lines, extracts the target_seq and conservation_seq matching the given IDs.

    Args:
        hmmalign_lines: Alignment file content
        target_id: Target sequence identifier
        conservation_id: Conservation sequence identifier
        logger: Logger object for info and debug messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level

    Returns:
        tuple: (target_sequence, conservation_sequence) or (None, None) on failure
    """
    target_seq = None
    conservation_seq = None

    try:
        for line in hmmalign_lines:
            if line.startswith(target_id) or line.startswith(conservation_id):
                parts = line.split()
                if len(parts) >= 2:
                    seq_id = parts[0]
                    sequence = parts[1]
                    if seq_id == conservation_id:
                        conservation_seq = sequence
                    elif seq_id == target_id:
                        target_seq = sequence
                if target_seq and conservation_seq:
                    break

        if target_seq is None:
            multi_logger("error", "TRANSFER_ANNOTS --- GET_ALIGN_SEQS --- Target ID '%s' not found in hmmalign_lines.", target_id)
            return None, None
        if conservation_seq is None:
            multi_logger("error", "TRANSFER_ANNOTS --- GET_ALIGN_SEQS --- Conservation ID '%s' not found in hmmalign_lines.", conservation_id)
            return None, None

        logger.debug("TRANSFER_ANNOTS --- GET_ALIGN_SEQS --- Successfully extracted alignment sequences for target '%s'", target_id)
        return target_seq, conservation_seq

    except Exception as e:
        multi_logger("error", "TRANSFER_ANNOTS --- GET_ALIGN_SEQS --- Error extracting sequences: %s", str(e))
        return None, None


def populate_conservation(
    transfer_dict: dict,
    pfam_id: str,
    target_name: str,
    target_seq: str,
    conservation_seq: str,
    conservation_key: str,
    conservations: dict,
    conserved_positions: list,
    target_hit_start: int,
    target_hit_end: int,
    interval_key: str,
    conservation_start: int,
    conservation_end: int,
    logger: Optional[logging.Logger] = None,
) -> None:
    """Updates transfer_dict with conservation scores.

    Processes aligned sequences to map conserved positions and scores
    between target and conservation sequences.

    Args:
        transfer_dict: Transfer dictionary to update
        pfam_id: Pfam domain identifier
        target_name: Target sequence name
        target_seq: Target sequence
        conservation_seq: Conservation reference sequence
        conservation_key: Key (target_id/start-end) for conservation scores in conservations
        conservations: Whole conservation scores dictionary
        conserved_positions: List of conserved positions
        target_hit_start: Start position of the hit in the target sequence
        target_hit_end: End position of the hit in the target sequence
        interval_key: Key for current hit interval in the transfer_dict
        conservation_start: Start position in conservation reference sequence
        conservation_end: End position in conservation reference sequence
        logger: Logger object for info and debug messages
    """
    ranges_dict_key = "conservation_ranges"
    range_id = "conserved_positions"
    processed_conserved_pos = set()
    interval_data = transfer_dict[pfam_id]["sequence_id"][target_name]["hit_intervals"][interval_key]
    conservations_dict = interval_data["conservations"]

    for index, counter_cons_pos, counter_target_pos, char_cons, char_target in iterate_aligned_sequences(
        source_sequence=conservation_seq,
        target_sequence=target_seq,
        source_start=conservation_start,
        target_start=target_hit_start,
        source_end=conservation_end,
        target_end=target_hit_end
    ):
        if counter_target_pos is None or counter_cons_pos is None:
            continue

        if char_cons.islower() or char_target.islower():
            continue

        counter_cons_pos_str = str(counter_cons_pos)
        if counter_cons_pos_str in conserved_positions:
            processed_conserved_pos.add(counter_cons_pos_str)
            counter_target_pos_str = str(counter_target_pos)
            index_str = str(index)

            conserved_data = conservations[conservation_key][counter_cons_pos_str]
            conserved_amino = conserved_data["amino_acid"]
            score_data = conserved_data["conservation"]

            is_match = (char_target == conserved_amino and char_target not in '.-' and conserved_amino not in '.-')
            cons_type = "matches" if is_match else "misses"

            # Add to conservation_ranges-conserved_positions
            update_position_ranges(
                interval_data, counter_target_pos_str,
                ranges_dict_key, range_id
            )

            counter_target_pos_info = {
                "conservation": score_data,
                "cons_residue": conserved_amino,
                "target_residue": char_target,
                "hit": is_match
            }

            conservations_dict["positions"][counter_target_pos_str] = counter_target_pos_info
            conservations_dict["indices"][cons_type].add(counter_target_pos_str)
            # Add position conversion info
            interval_data["position_conversion"]["target_to_aln"][counter_target_pos_str] = index_str
            aln_dict = interval_data["position_conversion"]["aln_to_target"]
            if index_str not in aln_dict:
                aln_dict[index_str] = counter_target_pos_str
        if counter_target_pos == target_hit_end or counter_cons_pos == conservation_end:
            break
    if logger:
        missing = set(conserved_positions) - processed_conserved_pos
        if missing:
            logger.debug("TRANSFER_ANNOTS --- POP_CONS --- Pfam ID: %s - Target Name: %s - Conserv-Rep Name: %s - Missing conserved positions: %s", pfam_id, target_name, conservation_key.split("/")[0], missing)

# GO DAGs already built in this process, so the OBO file is parsed once per family rather than once per target
_GO_ONTOLOGY_CACHE: dict = {}

class GOOntologyError(Exception):
    """The GO ontology cannot be used: the file cannot be obtained, is empty, cannot be parsed, holds no GO terms,
    or has IDs whose primary term is ambiguous (so GO term normalisation cannot be trusted)."""

def find_go_id_conflicts(obo_path: str) -> list:
    """Find IDs in the [Term] stanzas of an OBO file that GOATools would resolve silently and arbitrarily: an id
    defined by more than one term, an alt_id listed by more than one term, and an alt_id that is also a term's own id.
    GOATools keeps one record per ID key (the last one parsed), so with any of these the primary term an ID resolves
    to would depend on the order of the file rather than on the ontology.

    Args:
        obo_path: Path to the OBO file

    Returns:
        list: One description per conflicting ID, sorted; empty when there is none
    """
    term_ids = Counter()
    alt_id_owners = defaultdict(set)
    in_term = False
    current_id = None
    with open(obo_path, "r", encoding="utf-8") as obo_file:
        for line in obo_file:
            if line.startswith("["):
                in_term = line.startswith("[Term]")
                current_id = None
            elif in_term:
                if line.startswith("id: "):
                    current_id = line[4:].strip()
                    term_ids[current_id] += 1
                elif line.startswith("alt_id: ") and current_id is not None:
                    alt_id_owners[line[8:].strip()].add(current_id)
    conflicts = [f"{term_id} is the id of {count} terms" for term_id, count in term_ids.items() if count > 1]
    conflicts += [f"{alt_id} is an alt_id of {len(owners)} terms ({', '.join(sorted(owners))})"
                  for alt_id, owners in alt_id_owners.items() if len(owners) > 1]
    conflicts += [f"{alt_id} is a term's id and also an alt_id of {', '.join(sorted(owners))}"
                  for alt_id, owners in alt_id_owners.items() if alt_id in term_ids]
    return sorted(conflicts)

def load_go_ontology(resource_dir: str, logger:logging.Logger, multi_logger: Callable) -> tuple[GODag, set]:
    """Download GO ontology file (go-basic.obo) if absent, initialize GODag object from it
    and make a obsolete GO terms set for semantic similarity calculation.
    Meant to be followed by Wang's method, which does not rely on
    information content (IC), only on the GO DAG structure.

    Args:
        resource_dir: Directory to store/find GO ontology file
        logger: Logger object for info and debug messages
        multi_logger: Logger function for warning+ messages

    Returns:
        tuple: (GODag object, set of obsolete GO terms)

    Raises:
        GOOntologyError: the file cannot be obtained, is empty, cannot be parsed, holds no GO terms, or has IDs
            without a single primary term. Logged as an error first. Never returned as "no ontology": every GO
            similarity of the run would silently become null or a no_target_terms placeholder.
    """
    obo_path = os.path.join(resource_dir, "mappings", "go-basic.obo")
    try:
        cache_key = (obo_path, GODag)
        if cache_key in _GO_ONTOLOGY_CACHE:
            logger.info("TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- Reusing cached GO DAG for %s", obo_path)
            return _GO_ONTOLOGY_CACHE[cache_key]

        # Download if necessary
        if not os.path.isfile(obo_path):
            logger.info("TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- Downloading GO ontology file")
            download_go_basic_obo(obo_path)

        # Verify file exists and has content
        if not os.path.isfile(obo_path):
            raise GOOntologyError(f"GO ontology file not found at {obo_path}")
        file_size_bytes = os.path.getsize(obo_path)
        file_size_mb = file_size_bytes / (1024 * 1024)
        mod_time = os.path.getmtime(obo_path)
        formatted_mod_time = datetime.datetime.fromtimestamp(mod_time).strftime('%Y-%m-%d %H:%M:%S')
        logger.info("TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- Found GO ontology file at %s (size: %.2f MB, modified: %s)",
        obo_path, file_size_mb, formatted_mod_time)
        if file_size_bytes == 0:
            raise GOOntologyError(f"GO ontology file is empty: {obo_path}")

        # GO terms are normalised to their primary ID through the DAG's ID keys (prepare_go_set), which is only
        # well defined when every ID belongs to exactly one term
        conflicts = find_go_id_conflicts(obo_path)
        if conflicts:
            raise GOOntologyError(
                f"{obo_path} has {len(conflicts)} GO ID(s) without a single primary term: {'; '.join(conflicts[:5])}"
                + (" ..." if len(conflicts) > 5 else ""))

        # Load the GO DAG
        logger.info("TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- Loading GO DAG...")
        godag = GODag(
            obo_path,
            load_obsolete=True,
            optional_attrs={'consider', 'replaced_by', 'relationship'},
            prt=None
        )
        # A file that is not an OBO ontology (an error page saved by a failed download, say) parses to no terms
        if len(godag) == 0:
            raise GOOntologyError(f"GO ontology file has no GO terms: {obo_path}")

        # Get obsolete terms
        logger.info("TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- Extracting obsolete terms...")
        goterms_obsolete = {o.item_id for o in godag.values() if o.is_obsolete}

        logger.info("TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- GO DAG loaded successfully")
        _GO_ONTOLOGY_CACHE[cache_key] = (godag, goterms_obsolete)
        return godag, goterms_obsolete

    except GOOntologyError as e:
        multi_logger("error", "TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- %s", str(e))
        raise
    except Exception as e:
        multi_logger("error", "TRANSFER_ANNOTS --- LOAD_GO_ONTOLOGY --- Error loading GO ontology: %s", str(e))
        logger.exception("Exception details for loading GO ontology")
        raise GOOntologyError(f"cannot load the GO ontology from {obo_path}: {type(e).__name__}: {e}") from e

def prepare_go_set(
    go_set: set,
    godag: GODag,
    goterms_obsolete: set,
) -> tuple[set, set]:
    """
    Process GO terms: normalize alternate IDs, categorize by namespace, update obsolete terms.
    Note that cellular component terms are excluded in our analysis and results.

    Args:
        go_set: Set of GO terms to process
        godag: GO Directed Acyclic Graph
        goterms_obsolete: Set of all obsolete GO terms in DAG

    Returns:
        tuple: (bp_terms, mf_terms)
            - bp_terms: Set of valid biological process terms
            - mf_terms: Set of valid molecular function terms
    """
    bp_terms = set()
    mf_terms = set()

    for term in go_set:
        # Skip if term is not in the ontology
        if term not in godag:
            continue

        # Step 1: Normalize alt_id to primary ID (GODag stores each alt_id as a key of its term's record)
        primary_term = godag[term].item_id

        go_obj = godag[primary_term]
        namespace = go_obj.namespace

        # Step 2: Handle obsolete terms
        if primary_term in goterms_obsolete:
            # Get replacement term/s for obsolete terms
            replacements = []

            # Prefer replaced_by (direct replacement)
            if hasattr(go_obj, 'replaced_by') and go_obj.replaced_by:
                if isinstance(go_obj.replaced_by, list) and go_obj.replaced_by:
                    replaced_term = go_obj.replaced_by[0].id
                    replacements = [replaced_term]
                elif isinstance(go_obj.replaced_by, str):
                    replacements = [go_obj.replaced_by]

            # Fall back to consider (suggested alternatives)
            elif hasattr(go_obj, 'consider') and go_obj.consider:
                if isinstance(go_obj.consider, list):
                    replacements = [c.id if hasattr(c, 'id') else c for c in go_obj.consider]
                elif isinstance(go_obj.consider, str):
                    replacements = [go_obj.consider]

            # Sort replacements into categories based on namespace
            for replacement in replacements:
                if replacement in godag:
                    repl_namespace = godag[replacement].namespace
                    if repl_namespace == "biological_process":
                        bp_terms.add(replacement)
                    elif repl_namespace == "molecular_function":
                        mf_terms.add(replacement)
        else:
            if namespace == "biological_process":
                bp_terms.add(primary_term)
            elif namespace == "molecular_function":
                mf_terms.add(primary_term)
            # Cellular component/CC terms implicitly excluded

    return bp_terms, mf_terms

# Wang calculators already built in this process, one per GO DAG, as {id(godag): (godag, SsWang)}. A term's Wang DAG
# (its ancestors with their semantic values) depends only on the term and the ontology, not on the other terms it is
# built with, so each term's DAG is built once and reused, instead of once per pair of GO term sets compared.
_WANG_CALCULATORS: dict = {}

def wang_calculator(terms: set, godag: GODag) -> SsWang:
    """Return this process's Wang calculator for godag (is_a and part_of edges), with the DAGs of all terms loaded.

    Args:
        terms: GO terms whose Wang DAGs must be available
        godag: GO ontology loaded from OBO file in GOATools

    Returns:
        SsWang: get_sim() works for any pair of the given terms (and of any terms loaded before)
    """
    cached = _WANG_CALCULATORS.get(id(godag))
    if cached is None or cached[0] is not godag:
        calculator = SsWang(terms, godag, relationships={'part_of'})
        _WANG_CALCULATORS[id(godag)] = (godag, calculator)
        return calculator
    calculator = cached[1]
    missing = {term for term in terms if term not in calculator.go2dag}
    if missing:
        calculator.go2dag.update(SsWang(missing, godag, relationships={'part_of'}).go2dag)
    return calculator

def calculate_bma_similarity(
    logger: logging.Logger, multi_logger: Callable, set_a: set,
    set_b: set, godag: GODag, namespace: str) -> Optional[float]:
    """Calculate Wang Best-Match Average (BMA) semantic similarity between GO term sets.
    We use Wang's method due to it not requiring information content (IC) values, which
    allows using the GO DAG structure alone for semantic similarity calculations
    and avoids issues with inherently inconsistent GO DAG usage in target and annotated sequences.
    The latter occurs because our annotated sequences will be updated periodically from UniProt
    and provided as JSON to users - downloading and parsing the data at runtime would be too slow.

    Args:
        logger: Logger for debug and info messages
        multi_logger: Callable for warning+ messages
        set_a: First set of GO terms (must be from same namespace/subontology)
        set_b: Second set of GO terms (must be from same namespace/subontology)
        godag: GO ontology loaded from OBO file in GOATools
        namespace: GO namespace (BP or MF, CC won't be used in the pipeline)

    Returns:
        BMA similarity score (0-1), or None when it cannot be computed: either set is empty (no GO terms to
        compare in this namespace, which is not the same as completely dissimilar) or the calculation failed
        (logged as an error).

    Note:
        Input sets MUST be pre-filtered to contain terms of the same namespace only
        (e.g., all BP terms or all MF terms). This function doesn't perform namespace
        separation, which is expected to be the caller responsibility.
    """
    # No terms on either side: nothing to compare (None, not 0.0, which would read as completely dissimilar)
    if not set_a or not set_b:
        return None

    # Identity case for identical sets
    if set_a == set_b:
        return 1.0

    try:
        # Run Wang calculator once with all terms in shared namespace (ns)
        ns_terms = set_a.union(set_b)
        logger.debug("TRANSFER_ANNOTS --- BMA_SIM --- Processing %d terms in %s namespace", len(ns_terms), namespace)

        try:
            # Uses is_a and part_of relationships - weights are 0.8 and 0.6 respectively
            wang_calc = wang_calculator(ns_terms, godag)
        except Exception as init_error:
            multi_logger("error", "TRANSFER_ANNOTS --- BMA_SIM --- Failed to initialize SsWang: %s",
            str(init_error))
            logger.exception("Exception details for SsWang initialization failure")
            return None

        sims_a_to_b = []
        sims_b_to_a = []

        # A→B: for each term in A, find best match in B
        for term_a in set_a:
            similarities = []
            for term_b in set_b:
                sim = wang_calc.get_sim(term_a, term_b) or 0.0
                similarities.append(sim)

            if similarities:
                max_sim = max(similarities)
                sims_a_to_b.append(max_sim)

        # B→A: for each term in B, find best match in A
        for term_b in set_b:
            similarities = []
            for term_a in set_a:
                sim = wang_calc.get_sim(term_b, term_a) or 0.0
                similarities.append(sim)

            if similarities:
                max_sim = max(similarities)
                sims_b_to_a.append(max_sim)

        # Calculate BMA
        avg_a_to_b = sum(sims_a_to_b)
        avg_b_to_a = sum(sims_b_to_a)
        bma = (avg_a_to_b + avg_b_to_a) / ((len(sims_a_to_b) + len(sims_b_to_a)))

        logger.debug("TRANSFER_ANNOTS --- BMA_SIM --- Mean A→B: %f, Mean B→A: %f, BMA: %f",
                  avg_a_to_b, avg_b_to_a, bma)

        return bma

    except Exception as e:
        multi_logger("error", "TRANSFER_ANNOTS --- BMA_SIM --- Error calculating BMA similarity: %s", str(e))
        logger.exception("Exception details for BMA similarity calculation")
        return None

def populate_go_data_for_annotations(
    logger: logging.Logger,
    multi_logger: Callable,
    transfer_dict: dict,
    pfam_id: str,
    target_name: str,
    annotations: dict,
    go_terms_annot_key: str,
    target_go_set: set,
    resource_dir: str,
    interval_key: Optional[str] = None,
) -> None:
    """
    Adds GO data into transfer_dict for each anno_id found, using semantic similarity
    between the target and annotated sequences' GO terms, separated in MF and BP subsets.
    The SemSim is calculated through Wang's method with a best-match average (BMA) approach to compare sets.

    Args:
        logger: Logger object for info and debug messages
        multi_logger: Callable function to send messages to multiple loggers - use for warning+ level
        transfer_dict: Transfer dictionary to update
        pfam_id: Pfam domain identifier
        target_name: Target sequence name
        annotations: Annotations dictionary
        go_terms_annot_key: Key for GO terms in annotations
        target_go_set: Set of GO terms found for the target sequence
        resource_dir: Directory containing intermediary files - go-basic.obo will locate here
        interval_key: Hit interval whose target GO terms target_go_set holds; only that interval is
            filled, since GO terms are gathered per interval. All intervals if not given.
    """
    godag, goterms_obsolete = load_go_ontology(resource_dir, logger, multi_logger)
    hit_intervals = transfer_dict[pfam_id]["sequence_id"][target_name]["hit_intervals"]
    interval_keys = [interval_key] if interval_key is not None else list(hit_intervals)

    # We need target GO terms to be available
    if not target_go_set:
        no_terms_placeholder = {
            "status": "no_target_terms",
            "wang_sem_sim_bma_bp": None,
            "wang_sem_sim_bma_mf": None,
            "terms": {"BP": {}, "MF": {}}
        }

        for key in interval_keys:
            interval_data = hit_intervals[key]
            for _, position_data in ((interval_data.get("annotations") or {}).get("positions") or {}).items():
                for _, anno_data in position_data.items():
                    go_data_for_annotation = {}
                    for _, evidence_data in anno_data.get("evidence", {}).items():
                        annot_name = evidence_data.get("rep_mnemo_name")
                        if annot_name and annot_name in annotations and go_terms_annot_key in annotations[annot_name]:
                            go_data_for_annotation.setdefault("GO", {}).update({
                                annot_name: no_terms_placeholder
                            })

                    if go_data_for_annotation:
                        anno_data.update(go_data_for_annotation)
        return

    # Process target GO terms - using the consolidated prepare_go_set function
    valid_target_go_set_bp, valid_target_go_set_mf = prepare_go_set(
        target_go_set, godag, goterms_obsolete
    )

    go_info_cache = {}
    for key in interval_keys:
        interval_data = hit_intervals[key]
        for _, position_data in ((interval_data.get("annotations") or {}).get("positions") or {}).items():
            for _, anno_data in position_data.items():
                go_data_for_annotation = {}
                for _, evidence_data in anno_data.get("evidence", {}).items():
                    annot_name = evidence_data.get("rep_mnemo_name")
                    if annot_name and annot_name in annotations and go_terms_annot_key in annotations[annot_name]:
                        cache_key = (target_name, annot_name)
                        if cache_key not in go_info_cache:
                            # Process annotation GO terms
                            raw_annotation_go_set = set()

                            # Extract all base/pre-filter GO terms and their meanings from annotations
                            for _, go_terms_with_meanings in annotations[annot_name][go_terms_annot_key].items():
                                for go_term, _ in go_terms_with_meanings.items():
                                    raw_annotation_go_set.add(go_term)

                          # Process annotation GO terms - using the consolidated prepare_go_set function
                            valid_anno_go_set_bp, valid_anno_go_set_mf = prepare_go_set(
                                raw_annotation_go_set, godag, goterms_obsolete
                            )

                            # Calculate semantic similarity scores
                            # Set a = target, set b = annotation
                            bma_similarity_bp = calculate_bma_similarity(logger, multi_logger, valid_target_go_set_bp, valid_anno_go_set_bp, godag, "BP")
                            bma_similarity_mf = calculate_bma_similarity(logger, multi_logger, valid_target_go_set_mf, valid_anno_go_set_mf, godag, "MF")
                            bma_similarity_bp = None if bma_similarity_bp is None else round(bma_similarity_bp, 4)
                            bma_similarity_mf = None if bma_similarity_mf is None else round(bma_similarity_mf, 4)

                            # Find matching terms between target and annotation - store + meanings
                            matched_go_info = {"BP": {}, "MF": {}}

                            # Store terms present in both target and annotation GO sets under "terms" key
                            bp_common_terms = valid_target_go_set_bp.intersection(valid_anno_go_set_bp)
                            mf_common_terms = valid_target_go_set_mf.intersection(valid_anno_go_set_mf)

                            for term in sorted(bp_common_terms):   # sets: sorted for a stable order
                                if term in godag:
                                    matched_go_info["BP"][term] = godag[term].name
                                else:
                                    matched_go_info["BP"][term] = "No meaning available - DEBUG PENDING"

                            for term in sorted(mf_common_terms):   # sets: sorted for a stable order
                                if term in godag:
                                    matched_go_info["MF"][term] = godag[term].name
                                else:
                                    matched_go_info["MF"][term] = "No meaning available - DEBUG PENDING"

                            go_info_cache[cache_key] = {
                                annot_name: {
                                    "terms": matched_go_info,
                                    "status": "normal",
                                    "wang_sem_sim_bma_bp": bma_similarity_bp,
                                    "wang_sem_sim_bma_mf": bma_similarity_mf
                                }
                            }

                        # Data already in cache - add to annotation
                        go_data_for_annotation.setdefault("GO", {}).update(go_info_cache[cache_key])

                if go_data_for_annotation:
                    anno_data.update(go_data_for_annotation)

def cleanup_improve_transfer_dict(
    logger: logging.Logger,
    multi_logger: Callable,
    transfer_dict: dict,
    pfam_id: str,
    hmmalign_lines: list,
    conservations_filepath: str,
    annotations_filepath: str,
    output_dir: str,
    resource_dir: str,
    pfam_interpro_map_filepath: str,
    merged_annotations: dict = None
) -> dict:
    """Main function for enhancing transfer dictionary with conservation and GO data.

    Coordinates data population from conservations.json and annotations.json.
    Uses helper functions for sequence extraction from alignment,
    GO term retrieval from iprscan.tsv,
    and positional and GO term conservation scores calculation (latter 2 done by the populate_* functions).

    Args:
        logger: Logger object for info and debug messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        transfer_dict: Dictionary to enhance
        pfam_id: Domain identifier
        hmmalign_lines: Alignment file content
        *_filepath: Paths to required JSON files
        output_dir: Directory for output files
        resource_dir: Directory for resource intermediate files
        pfam_interpro_map_filepath: Path to interpro_pfam_accession_mapping.tsv

    Returns:
        dict: Enhanced transfer dictionary with format:
            {"domain": {pfam_id: {...}}}
    """
    go_terms_annot_key = "0"

    if not transfer_dict:
        multi_logger("warning",
        "TRANSFER_ANNOTS --- CLEANUP_IMPROV_TD --- Empty transfer dictionary for Pfam ID %s - skipping data population", pfam_id)
        return {"domain": {"pfam_id": {}}}

    if "DOMAIN" in transfer_dict:
        transfer_dict[pfam_id] = transfer_dict.pop("DOMAIN")

    conservations, annotations = read_conservations_and_annotations(conservations_filepath, annotations_filepath)

    # annotations.json only holds the seed donors: with extra donors merged, the caller passes
    # the merged dict, so their GO terms are found too
    if merged_annotations is not None:
        annotations = merged_annotations
    has_valid_conservations = bool(conservations) and conservations != {"sequence_id/range": {}} and any("/" in key for key in conservations.keys())
    has_valid_annotations = bool(annotations) and annotations != {"sequence_id": {}} and any(isinstance(annotations.get(key, {}).get("0", {}), dict) for key in annotations)
    if not has_valid_conservations and not has_valid_annotations:
        multi_logger("warning", "TRANSFER_ANNOTS --- CLEANUP_IMPROV_TD --- Both conservations and annotations data are empty or invalid - skipping data population")
        pfam_data = transfer_dict[pfam_id]
        return {"domain": {pfam_id: pfam_data}}

    mapping = pd.read_csv(pfam_interpro_map_filepath, sep="\t", header=0)
    matching_row = mapping.loc[mapping["Pfam_ID"] == pfam_id, "InterPro_ID"]

    if matching_row.empty:
        multi_logger("warning",
                    "TRANSFER_ANNOTS --- CLEANUP_IMPROV_TD --- No matching InterPro ID found for Pfam ID %s - proceeding regardless",
                    pfam_id)
        interpro_conv_id = ""
        logger.debug("TRANSFER_ANNOTS --- CLEANUP_IMPROV_TS --- Empty matching row: %s", matching_row)
    else:
        interpro_conv_id = matching_row.values[0]
        logger.debug("TRANSFER_ANNOTS --- CLEANUP_IMPROV_TS --- Found matching row: %s", matching_row)

    # For each target in the dictionary, gather GO terms, get aligned sequences and fill conservation and GO data
    for target_name in transfer_dict[pfam_id]["sequence_id"]:
        for interval_key in transfer_dict[pfam_id]["sequence_id"][target_name]["hit_intervals"]:
            target_hit_start = transfer_dict[pfam_id]["sequence_id"][target_name]["hit_intervals"][interval_key]["hit_start"]
            target_hit_end = transfer_dict[pfam_id]["sequence_id"][target_name]["hit_intervals"][interval_key]["hit_end"]
            target_id = f"{target_name}target//{target_hit_start}-{target_hit_end}"

            if has_valid_conservations:
                # Will always have 1 key in conservations,
                # a sequence from the original alignment used as a reference for the
                # conserved positions between the original and query/new alignments.
                conservation_key = list(conservations.keys())[0]
                conserved_positions = list(conservations[conservation_key].keys())

                # Extract sequences from hmmalign alignment
                target_seq, conservation_seq = get_alignment_sequences(
                    hmmalign_lines,
                    target_id,
                    conservation_key,
                    logger,
                    multi_logger
                )
                # Populate conservation data if sequences were found
                if target_seq and conservation_seq:
                    conservation_start = int(conservation_key.split("/")[1].split("-")[0])
                    conservation_end = int(conservation_key.split("/")[1].split("-")[1])
                    populate_conservation(
                        transfer_dict=transfer_dict,
                        pfam_id=pfam_id,
                        target_name=target_name,
                        target_seq=target_seq,
                        conservation_seq=conservation_seq,
                        conservation_key=conservation_key,
                        conservations=conservations,
                        conserved_positions=conserved_positions,
                        target_hit_start=target_hit_start,
                        target_hit_end=target_hit_end,
                        interval_key=interval_key,
                        conservation_start=conservation_start,
                        conservation_end=conservation_end,
                        logger=logger
                    )
            if has_valid_annotations:
                target_go_set = gather_go_terms_for_target(
                    multi_logger, target_name, pfam_id,
                    output_dir, interpro_conv_id, target_hit_start,
                    target_hit_end
                    )
                # Populate GO data for each annotation
                populate_go_data_for_annotations(
                    logger=logger,
                    multi_logger=multi_logger,
                    transfer_dict=transfer_dict,
                    pfam_id=pfam_id,
                    target_name=target_name,
                    annotations=annotations,
                    go_terms_annot_key=go_terms_annot_key,
                    target_go_set=target_go_set,
                    resource_dir=resource_dir,
                    interval_key=interval_key,
                )

    pfam_data = transfer_dict[pfam_id]
    return {"domain": {pfam_id: pfam_data}}

def convert_sets_and_tuples_to_lists(data):
    """Recursively converts sets and tuples to lists for JSON serialization.

    Special handling for annotation_ranges structure where:
        - positions (set) -> sorted list
        - ranges (list of tuples) -> list of lists

    Args:
        data: Input data structure containing sets/tuples

    Returns:
        Converted data structure with lists instead of sets/tuples
    """
    if isinstance(data, dict):
        # Special handling for annotation_ranges structure
        if "positions" in data and "ranges" in data:
            return {
                "positions": sorted(list(data["positions"])),
                "ranges": [list(r) for r in data["ranges"]]
            }
        return {k: convert_sets_and_tuples_to_lists(v) for k, v in data.items()}
    elif isinstance(data, tuple):
        return list(convert_sets_and_tuples_to_lists(elem) for elem in data)
    elif isinstance(data, list):
        return [convert_sets_and_tuples_to_lists(elem) for elem in data]
    elif isinstance(data, set):
        return sorted(list(data))
    else:
        return data

def write_reports(
    logger: logging.Logger,
    multi_logger: Callable,
    transfer_dict: dict,
    output_dir: str,
    family_report: "FamilyReportWriter" = None,
) -> None:
    """Writes transfer results to JSON files in two formats.

    Outputs transfer dictionary data as:
    1. Complete report: output_dir/pfam_id/pfam_id_report.json
       Contains all targets and their annotations for that domain.
    2. Per-target reports: output_dir/target_name/pfam_id_report.json
       Individual target-domain data.

    Args:
        logger: Logger for debug and info messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        transfer_dict: Transfer results to be written
        output_dir: Base output directory
        family_report: When the family is transferred a group of targets at a time (main), the FamilyReportWriter
            the complete report is written through, target by target; None writes it here, whole

    Note:
        Converts set/tuple data to lists for JSON serialization
        while preserving original dictionary structure. Thi must be
        reversed for downstream consumption, use utils.convert_lists_to_original_types.
    """
    transfer_dict = convert_sets_and_tuples_to_lists(transfer_dict)

    # First check if we have an empty/invalid dictionary
    if not transfer_dict.get("domain"):
        multi_logger("warning", "TRANSFER_ANNOTS --- WRITE_REPORT --- Transfer dictionary is empty - no value assigned to 'domain' - skipping report writing")
        return

    # Get the pfam_id - either literal "pfam_id" or actual ID
    pfam_id = next(iter(transfer_dict["domain"].keys()))
    if transfer_dict["domain"][pfam_id] == {}:
        multi_logger("warning", "TRANSFER_ANNOTS --- WRITE_REPORT --- Transfer dictionary is empty - no value assigned to pfam_id %s - skipping report writing", pfam_id)
        return

    sequence_data = transfer_dict["domain"][pfam_id]["sequence_id"]

    if family_report is not None:
        # One group of the family's targets: appended to the complete report, which the writer keeps open
        for target_name, target_data in sequence_data.items():
            family_report.add(pfam_id, target_name, target_data)
    else:
        # Write the entire transfer_dict to the pfam_id subdir
        pfam_dir = os.path.join(output_dir, pfam_id)
        os.makedirs(pfam_dir, exist_ok=True)
        entire_report_path = os.path.join(pfam_dir, pfam_id + "_report.json")

        structured_report = {
            "domain_id": pfam_id,
            "sequences": sequence_data
        }

        with open(entire_report_path, 'w', encoding="utf-8") as report_file:
            json.dump(structured_report, report_file, indent=4)
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(f"TRANSFER_ANNOTS --- WRITE_REPORT --- Wrote entire Transfer Report: {entire_report_path}")

    # Write individual files for each target_name, preserving pfam_id structure
    for target_name, target_data in sequence_data.items():
        if target_data:
            sequence_dict = {
                "sequence_id": target_name,
                "domain": {
                    pfam_id: target_data
                }
            }
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug(f"TRANSFER_ANNOTS --- WRITE_REPORT --- Data to write for {target_name}!")
        else:
            sequence_dict = {
                "sequence_id": target_name,
                "domain": {
                    pfam_id: {"annotations": "None"}
                }
            }
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug(f"TRANSFER_ANNOTS --- WRITE_REPORT --- No data to write for {target_name}, mock !")

        safe_target_name = target_name.replace("|", "-")
        target_report_filepath = os.path.join(output_dir, safe_target_name, pfam_id + "_report.json")
        os.makedirs(os.path.join(output_dir, safe_target_name), exist_ok=True)

        with open(target_report_filepath, 'w', encoding="utf-8") as report_file:
            json.dump(sequence_dict, report_file, indent=4)

        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(f"TRANSFER_ANNOTS --- WRITE_REPORT --- Wrote Transfer Report for {target_name}-{pfam_id}: {target_report_filepath}")

#@measure_time_and_memory
##@profile
def map_and_filter_annot_pos(
    logger: logging.Logger,
    multi_logger: Callable,
    good_eco_codes: list,
    target_sequence: str,
    target_name: str,
    target_hit_start: int,
    target_hit_end: int,
    offset_start: int,
    offset_end: int,
    annot_sequence: str,
    entry_mnemo_name: str,
    entry_annotations: Dict[str, Any],
    transfer_dict: dict,
    processed_annotations: set = None,
    paired_annot_pos_str: str = None,
    caller_target_pos_str: str = None,
    paired_annotation_dict: Optional[Dict[str, Any]] = None,
    donor_identity: Optional[float] = None) -> Optional[tuple[bool, dict]]:
    """Routes annotation position mapping between target and source/annotated sequences.

    Core routing function in annotation transfer pipeline. Handles two cases:
    1. Paired positions: Validates second member of paired annotations
    2. Single positions: Routes normal annotation validation

    Args:
        logger: Logger object for debug and info messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        good_eco_codes: Valid evidence codes
        target_*: Target sequence data (sequence, name, boundaries)
        offset_*: Alignment boundaries (start, end)
        annot_*: Source sequence data
        entry_*: Source entry data (name, annotations)
        transfer_dict: Output dictionary for results
        processed_*: Set of handled annotations
        paired_*: Optional paired annotation data
        caller_target_pos_str: First position of pair in target

    Returns:
        For paired positions: (match_status, annotation_dict)
        For single positions: None
    """
    counter_annot_pos = None
    counter_target_pos = None

    if paired_annot_pos_str and caller_target_pos_str and paired_annotation_dict:
        paired_tuple_res_hit_result_dict = validate_paired_annotations(
            logger=logger,
            good_eco_codes=good_eco_codes,
            target_sequence=target_sequence,
            target_name=target_name,
            target_hit_start=target_hit_start,
            target_hit_end=target_hit_end,
            offset_start=offset_start,
            offset_end=offset_end,
            annot_sequence=annot_sequence,
            entry_mnemo_name=entry_mnemo_name,
            paired_annotation_dict=paired_annotation_dict,
            entry_annotations=entry_annotations,
            counter_target_pos=counter_target_pos,
            counter_annot_pos=counter_annot_pos,
            paired_annot_pos_str=paired_annot_pos_str,
            caller_target_pos_str=caller_target_pos_str,
            processed_annotations=processed_annotations
        )
        return paired_tuple_res_hit_result_dict
    try:
        validate_annotations(
            logger=logger,
            multi_logger=multi_logger,
            good_eco_codes=good_eco_codes,
            target_sequence=target_sequence,
            target_name=target_name,
            target_hit_start=target_hit_start,
            target_hit_end=target_hit_end,
            offset_start=offset_start,
            offset_end=offset_end,
            annot_sequence=annot_sequence,
            entry_mnemo_name=entry_mnemo_name,
            entry_annotations=entry_annotations,
            transfer_dict=transfer_dict,
            processed_annotations=processed_annotations,
            counter_target_pos=counter_target_pos,
            counter_annot_pos=counter_annot_pos,
            donor_identity=donor_identity
        )
        return None
    except Exception as e:
        logger.error(f"TRANSFER_ANNOTS ---> ERROR --- MAP_AND_FILTER --- Error in validate_annotations: {e}")
        traceback.print_exc()
        raise

def add_to_transfer_dict(
    hit: bool,
    multi_logger: Callable,
    transfer_dict: dict,
    target_name: str,
    target_sequence_continuous: str,
    target_hit_start: int,
    target_hit_end: int,
    anno_id: str,
    anno_total: dict,
    entry_mnemo_name: str,
    entry_primary_accession: str,
    paired_position_res_hit: Optional[bool] = None,
    paired_anno_id: Optional[str] = "",
    paired_anno_total: Optional[dict] = None,
    donor_identity: Optional[float] = None) -> None:
    """
    Adds annotation data to transfer dictionary with position tracking.
    donor_identity: see _add_single_annotation (None = identity off).

    Core function for building transfer_dict structure. Handles both single and paired
    annotations, tracking positions, ranges, and relationships. Uses helper functions:
    - _add_single_annotation: Processes individual annotation entries
    - _update_annotation_ranges: Tracks continuous position ranges
    - _merge_adjacent_ranges: Combines overlapping ranges for storage

    Args:
        hit: Whether position matches between target/annotation
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        transfer_dict: Output dictionary being built
        target_*: Target sequence information
        anno_*: Annotation data (id, total dict)
        entry_*: Source entry identifiers
        paired_*: Optional paired annotation data

    The resulting structure: transfer_dict["DOMAIN"]["sequence_id"][target_name]["hit_intervals"][interval] = {
            sequence data,
            annotations data,
            conservations data,
            position mappings,
            annotations/continuous ranges
        }
    """
    def extract_additional_keys(anno_total: dict, multi_logger: Callable) -> dict:
        try:
            return {
            k: v for k, v in anno_total.items()
            if k not in ["type", "description", "count", "evidence",
            "target_position", "annot_position", "index_position",
            "paired_target_position", "annot_residue", "target_residue",
            "gapped_paired", "insert_column_paired", "paired_target_pos_unreachable"]}
        except AttributeError as ae:
            multi_logger("error", "TRANSFER_ANNOTS --- ADD_TO_TRANSFER_DICT --- AttributeError for Anno_Total %s", anno_total)
            multi_logger("error", "TRANSFER_ANNOTS --- ADD_TO_TRANSFER_DICT --- AttributeError: %s - target_name: %s, entry_mnemo_name: %s\n %s",
                        ae, target_name, entry_mnemo_name, traceback.format_exc())
            raise

    additional_keys = extract_additional_keys(anno_total, multi_logger)
    paired_target_position_str = anno_total.get("paired_target_position", "0")

    # Initialize transfer_dict structure if needed
    transfer_dict.setdefault("DOMAIN", {})
    transfer_dict["DOMAIN"].setdefault("sequence_id", {})

    if target_name not in transfer_dict["DOMAIN"]["sequence_id"]:
        transfer_dict["DOMAIN"]["sequence_id"][target_name] = {
            "hit_intervals": {}
        }
    interval_key = f"{target_hit_start}-{target_hit_end}"

    if interval_key not in transfer_dict["DOMAIN"]["sequence_id"][target_name]["hit_intervals"]:
        transfer_dict["DOMAIN"]["sequence_id"][target_name]["hit_intervals"][interval_key] = {
            "sequence": target_sequence_continuous,
            "length": len(target_sequence_continuous),
            "hit_start": target_hit_start,
            "hit_end": target_hit_end,
            "annotations": {"positions": {}, "indices": {"matches": {}, "misses": {}}},
            "conservations": {"positions": {}, "indices": {"matches": set(), "misses": set()}},
            "position_conversion": {
                "target_to_aln": {},
                "aln_to_target": {}
            },
            "annotation_ranges": {},
            "conservation_ranges": {}
        }

    # Process main annotation
    _add_single_annotation(
        hit=hit,
        transfer_dict=transfer_dict,
        target_name=target_name,
        interval_key=interval_key,
        anno_id=anno_id,
        anno_total=anno_total,
        entry_mnemo_name=entry_mnemo_name,
        entry_primary_accession=entry_primary_accession,
        additional_keys=additional_keys,
        donor_identity=donor_identity
    )

    # Process paired annotation if provided
    if all(v is not None for v in [paired_anno_id, paired_anno_total]) and paired_target_position_str.isdigit():
        paired_additional_keys = extract_additional_keys(paired_anno_total, multi_logger)

        _add_single_annotation(
            hit=paired_position_res_hit,
            transfer_dict=transfer_dict,
            target_name=target_name,
            interval_key=interval_key,
            anno_id=paired_anno_id,
            anno_total=paired_anno_total,
            entry_mnemo_name=entry_mnemo_name,
            entry_primary_accession=entry_primary_accession,
            additional_keys=paired_additional_keys,
            donor_identity=donor_identity
        )

def _record_donor_identity(entry: dict, entry_mnemo_name: str, donor_identity: float) -> None:
    """Records a supporting donor's identity on an annotation entry.

    essentials["best_identity"] is the highest identity among the donors counted in the entry (the donors behind
    essentials.count). entry["identity"] maps each of those donors to its highest identity (a donor aligned more
    than once is listed once); finalise_identity groups it by tier for the full level and drops it for summary.
    Both restart with the entry when a hit replaces earlier misses, as essentials.count and evidence do.
    """
    essentials = entry["essentials"]
    if essentials.get("best_identity") is None or donor_identity > essentials["best_identity"]:
        essentials["best_identity"] = donor_identity
    donors = entry.setdefault("identity", {})
    if entry_mnemo_name not in donors or donor_identity > donors[entry_mnemo_name]:
        donors[entry_mnemo_name] = donor_identity


def _new_rep(entry_primary_accession: str, entry_mnemo_name: str, donor_identity: Optional[float]) -> dict:
    """The representative of a new group (an evidence code, a paired position or an additional-key value), with
    the identity of the donor row that supplied it when identity is computed."""
    rep = {"rep_primary_accession": entry_primary_accession, "rep_mnemo_name": entry_mnemo_name, "count": 1}
    if donor_identity is not None:
        rep["identity"] = donor_identity
    return rep


def _update_rep(rep: dict, entry_primary_accession: str, entry_mnemo_name: str, donor_identity: Optional[float]) -> None:
    """Counts one more donor row in a group; with identity computed, the representative becomes this row's donor
    when it is strictly more identical than the current one (ties keep the one met first, as without identity)."""
    rep["count"] += 1
    if donor_identity is not None and donor_identity > rep.get("identity", -1.0):
        rep["rep_primary_accession"] = entry_primary_accession
        rep["rep_mnemo_name"] = entry_mnemo_name
        rep["identity"] = donor_identity


def _add_single_annotation(
    hit: bool,
    transfer_dict: dict,
    target_name: str,
    interval_key: str,
    anno_id: str,
    anno_total: dict,
    entry_mnemo_name: str,
    entry_primary_accession: str,
    additional_keys: dict,
    donor_identity: Optional[float] = None) -> None:
    """Processes single annotation entry for add_to_transfer_dict.

    Handles position tracking, evidence logging, paired relationships,
    and special annotation types (BINDING, ACT_SITE, etc).
    Called for both main and second pair (if applicable) annotations.

    donor_identity: this donor row's identity to the target's domain hit (alignment_identity), or None when
    identity is off. When given, essentials.best_identity and the entry's donor list are kept, and every
    representative (evidence codes, paired positions, additional keys) becomes the most identical donor row of
    its group instead of the first met, with that row's identity.
    """
    ranges_dict_key = "annotation_ranges"
    # Extract positions in target and annotated numbering - for early pair data
    target_position_str = anno_total.get("target_position", None)
    annot_position_str = anno_total.get("annot_position", None)
    index_position_str = anno_total.get("index_position", None)
    paired_target_position_str = anno_total.get("paired_target_position", None)

    # Information to use in basic populating
    evidence_value = anno_total.get("evidence", None)
    type_value = anno_total.get("type", None)
    description_value = anno_total.get("description", None)
    count_value = anno_total.get("count", None)
    annot_residue = anno_total.get("annot_residue", None)
    target_residue = anno_total.get("target_residue", None)

    # Moved out of the conditional below, because we'll track anno_id in annotations-indices-index_type
    # across the multiple annotations a single position may have.
    interval_dict = transfer_dict["DOMAIN"]["sequence_id"][target_name]["hit_intervals"][interval_key]

    # Initial setup for target position, including all references to it
    if target_position_str not in interval_dict["annotations"]["positions"]:
        interval_dict["annotations"]["positions"][target_position_str] = {}
        interval_dict["position_conversion"]["target_to_aln"][target_position_str] = index_position_str
        interval_dict["position_conversion"]["aln_to_target"][index_position_str] = target_position_str

    positions_dict = interval_dict["annotations"]["positions"][target_position_str]
    existing_entry = positions_dict.get(anno_id, None)
    existing_hit = existing_entry.get("hit") if existing_entry else None
    # The entry is rebuilt from scratch when a hit arrives where a miss was, so the
    # provenance recorded so far has to be carried over
    carried_provenance = existing_entry.get("provenance") if existing_entry else None

    # Handle index tracking first
    index_type = "matches" if hit else "misses"
    opposite_index = "misses" if hit else "matches"

    # Clean any existing 'misses' index entries if we're adding as hit
    if hit and existing_entry and not existing_hit:
        if target_position_str in interval_dict["annotations"]["indices"][opposite_index]:
            if anno_id in interval_dict["annotations"]["indices"][opposite_index][target_position_str]:
                interval_dict["annotations"]["indices"][opposite_index][target_position_str].remove(anno_id)
                if not interval_dict["annotations"]["indices"][opposite_index][target_position_str]:
                    del interval_dict["annotations"]["indices"][opposite_index][target_position_str]

    # Skip processing if we were adding as miss but match exists,
    # recording only that this donor supported the position
    if not hit and existing_hit:
        record_provenance(existing_entry, entry_mnemo_name, hit)
        return

    # Essentials initialization/update
    if not existing_entry or (hit and not existing_hit):
        positions_dict[anno_id] = {
            "essentials": {
                "type": type_value,
                "description": description_value or "",
                "count": count_value,
                "annot_residue": annot_residue,
                "target_residue": target_residue
            },
            "hit": hit,
            "provenance": carried_provenance or _blank_provenance()
        }
        positions_dict[anno_id].pop("evidence", None)
        positions_dict[anno_id].pop("paired_position", None)
        positions_dict[anno_id].pop("additional_keys", None)
    else:
        positions_dict[anno_id]["essentials"]["count"] += 1
        if hit:  # Update residues for subsequent hits
            positions_dict[anno_id]["essentials"].update({
                "annot_residue": annot_residue,
                "target_residue": target_residue
            })

    record_provenance(positions_dict[anno_id], entry_mnemo_name, hit)
    if donor_identity is not None:
        _record_donor_identity(positions_dict[anno_id], entry_mnemo_name, donor_identity)

    # Add to indices for the index_type
    if hit or not existing_entry:
        if target_position_str not in interval_dict["annotations"]["indices"][index_type]:
            interval_dict["annotations"]["indices"][index_type][target_position_str] = set()
        interval_dict["annotations"]["indices"][index_type][target_position_str].add(anno_id)

    update_position_ranges(
        interval_dict=interval_dict,
        target_position_str=target_position_str,
        ranges_dict_key=ranges_dict_key,
        range_id=anno_id
        )

    # Delimit when metadata should be added
    # For hits: Always accumulate
    # For misses: Only if no match present
    allow_metadata = hit or (not hit and not existing_hit)
    if allow_metadata:
        if evidence_value:
            if hit or (not hit and not existing_hit):
                if "evidence" not in positions_dict[anno_id]:
                    positions_dict[anno_id].setdefault("evidence", {})
                if evidence_value not in positions_dict[anno_id]["evidence"]:
                    positions_dict[anno_id]["evidence"][evidence_value] = _new_rep(
                        entry_primary_accession, entry_mnemo_name, donor_identity)
                else:
                    _update_rep(positions_dict[anno_id]["evidence"][evidence_value],
                                entry_primary_accession, entry_mnemo_name, donor_identity)

        if "paired_target_position" in anno_total:
            if hit or (not hit and not existing_hit):
                if "paired_position" not in positions_dict[anno_id]:
                    positions_dict[anno_id].setdefault("paired_position", {})
                if paired_target_position_str not in positions_dict[anno_id]["paired_position"]:
                    pair_info = _new_rep(entry_primary_accession, entry_mnemo_name, donor_identity)
                    # Possibly add gap or insert status to paired position
                    if anno_total.get("gapped_paired", False):
                        pair_info["gapped_target"] = True
                    elif anno_total.get("insert_column_paired", False):
                        pair_info["insert_column"] = True
                    elif anno_total.get("paired_target_pos_unreachable", False):
                        pair_info["unreachable_target"] = True
                    positions_dict[anno_id]["paired_position"][paired_target_position_str] = pair_info
                else:
                    _update_rep(positions_dict[anno_id]["paired_position"][paired_target_position_str],
                                entry_primary_accession, entry_mnemo_name, donor_identity)

        # Helps analyze annotations that, in their description,
        # relate positions in annotated sequence uniprot numbering.
        # Note that those with sequence ranges are a bit tricky yet, but I"ll leave it as is for now
        if type_value in ["CROSSLNK", "DISULFID", "MUTAGEN"] and description_value and re.search(r"\b[A-Z]-\d+", description_value):
            additional_keys["annot_position"] = annot_position_str

        if additional_keys and type_value in ["BINDING", "ACT_SITE", "CROSSLNK", "DISULFID", "MUTAGEN"]:
            if hit or (not hit and not existing_hit):
                if "additional_keys" not in positions_dict[anno_id]:
                    positions_dict[anno_id].setdefault("additional_keys", {})
                for key, value in additional_keys.items():
                    if key not in positions_dict[anno_id]["additional_keys"]:
                        positions_dict[anno_id]["additional_keys"][key] = {}
                    if value not in positions_dict[anno_id]["additional_keys"][key]:
                        positions_dict[anno_id]["additional_keys"][key][value] = _new_rep(
                            entry_primary_accession, entry_mnemo_name, donor_identity)
                    else:
                        _update_rep(positions_dict[anno_id]["additional_keys"][key][value],
                                    entry_primary_accession, entry_mnemo_name, donor_identity)

def update_position_ranges(interval_dict: dict, target_position_str: str, ranges_dict_key: str = "annotation_ranges", range_id: str = "") -> None:
    """Generic function for maintaining continuous position ranges.

    Args:
        interval_dict: Dictionary containing ranges data
        target_position_str: Position to process
        range_id: Identifier for the range group (annotation ID or conservation type)
        ranges_dict_key: Key for the ranges dictionary ("annotation_ranges" or "conservation_ranges")
    """
    position = int(target_position_str)
    ranges_dict = interval_dict[ranges_dict_key]

    if range_id not in ranges_dict and range_id:
        ranges_dict[range_id] = {
            "ranges": [(position, position)],
            "positions": {position}
        }
        return

    ranges = ranges_dict[range_id]["ranges"]
    positions = ranges_dict[range_id]["positions"]

    if position in positions:
        return

    positions.add(position)

    # Find appropriate range to merge with or create new
    for i, (start, end) in enumerate(ranges):
        if position == start - 1:
            ranges[i] = (position, end)
            merge_adjacent_ranges(ranges)
            return
        if position == end + 1:
            ranges[i] = (start, position)
            merge_adjacent_ranges(ranges)
            return
        if start <= position <= end:
            return

    # Position doesn't fit in existing ranges
    ranges.append((position, position))
    ranges.sort(key=lambda x: x[0])

def merge_adjacent_ranges(ranges: list) -> None:
    """Combines overlapping or consecutive position ranges.

    Helper for _update_annotation_ranges. Maintains sorted,
    non-overlapping ranges list by merging adjacent intervals.

    Args:
        ranges: List of position ranges to merge
    """
    if not ranges:
        return

    ranges.sort(key=lambda x: x[0])
    i = 0
    while i < len(ranges) - 1:
        current_end = ranges[i][1]
        next_start = ranges[i + 1][0]

        if current_end + 1 >= next_start:
            ranges[i] = (ranges[i][0], max(ranges[i][1], ranges[i + 1][1]))
            ranges.pop(i + 1)
        else:
            i += 1

def annotation_identity(annotation_dict: Dict[str, Any]) -> str:
    """The anno_id of a donor record: its type, plus " | " and its description when it has one. Reports group
    annotations by it, and processed_annotations keys use it, so that distinct records of one type at a donor
    position (other ligands, other mutations) are each transferred while an identical repeat is not (its evidence
    is joined to the first record's, see record_evidence)."""
    anno_type = annotation_dict["type"]
    anno_desc = annotation_dict.get("description", None)
    return f"{anno_type} | {anno_desc}" if anno_desc is not None else anno_type


def record_evidence(annotation_dict: Dict[str, Any], records_at_position: Optional[list]) -> Any:
    """The evidence of a donor record, joined with that of its identical repeats: the other records at the same donor
    position with the same anno_id and the same partner (paired_position). Such repeats are one feature of the donor
    (e.g. a ligand contact seen in several PDB entries, or once by similarity and once by experiment); the donor is
    counted once, so their evidence items are joined into one evidence string, in record order and without repeats,
    as UniProt lists every evidence of a feature. A record without repeats keeps its evidence as given. Records with
    the same anno_id but different partners are alternative pairs, not repeats."""
    own_evidence = annotation_dict.get("evidence", None)
    anno_id = annotation_identity(annotation_dict)
    partner = str(annotation_dict.get("paired_position", None))
    repeats = [record for record in (records_at_position or [])
               if isinstance(record, dict) and "type" in record and annotation_identity(record) == anno_id
               and str(record.get("paired_position", None)) == partner]
    if len(repeats) < 2 or not any(record is annotation_dict for record in repeats):
        return own_evidence
    items = []
    for record in repeats:
        evidence = record.get("evidence", None)
        evidence = evidence[0] if isinstance(evidence, list) and evidence else evidence
        if not evidence:
            continue
        for item in str(evidence).split(", "):
            item = item.strip()
            if item and item not in items:
                items.append(item)
    return ", ".join(items) if items else own_evidence


def select_paired_record(
    paired_annotations: list,
    anno_type: str,
    anno_id: str,
    caller_annot_pos_str: str) -> Optional[Dict[str, Any]]:
    """The record at a pair's partner position that belongs to the caller's pair: of the records of the caller's
    type there, one that points back to the caller's position with the caller's anno_id, else one that points back,
    else the first of that type (the choice made before records were told apart). None if the type is absent."""
    same_type = [annotation for annotation in paired_annotations if annotation["type"] == anno_type]
    if not same_type:
        return None
    pointing_back = [
        annotation for annotation in same_type
        if str(annotation.get("paired_position", "")) == caller_annot_pos_str
    ]
    for annotation in pointing_back:
        if annotation_identity(annotation) == anno_id:
            return annotation
    return pointing_back[0] if pointing_back else same_type[0]


#@measure_time_and_memory
#@profile
def make_anno_total_dict(
    good_eco_codes: list,
    entry_mnemo_name: str,
    annotation_dict: Dict[str, Any],
    counter_target_pos_str: str,
    counter_annot_pos_str: str,
    index: int,
    target_residue: str,
    logger: Optional[logging.Logger] = None, # DEBUGGING, delete in production
    entry_annotations: Optional[Dict[str, Any]] = None,
    caller_target_pos_str: Optional[str] = None) -> Dict[str, Any]:
    """
    Processes single or paired annotations into a format requested by
    process_annotation() and validate_paired_annotations() and sent for use in
    add_to_transfer_dict(). Handles evidence validation and extracts special fields for BINDING/ACT_SITE types.

    Args:
        good_eco_codes: List of valid evidence codes to filter by
        entry_*: Source entry identifiers and annotations
        annotation_dict: Raw annotation data to process
        counter_*: Current positions in target/annotation sequences
        index: Position in alignment
        target_residue: Target sequence residue at current position
        logger: Logger object for info and debug messages
        caller_target_pos_str: For paired annotations, caller's target position

    Returns:
        dict: Processed annotation data containing:
            - annotation: Original annotation dict
            - anno_type: Annotation type string
            - anno_id: Unique identifier (type + | + description)
            - anno_total: Processed data for add_to_transfer_dict()
            - paired_annot_pos_str: Paired position if applicable
    """
    anno_type = ""
    anno_id = ""
    anno_total = None
    annotation = annotation_dict

    # DEBUGGING, still keeping logger and entry_annotations for now, will DELETE in PRODUCTION!
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(f"TRANSFER_ANNOTS --- MAKE_ANNO --- Annotation Dict: {annotation_dict}")
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(f"TRANSFER_ANNOTS --- MAKE_ANNO --- Entry Annotations List: {entry_annotations.get(counter_annot_pos_str)}")
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(f"TRANSFER_ANNOTS --- MAKE_ANNO --- Good ECO codes : {good_eco_codes}")

    paired_annot_pos_str = annotation.get("paired_position", None)
    anno_type = annotation["type"]
    anno_desc = annotation.get("description", None)
    anno_id = annotation_identity(annotation)
    anno_count = 1
    anno_evidence = {entry_mnemo_name: record_evidence(
        annotation, (entry_annotations or {}).get(counter_annot_pos_str))}
    annot_residue = annotation.get("aminoacid", None)

    if anno_evidence[entry_mnemo_name] and good_eco_codes:
        if isinstance(anno_evidence[entry_mnemo_name], list):
            evidence_string = anno_evidence[entry_mnemo_name][0]
        else:
            evidence_string = anno_evidence[entry_mnemo_name]
        evidence_items = evidence_string.split(', ')
        valid_evidence_items = []
        for item in evidence_items:
            code, _, _ = item.strip().partition('|')  # Split by the first occurrence of '|'
            if code.strip() in good_eco_codes:
                valid_evidence_items.append(item.strip())  # Preserve the whole item if the code is valid
        anno_evidence[entry_mnemo_name] = ', '.join(valid_evidence_items)

    if anno_evidence[entry_mnemo_name]:
        anno_total = {
            "type": anno_type,
            "description": anno_desc,
            "count": anno_count,
            "evidence": anno_evidence[entry_mnemo_name],
            "target_position": counter_target_pos_str,
            "annot_position": counter_annot_pos_str,
            "index_position": str(index),
            "annot_residue": annot_residue,
            "target_residue": target_residue,
            # Paired annotation flags
            "gapped_paired": False,
            "insert_column_paired": False,
            "paired_target_pos_unreachable": False
        }
        if paired_annot_pos_str and caller_target_pos_str:
            anno_total["paired_target_position"] = caller_target_pos_str
        # Changed to include ACT_SITE, because of ligand_ccd_id in BioLiP sourced annotations
        if anno_type in ["BINDING", "ACT_SITE"]:
            keys_to_exclude = {"type", "description", "count", "evidence",
                               "paired_position", "aminoacid", "entry"}
            for key, value in annotation.items():
                if key not in keys_to_exclude:
                    anno_total[key] = value

    return {
        "annotation": annotation,
        "anno_type": anno_type,
        "anno_id": anno_id,
        "anno_total": anno_total,
        "paired_annot_pos_str": paired_annot_pos_str
        }

#@measure_time_and_memory
#@profile
def process_annotation(
    res_hit: bool,
    logger: logging.Logger,
    multi_logger: Callable,
    good_eco_codes: list,
    entry_mnemo_name: str,
    target_name: str,
    target_hit_start: int,
    target_hit_end: int,
    annotation_dict: Dict[str, Any],
    entry_annotations: Dict[str, Any],
    transfer_dict: dict,
    target_sequence: str,
    offset_start: int,
    offset_end: int,
    annot_sequence: str,
    counter_target_pos_str: str,
    counter_annot_pos_str: str,
    index: int,
    target_residue: str,
    processed_annotations: set,
    annotation_key: tuple,
    donor_identity: Optional[float] = None
) -> None:
    """
    Directs annotations to preview if we should add them to transfer_dict by calling make_anno_total_dict()
    returning anno_total containing type, description, count, evidence, target/annot/index positions
    and target/annot residue data. If so, call add_to_transfer_dict().
    We may also add paired position information in much the same way, if it hits
    (map_and_filter_annot_pos() attempts to validate_paired_positions()).

    Args:
        res_hit: Whether current position matches
        logger: Logger object for debug and info messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        good_eco_codes: Valid evidence codes
        entry_*: Source entry data (name, annotations)
        target_*: Target data (name, start, end, sequence, residue)
        annotation_*: Current annotation info (dict, key)
        transfer_dict: Output dictionary for results
        offset_*: Alignment boundaries
        annot_sequence: Source sequence data
        counter_*: Position strings being processed
        index: Current position in alignment/column
        processed_annotations: Set of handled annotations
    """
    result_dict = make_anno_total_dict(
        good_eco_codes=good_eco_codes,
        entry_mnemo_name=entry_mnemo_name,
        annotation_dict=annotation_dict,
        counter_target_pos_str=counter_target_pos_str,
        counter_annot_pos_str=counter_annot_pos_str,
        index=index,
        target_residue=target_residue,
        logger=logger, # Delete in production
        entry_annotations=entry_annotations
    )
    annotation = result_dict["annotation"]
    anno_type = result_dict["anno_type"]
    anno_id = result_dict["anno_id"]
    anno_total = result_dict["anno_total"]
    paired_annot_pos_str = result_dict["paired_annot_pos_str"]

    if anno_total:
        entry_primary_accession = annotation.get("entry", None)
        target_sequence_continuous = continuous_sequence(target_sequence)
        if anno_type in ["DISULFID", "CROSSLNK", "SITE", "BINDING"] and paired_annot_pos_str is not None:
            paired_annotations = entry_annotations.get(paired_annot_pos_str, [])
            paired_annotation_dict = select_paired_record(
                paired_annotations=paired_annotations,
                anno_type=anno_type,
                anno_id=anno_id,
                caller_annot_pos_str=counter_annot_pos_str
            )
            if paired_annotation_dict:
                paired_position_res_hit, paired_result_dict = map_and_filter_annot_pos(
                    logger=logger,
                    multi_logger=multi_logger,
                    good_eco_codes=good_eco_codes,
                    target_sequence=target_sequence,
                    target_name=target_name,
                    target_hit_start=target_hit_start,
                    target_hit_end=target_hit_end,
                    offset_start=offset_start,
                    offset_end=offset_end,
                    annot_sequence=annot_sequence,
                    entry_mnemo_name=entry_mnemo_name,
                    entry_annotations=entry_annotations,
                    transfer_dict=transfer_dict,
                    processed_annotations=processed_annotations,
                    paired_annot_pos_str=paired_annot_pos_str,
                    caller_target_pos_str=counter_target_pos_str,
                    paired_annotation_dict=paired_annotation_dict
                )
                if paired_result_dict.get("gapped_paired", False):
                    # Gapped paired position, will only add caller position
                    # in add_to_transfer_dict(), mentioning the missing paired
                    anno_total["gapped_paired"] = True
                    paired_anno_total = None
                    paired_anno_id = None
                    paired_target_position_str = "0"
                elif paired_result_dict.get("insert_column_paired", False):
                    # Insert column in paired position, will only add caller position
                    # in add_to_transfer_dict(), mentioning the missing paired
                    anno_total["insert_column_paired"] = True
                    paired_anno_total = None
                    paired_anno_id = None
                    paired_target_position_str = "0"
                elif paired_result_dict.get("paired_target_pos_unreachable", False):
                    # A position counter hit target sequence's end before a match state column
                    # was found, so we'll add caller position and mention the missing paired
                    anno_total["paired_target_pos_unreachable"] = True
                    paired_anno_total = None
                    paired_anno_id = None
                    paired_target_position_str = "0"
                else:
                    paired_anno_total = paired_result_dict.get("anno_total", None)
                    if paired_anno_total is None:
                        # The partner's record kept no evidence under good_eco_codes: the caller is added
                        # alone, as when the partner position holds no record of its type
                        paired_position_res_hit = False
                        paired_anno_id = None
                        paired_target_position_str = "0"
                    else:
                        paired_anno_id = paired_result_dict["anno_id"]
                        paired_target_position_str = paired_anno_total.get("target_position", "0")
            else:
                paired_position_res_hit = False
                paired_anno_total = None
                paired_anno_id = None
                paired_target_position_str = "0"
            anno_total["paired_target_position"] = paired_target_position_str
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug(
                    f"TRANSFER_ANNOTS --- PROCESS_ANNOT --- Paired Position Valid (Present in Entry Annotations) with "
                    f"target---caller_pos-hit_status-paired_pos-hit_status {target_name}---{counter_target_pos_str}-{res_hit}-"
                    f"{paired_target_position_str}-{paired_position_res_hit} and "
                    f"annotated {entry_mnemo_name}"
                )
            try:
                add_to_transfer_dict(
                    hit=res_hit,
                    multi_logger=multi_logger,
                    transfer_dict=transfer_dict,
                    target_name=target_name,
                    target_sequence_continuous=target_sequence_continuous,
                    target_hit_start=target_hit_start,
                    target_hit_end=target_hit_end,
                    anno_id=anno_id,
                    anno_total=anno_total,
                    entry_mnemo_name=entry_mnemo_name,
                    entry_primary_accession=entry_primary_accession,
                    paired_position_res_hit=paired_position_res_hit,
                    paired_anno_id=paired_anno_id,
                    paired_anno_total=paired_anno_total,
                    donor_identity=donor_identity,
                )
                processed_annotations.add(annotation_key)
                # The partner's key names its own record, so that the record is not processed again as a caller;
                # with no partner record, the caller's anno_id stands in (the key then holds target position "0")
                paired_key_id = (annotation_identity(paired_annotation_dict) if paired_annotation_dict
                                 else anno_id)
                if anno_total["gapped_paired"]:
                    paired_annotation_key = (
                        entry_mnemo_name,
                        target_name,
                        paired_annot_pos_str,
                        paired_target_position_str,
                        paired_key_id,
                        "gapped_target_position"
                    )
                elif anno_total["insert_column_paired"]:
                    paired_annotation_key = (
                        entry_mnemo_name,
                        target_name,
                        paired_annot_pos_str,
                        paired_target_position_str,
                        paired_key_id,
                        "insert_column"
                    )
                elif anno_total["paired_target_pos_unreachable"]:
                    paired_annotation_key = (
                        entry_mnemo_name,
                        target_name,
                        paired_annot_pos_str,
                        paired_target_position_str,
                        paired_key_id,
                        "paired_target_pos_unreachable"
                    )
                else:
                    paired_annotation_key = (
                        entry_mnemo_name,
                        target_name,
                        paired_annot_pos_str,
                        paired_target_position_str,
                        paired_key_id,
                        "match_column"
                    )
                processed_annotations.add(paired_annotation_key)
                log_base = (
                    f"TRANSFER_ANNOTS --- PROCESS_ANNOT --- SUCCESS - ROUTE: Paired - "
                    f"Added to transfer_dict for target {target_name} and "
                    f"annotated {entry_mnemo_name} at target_caller {counter_target_pos_str}"
                )
                if paired_anno_total:
                    if logger.isEnabledFor(logging.DEBUG):
                        logger.debug(
                            f"{log_base} with paired {paired_target_position_str} --- "
                            f"Caller-paired positions: {counter_annot_pos_str}-{paired_anno_total['annot_position']} --- "
                            f"ORIGIN: Type {anno_type} and Evidence {anno_total['evidence']}"
                        )
                else:
                    if logger.isEnabledFor(logging.DEBUG):
                        logger.debug(
                            f"{log_base} --- No valid paired annotation found at position {paired_annot_pos_str} --- "
                            f"ORIGIN: Type {anno_type} and Evidence {anno_total['evidence']}"
                        )
            except Exception as e:
                multi_logger("error",
                "TRANSFER_ANNOTS --- PROCESS_ANNOT --- FAILURE - ROUTE: Paired - Error in add_to_transfer_dict: %s", e)
                traceback.print_exc()
                raise
        else:
            add_to_transfer_dict(
                hit=res_hit,
                multi_logger=multi_logger,
                transfer_dict=transfer_dict,
                target_name=target_name,
                target_sequence_continuous=target_sequence_continuous,
                target_hit_start=target_hit_start,
                target_hit_end=target_hit_end,
                anno_id=anno_id,
                anno_total=anno_total,
                entry_mnemo_name=entry_mnemo_name,
                entry_primary_accession=entry_primary_accession,
                donor_identity=donor_identity
            )
            processed_annotations.add(annotation_key)
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug(
                    f"TRANSFER_ANNOTS --- PROCESS_ANNOT --- SUCCESS - ROUTE: Single - "
                    f"Added to transfer_dict for target {target_name} and "
                    f"annotated {entry_mnemo_name} at target {counter_target_pos_str} and "
                    f"annotated {counter_annot_pos_str} --- ORIGIN: Type {anno_type} and "
                    f"Evidence {anno_total['evidence']}"
                )
    else:
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(
                f"TRANSFER_ANNOTS --- PROCESS_ANNOT --- FAILURE - ROUTE: Single - "
                f"Anno Total was None for target {target_name} and annotated {entry_mnemo_name} "
                f"at target {counter_target_pos_str} and annotated {counter_annot_pos_str} "
                f"--- ORIGIN: No evidence of desired type"
            )
        # No key is added: a later record with the same anno_id at this position, whose evidence passes
        # good_eco_codes, must still be transferred

#@measure_time_and_memory
#@profile
def validate_paired_annotations(
    logger: logging.Logger,
    good_eco_codes: list,
    target_sequence: str,
    target_name: str,
    target_hit_start: int,
    target_hit_end: int,
    offset_start: int,
    offset_end: int,
    annot_sequence: str,
    entry_mnemo_name: str,
    paired_annotation_dict: Dict[str, Any],
    entry_annotations: Dict[str, Any],
    counter_target_pos: Optional[None],
    counter_annot_pos: Optional[None],
    paired_annot_pos_str: str,
    caller_target_pos_str: str,
    processed_annotations: set
) -> tuple[bool, dict]:
    """
    Validates the 2nd member of a paired position by checking
    if the target paired annot position from caller is a valid match.
    Success and failure both mean adding the annotation to the transfer dictionary
    in the process_annotation parent function, difference lies in where (match | miss).
    The caller_target_pos_str is the first member of the pair in the target sequence,
    and, if it was a gap, the paired result dict will have a key "gapped_paired" set to True,
    used in adding to transfer_dict to track this failure.

    Args:
        logger: Process logging handler
        good_eco_codes: Valid evidence codes
        target_*: Target sequence data (sequence, name, hit boundaries)
        offset_*: Alignment boundaries (start, end)
        annot_*: Source annotation data (sequence, entry name)
        paired_*: Paired position info (annotation dict, position str)
        entry_annotations: Position-based annotation dictionary
        counter_*: Current positions in sequences
        caller_target_pos_str: ideally first position (or second if the former was a gap in target_sequence) of pair in target_sequence
        processed_annotations: Set of handled annotations

    Returns:
        tuple: (match_status, paired_result_dict)
    """
    earlier_annotation_key_gapped = (
        entry_mnemo_name,
        target_name,
        paired_annot_pos_str,
        "0",
        annotation_identity(paired_annotation_dict),
        "gapped_target_position"
    )

    earlier_annotation_key_insert = (
        entry_mnemo_name,
        target_name,
        paired_annot_pos_str,
        "0",
        annotation_identity(paired_annotation_dict),
        "insert_column"
    )

    has_gap_in_first_pos = earlier_annotation_key_gapped in processed_annotations
    first_pos_in_insert_col = earlier_annotation_key_insert in processed_annotations

    paired_result_dict = {
        "gapped_paired": has_gap_in_first_pos,
        "insert_column_paired": first_pos_in_insert_col,
        "paired_target_pos_unreachable": False
    }

    paired_position_res_hit = False

    # Paired pos. came earlier than caller, and paired was a gap in target_sequence
    # or located in an insert column - Sent to processed_annotations(),
    # and previously flagged in validate_annotations()
    if has_gap_in_first_pos or first_pos_in_insert_col:
        return paired_position_res_hit, paired_result_dict

    paired_annot_pos_int = int(paired_annot_pos_str)

    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            f"TRANSFER_ANNOTS --- VAL_PAIRED --- Running for target "
            f"{target_name}/{target_hit_start}-{target_hit_end}"
            f"and annotated {entry_mnemo_name}/{offset_start}-{offset_end} -"
            f"Target Caller Position {caller_target_pos_str}"
            f"and Paired Annot Position {paired_annot_pos_str}"
        )

    for index, counter_annot_pos, counter_target_pos, char_annot, char_target in iterate_aligned_sequences(
        source_sequence=annot_sequence,
        target_sequence=target_sequence,
        source_start=offset_start,
        target_start=target_hit_start,
        source_end=offset_end,
        target_end=target_hit_end
        ):
        if counter_annot_pos is None:
            continue

        if counter_annot_pos == paired_annot_pos_int:
            if char_annot.islower() or char_target.islower():
                paired_result_dict["insert_column_paired"] = True
                return paired_position_res_hit, paired_result_dict

        if counter_annot_pos == paired_annot_pos_int and counter_target_pos is None:
            paired_result_dict["gapped_paired"] = True
            return paired_position_res_hit, paired_result_dict

        if counter_annot_pos == paired_annot_pos_int and counter_target_pos is not None:
            counter_target_pos_str = str(counter_target_pos)

            # DEBUGGING INFO
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug("\n TRANSFER_ANNOTS--- VAL_PAIRED --- Helpful Info for paired match | miss \n")
                start_index = max(0, index - 3)
                end_index = min(len(annot_sequence), index + 4)
                annot_window = annot_sequence[start_index:end_index]
                target_window = target_sequence[start_index:end_index]
                logger.debug(f"TRANSFER_ANNOTS --- VAL_PAIRED --- Counter Tar Pos {counter_target_pos_str} and residue {target_sequence[index]} + Counter annot Pos (annotated) {str(counter_annot_pos)} and residue {annot_sequence[index]}")
                logger.debug(f"TRANSFER_ANNOTS --- VAL_PAIRED --- Annot Window: {annot_window} + Target Window: {target_window}")

            paired_target_residue = target_sequence[index]
            paired_position_res_hit = bool(char_target == char_annot)

            paired_result_dict.update(make_anno_total_dict(
                good_eco_codes=good_eco_codes,
                entry_mnemo_name=entry_mnemo_name,
                annotation_dict=paired_annotation_dict,
                counter_target_pos_str=counter_target_pos_str, # kinda paired_target_pos_str
                counter_annot_pos_str=paired_annot_pos_str,
                index=index,
                target_residue=paired_target_residue,
                logger=logger, # Delete in production
                entry_annotations=entry_annotations,
                caller_target_pos_str=caller_target_pos_str,
            ))

            return paired_position_res_hit, paired_result_dict

        if counter_target_pos == target_hit_end or counter_annot_pos == offset_end:
            break

    paired_result_dict["paired_target_pos_unreachable"] = True
    return paired_position_res_hit, paired_result_dict

#@measure_time_and_memory
#@profile
def validate_annotations(
    logger: logging.Logger,
    multi_logger: Callable,
    good_eco_codes: list,
    target_sequence: str,
    target_name: str,
    target_hit_start: int,
    target_hit_end: int,
    offset_start: int,
    offset_end: int,
    annot_sequence: str,
    entry_mnemo_name: str,
    entry_annotations: Dict[str, Any],
    transfer_dict: dict,
    processed_annotations: set,
    counter_target_pos: None,
    counter_annot_pos: None,
    donor_identity: Optional[float] = None) -> None:
    """
    Iterate on both annotated and target sequences to find columns where the annotated sequence has annotations. See if the residue at target sequence is the same as the one on the annotated sequence, storing the result in a boolean "res_hit".
    Regardless of hit, send to process_annotation, granted that processed_annotations does not contain the annotation key (entry_mnemo_name, target_name, counter_annot_pos_str, counter_target_pos_str and the record's anno_id, from annotation_identity), avoiding reprocessing. Keying on the anno_id rather than the type transfers every distinct record at a donor position (other ligands, other mutations) once each.

    Args:
        logger: Logger object for debug and info messages
        multi_logger: Callable for logging to multiple loggers - use for warning+ level
        good_eco_codes: List of valid evidence codes
        target_*: Target sequence info (sequence, name, start, end)
        offset_*: Alignment offset positions (start, end)
        annot_sequence: Annotation/source sequence
        entry_mnemo_name: Source entry mnemonic name
        entry_annotations: Dictionary of positional annotations in source
        transfer_dict: Output dictionary for storing results
        processed_annotations: Set of already handled annotations
        counter_*: Current position counters (target, annot)
    """
    annotated_annot_pos_list = [int(key) for key in entry_annotations.keys() if key != "0"]
    if not any(pos in range(offset_start, offset_end + 1) for pos in annotated_annot_pos_list):
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(f"TRANSFER_ANNOTS --- VAL_ANNOTS --- No annotations found for target {target_name} and annotated {entry_mnemo_name} in offset range {offset_start}-{offset_end}")
        return
    failure_target_pos = "0"

    for index, counter_annot_pos, counter_target_pos, char_annot, char_target in iterate_aligned_sequences(
        source_sequence=annot_sequence,
        target_sequence=target_sequence,
        source_start=offset_start,
        target_start=target_hit_start,
        source_end=offset_end,
        target_end=target_hit_end):

        if counter_target_pos == target_hit_end and counter_annot_pos:
            # Check if there are any remaining paired annotations
            remaining_positions = [
                pos for pos in entry_annotations.keys()
                if pos != "0" and int(pos) > counter_annot_pos
            ]
            for pos in remaining_positions:
                for annotation_dict in entry_annotations[pos]:
                    anno_type = annotation_dict.get("type", None)
                    paired_annot_pos_str = annotation_dict.get("paired_position", None)
                    if anno_type in ["DISULFID", "CROSSLNK", "SITE", "BINDING"] and paired_annot_pos_str is not None:
                        unreachable_key = (
                            entry_mnemo_name,
                            target_name,
                            pos,
                            failure_target_pos,
                            annotation_identity(annotation_dict),
                            "paired_target_pos_unreachable"
                        )
                        processed_annotations.add(unreachable_key)
            break

        if counter_annot_pos is None:
            continue

        counter_annot_pos_str = str(counter_annot_pos)

        if char_annot.islower() or char_target.islower():
            if counter_annot_pos_str in entry_annotations:
                for annotation_dict in entry_annotations[counter_annot_pos_str]:
                    anno_type = annotation_dict.get("type", None)
                    paired_annot_pos_str = annotation_dict.get("paired_position", None)
                    if anno_type in ["DISULFID", "CROSSLNK", "SITE", "BINDING"] and paired_annot_pos_str is not None:
                        insert_col_annotation_key = (
                            entry_mnemo_name,
                            target_name,
                            counter_annot_pos_str,
                            failure_target_pos,
                            annotation_identity(annotation_dict),
                            "insert_column"  # Field to track insert col. failures
                        )
                        processed_annotations.add(insert_col_annotation_key)
                continue

        if counter_annot_pos_str in entry_annotations and counter_target_pos is None:
            for annotation_dict in entry_annotations[counter_annot_pos_str]:
                anno_type = annotation_dict.get("type", None)
                paired_annot_pos_str = annotation_dict.get("paired_position", None)
                if anno_type in ["DISULFID", "CROSSLNK", "SITE", "BINDING"] and paired_annot_pos_str is not None:
                    gapped_annotation_key = (
                        entry_mnemo_name,
                        target_name,
                        counter_annot_pos_str,
                        failure_target_pos,
                        annotation_identity(annotation_dict),
                        "gapped_target_position" # Field to track gapped target failures
                    )
                    processed_annotations.add(gapped_annotation_key)
            continue

        if counter_annot_pos_str in entry_annotations:
            counter_target_pos_str = str(counter_target_pos)

            # DEBUGGING INFO
            if logger.isEnabledFor(logging.DEBUG):
                logger.debug(f"TRANSFER_ANNOTS--- VAL_ANNOTS --- Helpful Info for Single/Caller Annotation Match \n NAMES: target {target_name} and annot {entry_mnemo_name} \n POSITIONS: target {counter_target_pos_str} and annot {counter_annot_pos_str} \n")
                start_index = max(0, index - 3)
                end_index = min(len(annot_sequence), index + 4)
                annot_window = annot_sequence[start_index:end_index]
                target_window = target_sequence[start_index:end_index]
                logger.debug(f"TRANSFER_ANNOTS --- VAL_ANNOTS --- Counter annot Pos {counter_annot_pos_str} and residue {annot_sequence[index]} + Counter Tar Pos {str(counter_target_pos)} and residue {target_sequence[index]}")
                logger.debug(f"TRANSFER_ANNOTS --- VAL_ANNOTS --- Annot Window: {annot_window} + Target Window: {target_window}")

            target_residue = target_sequence[index]
            res_hit = bool(char_target == char_annot)
            for annotation_dict in entry_annotations[counter_annot_pos_str]:
                anno_type = annotation_dict.get("type", None)
                match_annotation_key = (
                    entry_mnemo_name,
                    target_name,
                    counter_annot_pos_str,
                    counter_target_pos_str,
                    annotation_identity(annotation_dict),
                    "match_column" # Field to track match successes
                )
                if match_annotation_key in processed_annotations:
                    continue
                try:
                    process_annotation(
                        res_hit=res_hit,
                        logger=logger,
                        multi_logger=multi_logger,
                        good_eco_codes=good_eco_codes,
                        entry_mnemo_name=entry_mnemo_name,
                        target_name=target_name,
                        target_hit_start=target_hit_start,
                        target_hit_end=target_hit_end,
                        annotation_dict=annotation_dict,
                        entry_annotations=entry_annotations,
                        transfer_dict=transfer_dict,
                        target_sequence=target_sequence,
                        offset_start=offset_start,
                        offset_end=offset_end,
                        annot_sequence=annot_sequence,
                        counter_target_pos_str=counter_target_pos_str,
                        counter_annot_pos_str=counter_annot_pos_str,
                        index=index,
                        target_residue=target_residue,
                        processed_annotations=processed_annotations,
                        annotation_key=match_annotation_key,
                        donor_identity=donor_identity
                    )
                except Exception as e:
                    multi_logger("error", "TRANSFER_ANNOTS --- VAL_ANNOTS --- Downstream error in process_annotation: %s", e)
                    traceback.print_exc()
                    raise


def summarise_transfer(transfer_dict: dict) -> Counter:
    """Count what a family's transfer produced, for the INFO summary line: targets, hit intervals, annotations
    transferred (hits and misses), and GO similarity values computed or without data (null).

    Args:
        transfer_dict: The family's transfer dictionary as passed to write_reports
            ({"domain": {pfam_id: {"sequence_id": {target: {"hit_intervals": ...}}}}})

    Returns:
        Counter: targets, intervals, annotations, hits, misses, go_computed, go_without_data
    """
    counts = Counter()
    sequences = {}
    for domain_data in ((transfer_dict or {}).get("domain") or {}).values():
        sequences.update((domain_data or {}).get("sequence_id") or {})
    counts["targets"] = len(sequences)
    for sequence in sequences.values():
        for interval in ((sequence or {}).get("hit_intervals") or {}).values():
            counts["intervals"] += 1
            positions = ((interval or {}).get("annotations") or {}).get("positions") or {}
            for annotations_at_position in positions.values():
                for entry in annotations_at_position.values():
                    counts["annotations"] += 1
                    hit = entry.get("hit")
                    counts["hits" if (any(hit.values()) if isinstance(hit, dict) else hit) else "misses"] += 1
                    for donor_go in (entry.get("GO") or {}).values():
                        for key in ("wang_sem_sim_bma_bp", "wang_sem_sim_bma_mf"):
                            if key in donor_go:
                                counts["go_computed" if donor_go[key] is not None else "go_without_data"] += 1
    return counts

class FamilyReportWriter:
    """Writes <output_dir>/<pfam_id>/<pfam_id>_report.json one target at a time, with the same text that
    json.dump({"domain_id": pfam_id, "sequences": {target: data, ...}}, file, indent=4) gives for the whole family,
    so that the family does not have to be held in memory at once. The file is opened at the first target."""

    def __init__(self, output_dir: str):
        self.output_dir = output_dir
        self.pfam_id = None
        self.file = None
        self.targets = 0

    def add(self, pfam_id: str, target_name: str, target_data) -> None:
        if self.file is None:
            self.pfam_id = pfam_id
            os.makedirs(os.path.join(self.output_dir, pfam_id), exist_ok=True)
            self.file = open(os.path.join(self.output_dir, pfam_id, pfam_id + "_report.json"), "w", encoding="utf-8")
            self.file.write('{\n    "domain_id": ' + json.dumps(pfam_id) + ',\n    "sequences": {')
        elif pfam_id != self.pfam_id:
            raise ValueError(f"FamilyReportWriter: {pfam_id} added to the report of {self.pfam_id}")
        # json.dumps escapes every newline inside strings, so each raw newline is the layout's, indented 2 levels
        value = json.dumps(target_data, indent=4).replace("\n", "\n        ")
        self.file.write(("," if self.targets else "") + "\n        " + json.dumps(target_name) + ": " + value)
        self.targets += 1

    def close(self) -> None:
        if self.file is not None:
            self.file.write(("\n    }" if self.targets else "}") + "\n}")
            self.file.close()
            self.file = None


def _target_of_line(line: str) -> Optional[str]:
    """The target a line of the hmmalign alignment belongs to (its sequence line or its #=GR line), as
    extract_target_info_from_hmmalign names it; None for donor, header and other annotation lines."""
    if "target/" not in line:
        return None
    if line.startswith("#=GR"):
        parts = line.split()
        return parts[1].split("target/")[0] if len(parts) > 1 else None
    if line.startswith("#"):
        return None
    return line.split("target/")[0].strip()


def target_groups(hmmalign_lines, chunk_intervals: int) -> list:
    """Splits the alignment's targets, in the order they first appear, into groups of at most chunk_intervals hit
    intervals (the "start-end" keys of extract_target_info_from_hmmalign). A target's intervals are never split: a
    target with more than chunk_intervals forms a group of its own. Returns [{"targets": [names], "intervals": n}];
    one group (or none, without targets) when chunk_intervals is 0 or the family has no more intervals than it."""
    lines = hmmalign_lines.splitlines() if isinstance(hmmalign_lines, str) else (hmmalign_lines or [])
    intervals = {}
    for line in lines:
        target_name = _target_of_line(line)
        if target_name is None or line.startswith("#"):
            continue
        intervals.setdefault(target_name, set())
        parts = line.split("target/")[1].strip().split()
        if len(parts) >= 2 and "/" in parts[0]:
            intervals[target_name].add(parts[0].split("/")[1])
    total = sum(len(keys) for keys in intervals.values())
    if not intervals:
        return []
    if chunk_intervals == 0 or total <= chunk_intervals:
        return [{"targets": list(intervals), "intervals": total}]
    groups = []
    for target_name, keys in intervals.items():
        if groups and groups[-1]["intervals"] + len(keys) <= chunk_intervals:
            groups[-1]["targets"].append(target_name)
            groups[-1]["intervals"] += len(keys)
        else:
            groups.append({"targets": [target_name], "intervals": len(keys)})
    return groups


def lines_for_targets(hmmalign_lines: list, targets: set) -> list:
    """The alignment's lines without the other targets' lines: every header, donor and column annotation line, and
    the sequence and #=GR lines of the given targets. The columns are unchanged, so each row is aligned as before."""
    kept = []
    for line in hmmalign_lines:
        target_name = _target_of_line(line)
        if target_name is None or target_name in targets:
            kept.append(line)
    return kept


def transfer_target_group(
    domain_logger: logging.Logger,
    multi_logger: Callable,
    hmmalign_lines: list,
    annotations: dict,
    good_eco_codes: list,
    identity_detail: str,
    min_donor_identity: float,
    pfam_id: str,
    conservations_filepath: str,
    annotations_filepath: str,
    output_dir: str,
    resource_dir: str,
    pfam_interpro_map_filepath: str,
    extras_merged: bool,
) -> dict:
    """Transfers the family's annotations to the targets in hmmalign_lines (the whole alignment, or the lines of
    one group of its targets with every donor line, lines_for_targets) and returns the improved transfer dictionary,
    identity finalised, ready for write_reports."""
    try:
        annotations_mode = annotations != {"sequence_id": {}}
        if not annotations_mode:
            # CONSERVATIONS ONLY PATH
            domain_logger.info("TRANSFER_ANNOTS --- MAIN --- No annotations file found - proceeding with conservations-only mode")
            transfer_dict = setup_for_conservations_only(domain_logger, multi_logger, hmmalign_lines, pfam_id)
        else:
            # ANNOTATIONS + CONSERVATIONS PATH
            domain_logger.debug("TRANSFER_ANNOTS --- MAIN --- Anno. + Cons. mode - Good ECO Codes to Filter by %s", good_eco_codes)
            transfer_dict = find_and_map_annots(domain_logger, multi_logger, hmmalign_lines, annotations, good_eco_codes,
                                                identity_detail=identity_detail,
                                                min_donor_identity=min_donor_identity)
        if annotations_mode:
            # The annotations mode only keeps the intervals some donor annotation reaches, while the
            # conservations-only mode keeps every interval in the alignment. Union of both, so that every
            # domain hit gets a report: the intervals no annotation reaches keep their conservations, whether
            # the family's donors come from its seed, from the extras or from both.
            base_dict = setup_for_conservations_only(
                domain_logger, multi_logger, hmmalign_lines, pfam_id)
            if base_dict:
                base_seqs = base_dict[pfam_id]["sequence_id"]
                obtained = ((transfer_dict.get(pfam_id) or transfer_dict.get("DOMAIN") or {}).get("sequence_id")
                            or {}) if transfer_dict else {}
                reused = 0
                for t_name, t_body in obtained.items():
                    destination = base_seqs.setdefault(t_name, {"hit_intervals": {}})
                    for iv_key, iv_dict in (t_body.get("hit_intervals") or {}).items():
                        destination["hit_intervals"][iv_key] = iv_dict
                        reused += 1
                n_base = sum(len(v.get("hit_intervals") or {})
                             for v in base_seqs.values())
                domain_logger.info(
                    "TRANSFER_ANNOTS --- MAIN --- %s: %d intervals in total, %d reached by an annotation "
                    "(the others keep their conservations)", pfam_id, n_base, reused)
                transfer_dict = base_dict

        if transfer_dict and identity_detail != "off":
            attach_closest_donors(transfer_dict, pfam_id,
                                  closest_donors(domain_logger, multi_logger, hmmalign_lines, annotations))

        if not transfer_dict:
            domain_logger.info("TRANSFER_ANNOTS --- MAIN --- Transfer Dict was EMPTY")
        else:
            domain_logger.info("TRANSFER_ANNOTS --- MAIN --- Transfer Dict FILLED")

    except (KeyError, IndexError, AttributeError) as e:
        error_info = traceback.format_exc()
        multi_logger("error", "TRANSFER_ANNOTS --- MAIN --- ERROR transferring annotations for Pfam ID %s: %s\n%s", pfam_id, e, error_info)
        raise

    improved_transfer_dict = cleanup_improve_transfer_dict(
        domain_logger, multi_logger, transfer_dict,
        pfam_id, hmmalign_lines, conservations_filepath,
        annotations_filepath, output_dir, resource_dir, pfam_interpro_map_filepath,
        merged_annotations=annotations if extras_merged else None
        )
    finalise_identity(improved_transfer_dict, identity_detail)
    return improved_transfer_dict


def main():
    """Main function, initializes this script"""
    started = time.monotonic()
    args = parse_arguments()
    dom_align = args.dom_align
    resource_dir = args.resource_dir
    output_dir = args.output_dir
    good_eco_codes = args.eco_codes
    identity_detail = getattr(args, "identity_detail", "summary")
    min_donor_identity = validate_min_donor_identity(getattr(args, "min_donor_identity", 0.0))
    chunk_intervals = validate_chunk_intervals(getattr(args, "chunk_intervals", DEFAULT_CHUNK_INTERVALS))
    pfam_interpro_map_filepath = os.path.join(resource_dir, "mappings/interpro_pfam_accession_mapping.tsv")
    main_logger, _ = get_logger(args.log, scope="main", debug=getattr(args, "debug", False))
    domain_logger, _ = get_logger(args.log, scope="domain", identifier=args.domain_accession, debug=getattr(args, "debug", False))
    multi_logger = get_multi_logger([main_logger, domain_logger])
    domain_logger.info("TRANSFER_ANNOTS --- MAIN --- Running transfer_annotations.py for %s", dom_align)
    if min_donor_identity > 0.0:
        domain_logger.info("TRANSFER_ANNOTS --- MAIN --- min_donor_identity = %s", min_donor_identity)

    pfam_id = get_pfam_id_from_hmmalign_result(dom_align)

    # Seed members of this family, to tell seed donors from the others in each annotation's provenance
    global _SEED_MEMBERS
    _SEED_MEMBERS = load_seed_members(resource_dir, pfam_id)
    if _SEED_MEMBERS is None:
        multi_logger("warning", "TRANSFER_ANNOTS --- MAIN --- alignment.seed for %s unreadable; provenance will be marked as 'unknown'", pfam_id)
    else:
        domain_logger.debug("TRANSFER_ANNOTS --- MAIN --- %d seed members loaded for %s", len(_SEED_MEMBERS), pfam_id)

    annotations_filepath, conservations_filepath = get_annotation_filepath(resource_dir, pfam_id)
    hmmalign_lines, annotations = read_files(dom_align, annotations_filepath)

    # Extra donors are kept in their own file, extra_donors.json, and only merged with -x.
    # Whether the family has annotations of its own is captured before merging, because the
    # empty {"sequence_id": {}} is what selects the conservations-only mode.
    sentinel_no_annotations = (annotations == {"sequence_id": {}})
    extras_merged = False
    seed_donors = 0 if sentinel_no_annotations else len(annotations)
    extra_donors_added = 0

    aln_iter = hmmalign_lines.splitlines() if isinstance(hmmalign_lines, str) else (hmmalign_lines or [])
    aln_donor_mnemos = set()
    for _line in aln_iter:
        if not _line or _line.startswith("#") or _line.startswith("//") or "target/" in _line:
            continue
        _parts = _line.split()
        if _parts and "/" in _parts[0]:
            aln_donor_mnemos.add(_parts[0].split("/")[0])

    extra_path = os.path.join(resource_dir, pfam_id, "extra_donors.json")
    extra_fasta_path = os.path.join(resource_dir, pfam_id, "extra_donors.fasta")

    if getattr(args, "extra_donors", False):
        if os.path.isfile(extra_path):
            try:
                with open(extra_path, "r", encoding="utf-8") as ef:
                    extras = json.load(ef)
            except (OSError, ValueError) as e:
                multi_logger("error", "TRANSFER_ANNOTS --- MAIN --- %s: FATAL, could not read the extra donors at %s (%s). Refusing to continue without them, which would run the family without its extra donors and still look successful.",
                             pfam_id, extra_path, e)
                sys.exit(1)
            if extras:
                # Half-on guard: -x here, but prepare_fasta_per_domain.py ran without it
                if os.path.isfile(extra_fasta_path) and os.path.getsize(extra_fasta_path) > 0:
                    extra_only_mnemos = set(extras.keys()) - (_SEED_MEMBERS or set())
                    check_mnemos = extra_only_mnemos or set(extras.keys())
                    if check_mnemos and not (aln_donor_mnemos & check_mnemos):
                        multi_logger(
                            "error",
                            "TRANSFER_ANNOTS --- MAIN --- Half-on -x detected for %s: transfer_annotations ran with -x, but no extra donor sequences from extra_donors.json/extra_donors.fasta were found in %s (did prepare_fasta_per_domain run without -x?)",
                            pfam_id,
                            dom_align,
                        )
                        sys.exit(1)
                if annotations == {"sequence_id": {}}:
                    annotations = {}
                before_count = len(annotations)
                for mnemo, sub in extras.items():
                    if mnemo not in annotations:
                        annotations[mnemo] = sub
                extras_merged = len(annotations) > before_count
                extra_donors_added = len(annotations) - before_count
                domain_logger.info(
                    "TRANSFER_ANNOTS --- MAIN --- %s: %d extra donors added "
                    "to the %d from the seed", pfam_id,
                    len(annotations) - before_count, before_count)
        else:
            domain_logger.debug(
                "TRANSFER_ANNOTS --- MAIN --- %s has no extra_donors.json", pfam_id)
    elif _SEED_MEMBERS and aln_donor_mnemos and os.path.isfile(extra_path):
        # Half-on guard: no -x here, but prepare_fasta_per_domain.py ran with it
        try:
            with open(extra_path, "r", encoding="utf-8") as ef:
                extras_off = json.load(ef)
        except (OSError, json.JSONDecodeError):
            extras_off = {}
        if extras_off:
            seed_keys = set() if annotations == {"sequence_id": {}} else set(annotations.keys())
            extra_only_mnemos = set(extras_off.keys()) - set(_SEED_MEMBERS) - seed_keys
            leaked = aln_donor_mnemos & extra_only_mnemos
            if leaked:
                multi_logger(
                    "error",
                    "TRANSFER_ANNOTS --- MAIN --- Half-on -x detected for %s: transfer_annotations ran without -x, but extra donor sequences (%s) were found in %s (prepare_fasta_per_domain ran with -x)",
                    pfam_id,
                    ", ".join(sorted(leaked)[:5]),
                    dom_align,
                )
                sys.exit(1)

    groups = target_groups(hmmalign_lines, chunk_intervals)
    if len(groups) <= 1:
        # The whole family at once: no more hit intervals than chunk_intervals, or chunking off (0)
        improved_transfer_dict = transfer_target_group(
            domain_logger, multi_logger, hmmalign_lines, annotations, good_eco_codes, identity_detail,
            min_donor_identity, pfam_id, conservations_filepath, annotations_filepath, output_dir, resource_dir,
            pfam_interpro_map_filepath, extras_merged)
        write_reports(domain_logger, multi_logger, improved_transfer_dict, output_dir)
        counts = summarise_transfer(improved_transfer_dict)
    else:
        # A group of targets at a time, so that memory follows the largest group instead of the whole family;
        # targets are independent, and the family report is written target by target with the same content
        counts = Counter()
        family_report = FamilyReportWriter(output_dir)
        for number, group in enumerate(groups, start=1):
            domain_logger.info("TRANSFER_ANNOTS --- MAIN --- %s: target group %d of %d (%d targets, %d intervals)",
                               pfam_id, number, len(groups), len(group["targets"]), group["intervals"])
            improved_transfer_dict = transfer_target_group(
                domain_logger, multi_logger, lines_for_targets(hmmalign_lines, set(group["targets"])), annotations,
                good_eco_codes, identity_detail, min_donor_identity, pfam_id, conservations_filepath,
                annotations_filepath, output_dir, resource_dir, pfam_interpro_map_filepath, extras_merged)
            group_body = (improved_transfer_dict.get("domain") or {}).get(pfam_id) or {}
            if not group_body.get("sequence_id"):
                # Every group has targets, so this cannot be a family without results: stop rather than leave a
                # family report without this group's targets
                multi_logger("error", "TRANSFER_ANNOTS --- MAIN --- %s: target group %d of %d gave no transfer "
                             "dictionary; stopping without writing the rest of the family report",
                             pfam_id, number, len(groups))
                sys.exit(1)
            write_reports(domain_logger, multi_logger, improved_transfer_dict, output_dir, family_report=family_report)
            counts.update(summarise_transfer(improved_transfer_dict))
            del improved_transfer_dict
        family_report.close()


    # One line per family in the default (INFO) log: what the transfer did, without the per-annotation trace
    multi_logger(
        "info",
        "TRANSFER_ANNOTS --- SUMMARY --- %s: %d targets, %d intervals; donors %d seed + %d extra; "
        "%d annotations transferred (%d hits, %d misses); GO similarity %d computed, %d without data; %.1f s",
        pfam_id, counts["targets"], counts["intervals"], seed_donors, extra_donors_added,
        counts["annotations"], counts["hits"], counts["misses"], counts["go_computed"], counts["go_without_data"],
        time.monotonic() - started)

if __name__ == "__main__":
    main()
