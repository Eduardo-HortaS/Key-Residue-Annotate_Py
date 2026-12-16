#!/usr/bin/env bash
# Runs one command per sequence directory, several at a time, for the per-sequence Nextflow steps (MERGE_REPORTS,
# MAKE_VIEW_JSONS). The Nextflow counterpart of executor.run_per_sequence_step: every sequence runs, and only then
# does the step fail, listing the failed sequences (sorted) with their reasons, so one run shows every failure.
#
#   run_per_sequence.sh STEP JOBS COMMAND [ARG...]
#
# For each directory sequences/<name>/ in the working directory, runs
#   COMMAND [ARG...] <name> sequences/<name>/
# at most JOBS at a time (COMMAND may be an exported shell function). Each run's stderr goes to errors/<name>.err,
# and a failed run leaves errors/<name>.failed. When every run has finished: exit 0 if none failed; otherwise the
# sorted names go to failed_sequences.txt, stderr gets "STEP: N sequence(s) failed:" and one line per sequence with
# the last non-empty line of its stderr (its reason), and the exit status is 1. Exit 2 on a usage error.
set -uo pipefail

if [[ $# -lt 3 || ! $2 =~ ^[1-9][0-9]*$ ]]; then
    echo "usage: run_per_sequence.sh STEP JOBS COMMAND [ARG...]  (JOBS a positive integer)" >&2
    exit 2
fi
step=$1
jobs=$2
shift 2

mkdir -p errors
: > failed_sequences.txt
shopt -s nullglob
seq_dirs=(sequences/*/)

if (( ${#seq_dirs[@]} > 0 )); then
    # xargs appends one sequence directory to the command it was given; the inline script splits it off, runs the
    # command with the sequence's name and directory, and records a failure as a marker file, so that its own exit
    # status is 0 and xargs keeps going.
    printf '%s\0' "${seq_dirs[@]}" | xargs -0 -n 1 -P "$jobs" bash -c '
        seq_dir=${!#}
        set -- "${@:1:$#-1}"
        seq_name=$(basename "$seq_dir")
        if ! "$@" "$seq_name" "$seq_dir" 2> "errors/$seq_name.err"; then
            : > "errors/$seq_name.failed"
        fi
    ' run_per_sequence "$@"
    xargs_status=$?
    if (( xargs_status != 0 )); then
        echo "$step: running the per-sequence commands failed (xargs exit status $xargs_status)" >&2
        exit 1
    fi
fi

for marker in errors/*.failed; do
    name=${marker#errors/}
    echo "${name%.failed}"
done | sort > failed_sequences.txt

if [ -s failed_sequences.txt ]; then
    echo "$step: $(wc -l < failed_sequences.txt) sequence(s) failed:" >&2
    while read -r seq_name; do
        echo "  $seq_name: $(awk 'NF' "errors/$seq_name.err" | tail -n 1)" >&2
    done < failed_sequences.txt
    exit 1
fi
exit 0
