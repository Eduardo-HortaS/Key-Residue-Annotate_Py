"""
Integration tests running the whole pipeline on tests/fixture/

The fixture is small but real: six UniProt sequences and six Pfam 37.0 families picked so
that every case the pipeline must handle is present (Swiss-Prot and TrEMBL targets, a target
that is also a donor, families without annotations.json whose extra donors reach all or only
some of their targets, a conservations-only family, donors with more than one region).
See tests/fixture/SOURCES.txt.

InterProScan is not run: its per-sequence output is in the fixture and is placed where
executor.py expects it (run_iprscan.done marks the step as complete); the Nextflow pipeline
receives the same files through --iprscan_precomputed.
"""

import os
import re
import sys
import json
import shutil
import subprocess

import pytest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(TESTS_DIR)
FIXTURE_DIR = os.path.join(TESTS_DIR, "fixture")
FIXTURE_FASTA = os.path.join(FIXTURE_DIR, "proteome.fasta")
FIXTURE_HMM = os.path.join(FIXTURE_DIR, "Pfam-A.hmm")
FIXTURE_RESOURCES = os.path.join(FIXTURE_DIR, "resources")
FIXTURE_IPRSCAN = os.path.join(FIXTURE_DIR, "iprscan_by_sequence")

# Tools are looked up next to the running interpreter first (the conda env), then on PATH.
ENV_BIN = os.path.dirname(sys.executable)
RUN_ENV = dict(os.environ, PATH=ENV_BIN + os.pathsep + os.environ.get("PATH", ""))
HMMER_AVAILABLE = shutil.which("hmmalign", path=RUN_ENV["PATH"]) is not None
NEXTFLOW_AVAILABLE = shutil.which("nextflow", path=RUN_ENV["PATH"]) is not None

# Domains hit per sequence, with the fixture's Pfam-A.hmm and gathering cut-offs.
expected_hits_per_sequence = {
    "sp|Q32ZE1|POLG_ZIKV": ["PF01570", "PF20907"],
    "tr|A7K8Y4|A7K8Y4_9PHYC": ["PF01607"],
    "tr|A7K940|A7K940_9PHYC": ["PF01607"],
    "tr|A7K9F8|A7K9F8_9PHYC": ["PF01541", "PF07460"],
    "sp|P0A843|TATE_ECOLI": ["PF02416"],
    "sp|P69428|TATA_ECOLI": ["PF02416"],
}

# Files executor.py keeps in its output tree and the Nextflow pipeline does not publish:
# its own copies of the inputs and the step sentinels.
executor_only_files = {
    "sequence.fasta", "iprscan.tsv",
    "run_iprscan.done", "prepare_fasta_per_domain.done", "run_hmmalign.done",
    "transfer_annotations.done", "merge_sequences.done", "make_view_jsons.done",
}

config_template = """[Inputs]
fasta = {fasta}
hmm = {hmm}

[Paths]
iprscan_path = /not/used/interproscan.sh
resource_dir = {resource_dir}
output_dir = {output_dir}
python = {python}
log = {log}

[Parameters]
output_format_iprscan = TSV
cpu_cores_iprscan = 3
number_jobs_iprscan = 1
seq_batch_size_iprscan = 2000
analyses_iprscan = pfam
enable_precalc_iprscan = True
disable_res_iprscan = False
threads = 4
total_memory = 6
nucleotide = false
eco_codes ={eco_codes}
"""


def run_executor_on_fixture(run_dir: str, extra_donors: bool = False, debug: bool = False,
                            identity_detail: str = None, min_donor_identity=None, eco_codes=None,
                            transfer_chunk_intervals=None, readable_json: bool = False) -> str:
    """Runs executor.py on the fixture inside run_dir and returns its output directory.
    identity_detail: off|summary|full, or None for the default (summary). eco_codes: a list of codes, or None.
    transfer_chunk_intervals: written to the INI when given. readable_json: readable_json = true in the INI."""
    output_dir = os.path.join(run_dir, "out")
    resource_dir = os.path.join(run_dir, "resources")
    shutil.copytree(FIXTURE_RESOURCES, resource_dir)

    # Precomputed InterProScan output, where run_iprscan.py would have written it
    for sequence_dir in os.listdir(FIXTURE_IPRSCAN):
        os.makedirs(os.path.join(output_dir, sequence_dir))
        shutil.copyfile(os.path.join(FIXTURE_IPRSCAN, sequence_dir, "iprscan.tsv"),
                        os.path.join(output_dir, sequence_dir, "iprscan.tsv"))
    open(os.path.join(output_dir, "run_iprscan.done"), "w", encoding="utf-8").close()

    config_path = os.path.join(run_dir, "config.ini")
    with open(config_path, "w", encoding="utf-8") as f:
        f.write(config_template.format(
            fasta=FIXTURE_FASTA, hmm=FIXTURE_HMM, resource_dir=resource_dir + os.sep,
            output_dir=output_dir + os.sep, python=sys.executable,
            log=os.path.join(run_dir, "executor.log"),
            eco_codes=" " + " ".join(eco_codes) if eco_codes else ""))
        if extra_donors:
            f.write("extra_donors = true\n")
        if debug:
            f.write("debug = true\n")
        if identity_detail:
            f.write(f"identity_detail = {identity_detail}\n")
        if min_donor_identity is not None:
            f.write(f"min_donor_identity = {min_donor_identity}\n")
        if transfer_chunk_intervals is not None:
            f.write(f"transfer_chunk_intervals = {transfer_chunk_intervals}\n")
        if readable_json:
            f.write("readable_json = true\n")

    result = subprocess.run([sys.executable, "executor.py", "-c", config_path], cwd=REPO_DIR,
                            env=RUN_ENV, capture_output=True, text=True, check=False)
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    return output_dir


def run_nextflow_on_fixture(run_dir: str, extra_donors: bool = False, debug: bool = False,
                            identity_detail: str = None, min_donor_identity=None, eco_codes=None,
                            threads: int = 1, transfer_chunk_intervals=None, publish_dir_mode: str = None,
                            readable_json: bool = False, work_dir: str = None, output_dir: str = None,
                            expect_failure: bool = False) -> str:
    """Runs main.nf on the fixture inside run_dir and returns its --outdir.
    identity_detail: off|summary|full, or None for the default (summary). eco_codes: a list of codes, or None.
    threads: --threads, which is also how many sequences MERGE_REPORTS and MAKE_VIEW_JSONS run at once.
    publish_dir_mode: --publish_dir_mode, or None for the default (auto: link when the work folder and --outdir are on
    one file system, copy otherwise). readable_json: --readable_json. work_dir (-w) and output_dir (--outdir) default
    to run_dir/work and run_dir/results. expect_failure: the run must fail; returns its output (stdout and stderr)."""
    output_dir = output_dir or os.path.join(run_dir, "results")
    resource_dir = os.path.join(run_dir, "resources")
    shutil.copytree(FIXTURE_RESOURCES, resource_dir)
    command = [
        "nextflow", "run", os.path.join(REPO_DIR, "main.nf"), "-ansi-log", "false",
        "-w", work_dir or os.path.join(run_dir, "work"),
        "--fasta", FIXTURE_FASTA, "--hmm", FIXTURE_HMM, "--resources", resource_dir,
        "--iprscan_precomputed", FIXTURE_IPRSCAN, "--outdir", output_dir,
        "--threads", str(threads), "--max_cpus", "4", "--max_memory", "6.GB",
    ]
    if extra_donors:
        command.append("--extra_donors")
    if debug:
        command.append("--debug")
    if identity_detail:
        command += ["--identity_detail", identity_detail]
    if min_donor_identity is not None:
        command += ["--min_donor_identity", str(min_donor_identity)]
    if eco_codes:
        command += ["--eco_codes", " ".join(eco_codes)]
    if transfer_chunk_intervals is not None:
        command += ["--transfer_chunk_intervals", str(transfer_chunk_intervals)]
    if publish_dir_mode:
        command += ["--publish_dir_mode", publish_dir_mode]
    if readable_json:
        command.append("--readable_json")
    result = subprocess.run(command, cwd=run_dir, env=RUN_ENV, capture_output=True, text=True, check=False)
    if expect_failure:
        assert result.returncode != 0, result.stdout[-3000:]
        return result.stdout + result.stderr
    assert result.returncode == 0, result.stdout[-3000:] + result.stderr[-2000:]
    return output_dir


def output_files(root: str) -> dict:
    """Maps ("top"|"domain"|"sequence", relative path) to the file's absolute path.

    executor.py writes <out>/PF*/ and <out>/<sequence>/; the Nextflow pipeline publishes
    PF*/ at the top and the sequences under sequences/.
    """
    sequences_root = os.path.join(root, "sequences")
    has_sequences_root = os.path.isdir(sequences_root)
    files = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in ("pipeline_info", "batches")]
        for filename in filenames:
            path = os.path.join(dirpath, filename)
            parts = os.path.relpath(path, root).split(os.sep)
            if parts[0].startswith("PF"):
                files[("domain", os.path.join(*parts))] = path
            elif has_sequences_root and parts[0] == "sequences" and len(parts) > 2:
                files[("sequence", os.path.join(*parts[1:]))] = path
            elif not has_sequences_root and len(parts) > 1:
                files[("sequence", os.path.join(*parts))] = path
            else:
                files[("top", os.path.join(*parts))] = path
    return files


def same_file_paths(paths_a: dict, paths_b: dict) -> bool:
    """True when two domain_info.json name the same files, given as absolute or relative paths."""
    last_two = lambda v: "/".join(v.split("/")[-2:]) if isinstance(v, str) and "/" in v else v
    return set(paths_a) == set(paths_b) and all(last_two(paths_a[k]) == last_two(paths_b[k]) for k in paths_a)


def compare_outputs(executor_out: str, nextflow_out: str) -> dict:
    """Pairs and compares both output trees: JSON as data, everything else as exact copies."""
    executor_files = output_files(executor_out)
    nextflow_files = output_files(nextflow_out)
    comparison = {"identical": [], "different": [], "only_executor": [], "only_nextflow": []}
    for key in sorted(set(executor_files) | set(nextflow_files)):
        if key not in nextflow_files:
            comparison["only_executor"].append(key)
            continue
        if key not in executor_files:
            comparison["only_nextflow"].append(key)
            continue
        path_a, path_b = executor_files[key], nextflow_files[key]
        if path_a.endswith(".json"):
            with open(path_a, encoding="utf-8") as fa, open(path_b, encoding="utf-8") as fb:
                data_a, data_b = json.load(fa), json.load(fb)
            same = data_a == data_b
            if not same and os.path.basename(path_a) == "domain_info.json":
                same = same_file_paths(data_a, data_b)
        else:
            with open(path_a, "rb") as fa, open(path_b, "rb") as fb:
                same = fa.read() == fb.read()
        comparison["identical" if same else "different"].append(key)
    return comparison


def read_report_intervals(output_dir: str, sequence: str, domain: str) -> dict:
    """hit_intervals of a sequence's report for a domain"""
    with open(os.path.join(output_dir, sequence.replace("|", "-"), f"{domain}_report.json"), encoding="utf-8") as f:
        return json.load(f)["domain"][domain]["hit_intervals"]


def annotation_entries(interval: dict) -> dict:
    """{(position, anno_id): entry} of an interval"""
    positions = (interval.get("annotations") or {}).get("positions") or {}
    return {(position, anno_id): entry for position, entries in positions.items() for anno_id, entry in entries.items()}


### Fixtures
@pytest.fixture(scope="module")
def executor_output_dir(tmp_path_factory):
    """executor.py output on the fixture, shared by the tests in this module."""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor")))


@pytest.fixture(scope="module")
def nextflow_output_dir(tmp_path_factory):
    """Nextflow pipeline output on the fixture, shared by the tests in this module."""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow")))


@pytest.fixture(scope="module")
def nextflow_output_dir_threads(tmp_path_factory):
    """The fixture through Nextflow with --threads 4: MERGE_REPORTS and MAKE_VIEW_JSONS run 4 sequences at once"""
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_threads")), threads=4)


@pytest.fixture(scope="module")
def executor_output_dir_extra_donors(tmp_path_factory):
    """executor.py output on the fixture with extra donors, shared by the tests in this module."""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor_extra_donors")), extra_donors=True)


@pytest.fixture(scope="module")
def nextflow_output_dir_extra_donors(tmp_path_factory):
    """Nextflow pipeline output on the fixture with extra donors, shared by the tests in this module."""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_extra_donors")), extra_donors=True)


@pytest.fixture(scope="module")
def executor_output_dir_chunks(tmp_path_factory):
    """executor.py output on the fixture with extra donors, transferring one hit interval at a time"""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor_chunks")), extra_donors=True,
                                   transfer_chunk_intervals=1)


@pytest.fixture(scope="module")
def nextflow_output_dir_chunks(tmp_path_factory):
    """Nextflow pipeline output on the fixture with extra donors, transferring one hit interval at a time"""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_chunks")), extra_donors=True,
                                   transfer_chunk_intervals=1)


@pytest.fixture(scope="module")
def nextflow_output_dir_copy(tmp_path_factory):
    """Nextflow pipeline output on the fixture with extra donors, published with --publish_dir_mode copy"""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_copy")), extra_donors=True,
                                   publish_dir_mode="copy")


@pytest.fixture(scope="module")
def nextflow_output_dir_link(tmp_path_factory):
    """Nextflow pipeline output on the fixture with extra donors, published with --publish_dir_mode link"""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_link")), extra_donors=True,
                                   publish_dir_mode="link")


def log_text(run_dir: str) -> str:
    """Every .log file under run_dir (the executor's step logs, or the Nextflow tasks' logs in work/), joined"""
    parts = []
    for dirpath, _, filenames in os.walk(run_dir):
        for filename in filenames:
            if filename.endswith(".log"):
                with open(os.path.join(dirpath, filename), encoding="utf-8", errors="replace") as f:
                    parts.append(f.read())
    return "\n".join(parts)


@pytest.fixture(scope="module")
def executor_output_dir_readable(tmp_path_factory):
    """executor.py output on the fixture with readable_json = true"""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor_readable")), readable_json=True)


@pytest.fixture(scope="module")
def nextflow_output_dir_readable(tmp_path_factory):
    """Nextflow pipeline output on the fixture with --readable_json"""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_readable")), readable_json=True)


@pytest.fixture(scope="module")
def executor_output_dir_readable_chunks(tmp_path_factory):
    """executor.py output on the fixture with extra donors and readable_json = true, transferring one hit interval at
    a time (each family with two targets then writes its reports a group at a time)"""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor_readable_chunks")), extra_donors=True,
                                   transfer_chunk_intervals=1, readable_json=True)


@pytest.fixture(scope="module")
def executor_output_dir_extra_donors_readable(tmp_path_factory):
    """executor.py output on the fixture with extra donors and readable_json = true"""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor_extra_donors_readable")), extra_donors=True,
                                   readable_json=True)


@pytest.fixture(scope="module")
def executor_output_dir_debug(tmp_path_factory):
    """executor.py output on the fixture with debug = true, shared by the tests in this module."""
    if not HMMER_AVAILABLE:
        pytest.skip("HMMER not found")
    return run_executor_on_fixture(str(tmp_path_factory.mktemp("executor_debug")), debug=True)


@pytest.fixture(scope="module")
def nextflow_output_dir_debug(tmp_path_factory):
    """Nextflow pipeline output on the fixture with --debug, shared by the tests in this module."""
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    return run_nextflow_on_fixture(str(tmp_path_factory.mktemp("nextflow_debug")), debug=True)


def run_logs(output_dir: str) -> dict:
    """Every log a run wrote, as {file name: text}: the executor writes them next to its config (the run folder),
    Nextflow inside each task's work folder (logs/)."""
    run_dir = os.path.dirname(output_dir)
    logs = {}
    for dirpath, _, filenames in os.walk(run_dir):
        if dirpath.startswith(output_dir):
            continue
        for filename in filenames:
            if filename.endswith(".log") and not filename.startswith(".nextflow"):
                with open(os.path.join(dirpath, filename), encoding="utf-8", errors="replace") as f:
                    logs[os.path.join(os.path.relpath(dirpath, run_dir), filename)] = f.read()
    return logs


### Tests
def test_executor_fixture_hits(executor_output_dir):
    """Every fixture sequence hits the domains it was chosen for, and nothing else"""
    with open(os.path.join(executor_output_dir, "hmmsearch_per_domain.json"), encoding="utf-8") as f:
        hits_per_domain = json.load(f)

    hits_per_sequence = {}
    for domain, sequences in hits_per_domain.items():
        for sequence in sequences:
            hits_per_sequence.setdefault(sequence, []).append(domain)

    assert {k: sorted(v) for k, v in hits_per_sequence.items()} == expected_hits_per_sequence


def test_executor_fixture_reports(executor_output_dir):
    """A report and a ranges file per hit domain, in every sequence's directory"""
    for sequence, domains in expected_hits_per_sequence.items():
        sequence_dir = os.path.join(executor_output_dir, sequence.replace("|", "-"))
        for domain in domains:
            assert os.path.isfile(os.path.join(sequence_dir, f"{domain}_report.json")), (sequence, domain)
            assert os.path.isfile(os.path.join(sequence_dir, f"{domain}_ranges.json")), (sequence, domain)
        assert os.path.isfile(os.path.join(sequence_dir, "aggregated_report.json")), sequence


def test_executor_fixture_no_self_annotation(executor_output_dir):
    """No annotation reaches a target from the target itself.

    POLG_ZIKV is both a target and a seed donor of PF20907: of its 41 annotations there,
    40 came from itself before the guard compared the target header with the donor mnemonic.
    """
    for sequence, domains in expected_hits_per_sequence.items():
        mnemonic = sequence.split("|")[-1]
        sequence_dir = os.path.join(executor_output_dir, sequence.replace("|", "-"))
        for domain in domains:
            with open(os.path.join(sequence_dir, f"{domain}_report.json"), encoding="utf-8") as f:
                report = json.load(f)
            for interval in report["domain"][domain]["hit_intervals"].values():
                for entries in ((interval.get("annotations") or {}).get("positions") or {}).values():
                    for anno_id, entry in entries.items():
                        donors = {e.get("rep_mnemo_name") for e in (entry.get("evidence") or {}).values()}
                        assert mnemonic not in donors, (sequence, domain, anno_id)


def test_executor_fixture_annotation_counts(executor_output_dir):
    """Number of annotations per report"""
    expected_counts = {
        "sp|Q32ZE1|POLG_ZIKV": {"PF01570": 8, "PF20907": 1},
        "tr|A7K8Y4|A7K8Y4_9PHYC": {"PF01607": 5},
        "tr|A7K940|A7K940_9PHYC": {"PF01607": 5},
        "tr|A7K9F8|A7K9F8_9PHYC": {"PF01541": 0, "PF07460": 0},
        "sp|P0A843|TATE_ECOLI": {"PF02416": 0},
        "sp|P69428|TATA_ECOLI": {"PF02416": 0},
    }
    counts = {}
    for sequence, domains in expected_hits_per_sequence.items():
        for domain in domains:
            path = os.path.join(executor_output_dir, sequence.replace("|", "-"), f"{domain}_report.json")
            with open(path, encoding="utf-8") as f:
                intervals = json.load(f)["domain"][domain]["hit_intervals"].values()
            counts.setdefault(sequence, {})[domain] = sum(
                len(entries) for interval in intervals
                for entries in ((interval.get("annotations") or {}).get("positions") or {}).values())

    assert counts == expected_counts


def test_executor_fixture_provenance_seed_only(executor_output_dir):
    """Without extra donors every annotation comes from seed donors, so the seed-only index
    in the ranges files equals the full annotations index"""
    for sequence, domains in expected_hits_per_sequence.items():
        sequence_dir = os.path.join(executor_output_dir, sequence.replace("|", "-"))
        for domain in domains:
            with open(os.path.join(sequence_dir, f"{domain}_report.json"), encoding="utf-8") as f:
                intervals = json.load(f)["domain"][domain]["hit_intervals"]
            with open(os.path.join(sequence_dir, f"{domain}_ranges.json"), encoding="utf-8") as f:
                ranges = json.load(f)["domain"][domain]

            for interval_key, interval in intervals.items():
                for entries in ((interval.get("annotations") or {}).get("positions") or {}).values():
                    for anno_id, entry in entries.items():
                        provenance = entry["provenance"]
                        assert provenance["non_seed"] == {"hit": False, "miss": False}, (sequence, anno_id)
                        assert provenance["unknown"] == {"hit": False, "miss": False}, (sequence, anno_id)
                        assert provenance["seed"]["hit"] is entry["hit"], (sequence, anno_id)

                indices = ranges.get(interval_key, {}).get("indices", {})
                if "annotations" in indices:
                    assert indices["annotations_seed"] == indices["annotations"], (sequence, domain, interval_key)


def test_nextflow_reproduces_executor_on_fixture(executor_output_dir, nextflow_output_dir):
    """The Nextflow pipeline gives the same outputs as executor.py on the same inputs"""
    comparison = compare_outputs(executor_output_dir, nextflow_output_dir)

    assert comparison["different"] == []
    assert comparison["only_nextflow"] == []
    assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files
    # Every domain and sequence output was actually compared
    compared = {rel for _, rel in comparison["identical"]}
    for sequence, domains in expected_hits_per_sequence.items():
        for domain in domains:
            assert os.path.join(sequence.replace("|", "-"), f"{domain}_report.json") in compared
            assert os.path.join(domain, f"{domain}_hmmalign.sth") in compared


def test_run_summary_lists_every_sequence_folder(executor_output_dir, nextflow_output_dir):
    """Both runners write run_summary.json at the top of out/: one entry per sequence folder, each equal to that
    folder's view_summary.json without its version; view sizes, hits and closest donor identities agree with the
    view files themselves; folders without views have sequence_id null. The two runners' summaries are equal."""
    for root in (executor_output_dir, nextflow_output_dir):
        files = output_files(root)
        folders = sorted({rel.split(os.sep)[0] for kind, rel in files if kind == "sequence"})
        assert len(folders) >= len(expected_hits_per_sequence)
        with open(files[("top", "run_summary.json")], encoding="utf-8") as f:
            run = json.load(f)
        assert run["summary_version"] == 1
        assert list(run["proteins"]) == folders
        for folder in folders:
            with open(files[("sequence", os.path.join(folder, "view_summary.json"))], encoding="utf-8") as f:
                own = json.load(f)
            assert own["summary_version"] == 1
            assert run["proteins"][folder] == {k: v for k, v in own.items() if k != "summary_version"}, folder
            views = {rel: path for (kind, rel), path in files.items()
                     if kind == "sequence" and rel.startswith(folder + os.sep) and rel.endswith("_ranges.json")}
            if not views:
                assert own["sequence_id"] is None and own["view_bytes"] == 0 and own["families"] == {}, folder
                continue
            assert own["view_bytes"] == sum(os.path.getsize(p) for p in views.values()), folder
            for rel, path in views.items():
                pfam = os.path.basename(rel)[:7]
                with open(path, encoding="utf-8") as f:
                    written = json.load(f)
                assert own["sequence_id"] == written["sequence_id"]
                family = own["families"][pfam]
                assert family["view_bytes"] == os.path.getsize(path)
                assert set(family["hits"]) == set(written["domain"][pfam])
                for key, hit in family["hits"].items():
                    data = written["domain"][pfam][key]["data"]
                    assert (hit["start"], hit["end"]) == (data["hit_start"], data["hit_end"])
                    closest = data["donor_identity"]["closest"]  # summary is the default identity level
                    assert hit["closest_identity"] == (closest["identity"] if closest else None)
        for sequence, domains in expected_hits_per_sequence.items():
            assert set(run["proteins"][sequence.replace("|", "-")]["families"]) == set(domains)
    comparison = compare_outputs(executor_output_dir, nextflow_output_dir)
    assert ("top", "run_summary.json") in comparison["identical"]


def test_executor_fixture_extra_donors_annotation_counts(executor_output_dir_extra_donors):
    """Number of annotations per report with extra donors"""
    expected_counts = {
        "sp|Q32ZE1|POLG_ZIKV": {"PF01570": 8, "PF20907": 1},
        "tr|A7K8Y4|A7K8Y4_9PHYC": {"PF01607": 8},
        "tr|A7K940|A7K940_9PHYC": {"PF01607": 8},
        "tr|A7K9F8|A7K9F8_9PHYC": {"PF01541": 5, "PF07460": 0},
        "sp|P0A843|TATE_ECOLI": {"PF02416": 1},
        "sp|P69428|TATA_ECOLI": {"PF02416": 0},
    }
    counts = {}
    for sequence, domains in expected_hits_per_sequence.items():
        for domain in domains:
            intervals = read_report_intervals(executor_output_dir_extra_donors, sequence, domain)
            counts.setdefault(sequence, {})[domain] = sum(len(annotation_entries(i)) for i in intervals.values())

    assert counts == expected_counts


def test_executor_fixture_extra_donors_only_add(executor_output_dir, executor_output_dir_extra_donors):
    """Extra donors only add: every interval, conservation and annotation found without them is
    still there with them. Covers PF02416, whose extra donors reach TatE but not TatA."""
    for sequence, domains in expected_hits_per_sequence.items():
        for domain in domains:
            without = read_report_intervals(executor_output_dir, sequence, domain)
            with_extra = read_report_intervals(executor_output_dir_extra_donors, sequence, domain)
            assert set(without) <= set(with_extra), (sequence, domain)
            for interval_key, interval in without.items():
                assert interval.get("conservations") == with_extra[interval_key].get("conservations"), (sequence, domain, interval_key)
                assert set(annotation_entries(interval)) <= set(annotation_entries(with_extra[interval_key])), (sequence, domain, interval_key)


def test_executor_fixture_extra_donors_seed_view_equals_run_without(executor_output_dir, executor_output_dir_extra_donors):
    """The seed-only index of the run with extra donors equals the annotations index of the run without them"""
    for sequence, domains in expected_hits_per_sequence.items():
        for domain in domains:
            ranges = {}
            for label, output_dir in (("without", executor_output_dir), ("with", executor_output_dir_extra_donors)):
                with open(os.path.join(output_dir, sequence.replace("|", "-"), f"{domain}_ranges.json"), encoding="utf-8") as f:
                    ranges[label] = json.load(f)["domain"][domain]
            for interval_key, interval in ranges["with"].items():
                seed_view = interval.get("indices", {}).get("annotations_seed")
                view_without = ranges["without"].get(interval_key, {}).get("indices", {}).get("annotations")
                if seed_view is None and view_without is None:
                    continue
                for index in ("matches", "misses"):
                    seed_index = {k: sorted(v) for k, v in (seed_view or {}).get(index, {}).items()}
                    index_without = {k: sorted(v) for k, v in (view_without or {}).get(index, {}).items()}
                    assert seed_index == index_without, (sequence, domain, interval_key, index)


def test_executor_fixture_extra_donors_provenance(executor_output_dir_extra_donors):
    """Annotations reached only by extra donors are marked as such"""
    non_seed_only = 0
    for sequence, domains in expected_hits_per_sequence.items():
        for domain in domains:
            for interval in read_report_intervals(executor_output_dir_extra_donors, sequence, domain).values():
                for entry in annotation_entries(interval).values():
                    seed, non_seed = entry["provenance"]["seed"], entry["provenance"]["non_seed"]
                    if not (seed["hit"] or seed["miss"]):
                        assert non_seed["hit"] or non_seed["miss"]
                        non_seed_only += 1

    assert non_seed_only == 12


def test_executor_fixture_extra_donors_no_self_annotation(executor_output_dir_extra_donors):
    """POLG_ZIKV is the extra donor of PF01570 and must not annotate itself"""
    for sequence, domains in expected_hits_per_sequence.items():
        mnemonic = sequence.split("|")[-1]
        for domain in domains:
            for interval in read_report_intervals(executor_output_dir_extra_donors, sequence, domain).values():
                for (_, anno_id), entry in annotation_entries(interval).items():
                    donors = {e.get("rep_mnemo_name") for e in (entry.get("evidence") or {}).values()}
                    assert mnemonic not in donors, (sequence, domain, anno_id)


def test_parallel_merge_and_views_give_the_same_outputs(executor_output_dir, nextflow_output_dir,
                                                        nextflow_output_dir_threads):
    """With --threads 4 the last two steps run 4 sequences at once, and every output equals the serial run's and
    executor.py's"""
    for reference in (nextflow_output_dir, executor_output_dir):
        comparison = compare_outputs(reference, nextflow_output_dir_threads)
        assert comparison["different"] == []
        assert comparison["only_nextflow"] == []
    serial = compare_outputs(nextflow_output_dir, nextflow_output_dir_threads)
    assert serial["only_executor"] == []  # here "executor" is the serial Nextflow run: nothing missing
    run_dir = os.path.dirname(nextflow_output_dir_threads)
    commands = []
    for dirpath, _, filenames in os.walk(os.path.join(run_dir, "work")):
        if ".command.sh" in filenames:
            with open(os.path.join(dirpath, ".command.sh"), encoding="utf-8") as f:
                commands.append(f.read())
    for step in ("MERGE_REPORTS", "MAKE_VIEW_JSONS"):
        assert any(f"run_per_sequence.sh {step} 4 " in c for c in commands), step


def test_transfer_in_target_groups_gives_the_same_outputs(executor_output_dir_extra_donors,
                                                         nextflow_output_dir_extra_donors,
                                                         executor_output_dir_chunks, nextflow_output_dir_chunks):
    """With transfer_chunk_intervals 1 every family with more than one hit is transferred a target at a time, and
    every output equals the default run's, through both runners"""
    for whole, grouped in ((executor_output_dir_extra_donors, executor_output_dir_chunks),
                           (nextflow_output_dir_extra_donors, nextflow_output_dir_chunks)):
        comparison = compare_outputs(whole, grouped)
        assert comparison["different"] == []
        assert comparison["only_nextflow"] == [] and comparison["only_executor"] == []
        compared = {rel for _, rel in comparison["identical"]}
        for family in ("PF01607", "PF02416"):  # the fixture's families with two targets
            targets = [s for s, domains in expected_hits_per_sequence.items() if family in domains]
            assert len(targets) == 2, family
            for sequence in targets:
                assert os.path.join(sequence.replace("|", "-"), f"{family}_report.json") in compared
        # the groups really were used, in both families
        logs = log_text(os.path.dirname(grouped))
        for family in ("PF01607", "PF02416"):
            assert f"{family}: target group 2 of 2 (1 targets, 1 intervals)" in logs, family


def test_no_whole_family_report_in_any_output(executor_output_dir, nextflow_output_dir,
                                              executor_output_dir_extra_donors, nextflow_output_dir_extra_donors,
                                              executor_output_dir_chunks, nextflow_output_dir_chunks):
    """Neither runner writes PF*/PF*_report.json, whole or in groups, while each family folder keeps its alignment,
    hits FASTA and domain_info.json, and each hit its per-target report"""
    for out in (executor_output_dir, nextflow_output_dir, executor_output_dir_extra_donors,
                nextflow_output_dir_extra_donors, executor_output_dir_chunks, nextflow_output_dir_chunks):
        files = output_files(out)
        assert not [rel for kind, rel in files if kind == "domain" and rel.endswith("_report.json")], out
        for sequence, domains in expected_hits_per_sequence.items():
            for domain in domains:
                for name in (f"{domain}_hmmalign.sth", f"{domain}_hits.fasta", "domain_info.json"):
                    assert ("domain", os.path.join(domain, name)) in files, (out, domain, name)
                assert ("sequence", os.path.join(sequence.replace("|", "-"), f"{domain}_report.json")) in files, \
                    (out, sequence, domain)


def test_nextflow_publishes_only_the_documented_top_level(nextflow_output_dir, nextflow_output_dir_extra_donors,
                                                           nextflow_output_dir_link, nextflow_output_dir_copy):
    """out/ holds only the documented entries: the hmmsearch results, all_sequences.json, batches/, the family folders,
    sequences/, run_summary.json and pipeline_info/; no folder per process (the default publish rule's out/<process>/,
    which PREPARE_FASTA and HMMALIGN would fall back to without their own disabled rules)"""
    allowed = re.compile(r"^(hmmsearch_.+\.(json|txt)|all_sequences\.json|batches|PF\d{5}|sequences|run_summary\.json"
                         r"|pipeline_info)$")
    for out in (nextflow_output_dir, nextflow_output_dir_extra_donors, nextflow_output_dir_link,
                nextflow_output_dir_copy):
        names = sorted(os.listdir(out))
        assert [n for n in names if not allowed.match(n)] == [], (out, names)
        assert "prepare_fasta" not in names and "hmmalign" not in names, out
        assert any(n.startswith("PF") for n in names) and "sequences" in names, out


def test_link_mode_publishes_real_files_that_outlive_work(nextflow_output_dir_copy, nextflow_output_dir_link):
    """With --publish_dir_mode link, out/ holds real folders and files, each file hard-linked to its work copy (two or
    more links), never a symlink into work/; the outputs equal copy mode's, and still do once work/ is deleted"""
    comparison = compare_outputs(nextflow_output_dir_copy, nextflow_output_dir_link)
    assert comparison["different"] == []
    assert comparison["only_executor"] == [] and comparison["only_nextflow"] == []
    assert len(comparison["identical"]) > 40
    for dirpath, dirnames, filenames in os.walk(nextflow_output_dir_link):
        for name in dirnames + filenames:
            assert not os.path.islink(os.path.join(dirpath, name)), os.path.join(dirpath, name)
    for (kind, rel), path in output_files(nextflow_output_dir_link).items():  # pipeline_info/ is left out
        assert os.stat(path).st_nlink >= 2, rel
    shutil.rmtree(os.path.join(os.path.dirname(nextflow_output_dir_link), "work"))
    after = compare_outputs(nextflow_output_dir_copy, nextflow_output_dir_link)
    assert after["different"] == [] and after["only_executor"] == [] and after["only_nextflow"] == []
    assert sorted(after["identical"]) == sorted(comparison["identical"])


@pytest.mark.parametrize("bad_value", ["-1", "1.5", "x"])
def test_executor_rejects_bad_transfer_chunk_intervals(tmp_path, bad_value):
    with pytest.raises(AssertionError, match="Invalid transfer_chunk_intervals value"):
        run_executor_on_fixture(str(tmp_path), transfer_chunk_intervals=bad_value)


@pytest.mark.skipif(not NEXTFLOW_AVAILABLE, reason="Nextflow not found")
@pytest.mark.parametrize("bad_value", ["1.5", "x"])
def test_nextflow_rejects_bad_transfer_chunk_intervals(tmp_path, bad_value):
    with pytest.raises(AssertionError, match="--transfer_chunk_intervals must be a whole number"):
        run_nextflow_on_fixture(str(tmp_path), transfer_chunk_intervals=bad_value)


def test_nextflow_reproduces_executor_with_extra_donors(executor_output_dir_extra_donors, nextflow_output_dir_extra_donors):
    """With extra donors, the Nextflow pipeline gives the same outputs as executor.py"""
    comparison = compare_outputs(executor_output_dir_extra_donors, nextflow_output_dir_extra_donors)

    assert comparison["different"] == []
    assert comparison["only_nextflow"] == []
    assert {os.path.basename(rel) for _, rel in comparison["only_executor"]} <= executor_only_files
    compared = {rel for _, rel in comparison["identical"]}
    assert os.path.join("PF01607", "PF01607_hits_with_donors.fasta") in compared
    assert os.path.join("sp-P69428-TATA_ECOLI", "PF02416_report.json") in compared


### Log levels: INFO by default, the detailed trace only with debug

def assert_info_logs(output_dir: str):
    logs = run_logs(output_dir)
    assert logs, "no logs found"
    debug_logs = sorted(name for name, text in logs.items() if " - DEBUG - " in text)
    assert debug_logs == [], debug_logs
    summaries = [line for text in logs.values() for line in text.splitlines() if "TRANSFER_ANNOTS --- SUMMARY ---" in line]
    assert summaries, "no transfer summary line"
    assert not any("Transformed data:" in text for text in logs.values())

def assert_debug_logs(output_dir: str):
    logs = "\n".join(run_logs(output_dir).values())
    for detail in ("TRANSFER_ANNOTS --- MAKE_ANNO --- Annotation Dict:", "TRANSFER_ANNOTS --- VAL_ANNOTS --- Annot Window:",
                   "MAKE_VIEW - PROC_SEQ_REP - Transformed data:"):
        assert detail in logs, detail
    assert "TRANSFER_ANNOTS --- SUMMARY ---" in logs

def test_executor_logs_info_by_default(executor_output_dir):
    """Test that a default executor run writes no DEBUG line in any step's log, and one summary per family"""
    assert_info_logs(executor_output_dir)

def test_executor_debug_writes_the_detailed_logs(executor_output_dir_debug):
    """Test that debug = true reaches the steps: the per-annotation and per-view traces are written"""
    assert_debug_logs(executor_output_dir_debug)

def test_executor_debug_does_not_change_results(executor_output_dir, executor_output_dir_debug):
    """Test that the log level changes only the logs: every output file is the same with and without debug"""
    comparison = compare_outputs(executor_output_dir, executor_output_dir_debug)
    assert comparison["different"] == [] and comparison["only_executor"] == [] and comparison["only_nextflow"] == []
    assert comparison["identical"]

def test_nextflow_logs_info_by_default(nextflow_output_dir):
    """Test that a default Nextflow run writes no DEBUG line in any task's log, and one summary per family"""
    assert_info_logs(nextflow_output_dir)

def test_nextflow_debug_writes_the_detailed_logs(nextflow_output_dir_debug):
    """Test that --debug reaches every module's scripts: the per-annotation and per-view traces are written"""
    assert_debug_logs(nextflow_output_dir_debug)


# The three large JSON outputs and the indent --readable-json gives each (the indent of every earlier version)
LARGE_JSON_INDENT = {"_report.json": 4, "aggregated_report.json": 4, "_ranges.json": 2}


def large_json_files(output_dir: str) -> list:
    """(path, indent with --readable-json) of every per-target report, aggregated report and range view"""
    found = []
    for (kind, _), path in output_files(output_dir).items():
        name = os.path.basename(path)
        if kind != "sequence":
            continue
        for suffix, indent in LARGE_JSON_INDENT.items():
            if name.endswith(suffix):
                found.append((path, indent))
                break
    return found


def test_large_json_outputs_are_compact_by_default(executor_output_dir, nextflow_output_dir):
    """By default the reports, aggregated reports and views hold no whitespace, through both runners"""
    for output_dir in (executor_output_dir, nextflow_output_dir):
        files = large_json_files(output_dir)
        names = {os.path.basename(path) for path, _ in files}
        assert "aggregated_report.json" in names and any(n.endswith("_ranges.json") for n in names)
        assert any(n.startswith("PF") and n.endswith("_report.json") for n in names)
        for path, _ in files:
            with open(path, encoding="utf-8") as f:
                text = f.read()
            assert text == json.dumps(json.loads(text), separators=(",", ":")), path


def test_readable_json_indents_as_before(executor_output_dir_readable, nextflow_output_dir_readable):
    """With readable_json the three outputs are indented as every earlier version wrote them, through both runners"""
    for output_dir in (executor_output_dir_readable, nextflow_output_dir_readable):
        files = large_json_files(output_dir)
        assert len(files) >= 3
        for path, indent in files:
            with open(path, encoding="utf-8") as f:
                text = f.read()
            assert text == json.dumps(json.loads(text), indent=indent), path


def test_readable_json_changes_only_the_layout(executor_output_dir, executor_output_dir_readable,
                                               nextflow_output_dir, nextflow_output_dir_readable):
    """The same data either way; only the summaries' view_bytes (the views' sizes) differ"""
    for compact, readable in ((executor_output_dir, executor_output_dir_readable),
                              (nextflow_output_dir, nextflow_output_dir_readable)):
        comparison = compare_outputs(compact, readable)
        assert comparison["only_executor"] == [] and comparison["only_nextflow"] == []
        differing = {os.path.basename(rel) for _, rel in comparison["different"]}
        assert differing == {"view_summary.json", "run_summary.json"}
        for _, rel in comparison["different"]:
            paths = [output_files(run)[("sequence" if rel.endswith("view_summary.json") else "top", rel)]
                     for run in (compact, readable)]
            data = []
            for path in paths:
                with open(path, encoding="utf-8") as f:
                    data.append(json.load(f))
            strip = lambda d: {k: strip(v) for k, v in d.items() if k != "view_bytes"} if isinstance(d, dict) else d
            assert strip(data[0]) == strip(data[1]), rel


def test_reindented_copy_equals_the_readable_run(tmp_path, executor_output_dir, executor_output_dir_readable,
                                                 nextflow_output_dir, nextflow_output_dir_readable):
    """reindent_outputs.py on a default (compact) run gives the readable run's files, through both runners (each
    domain_info.json holds its own run's paths, so those are compared as compare_outputs does)"""
    sys.path.insert(0, REPO_DIR)
    from reindent_outputs import reindent_run
    for name, compact, readable in (("executor", executor_output_dir, executor_output_dir_readable),
                                    ("nextflow", nextflow_output_dir, nextflow_output_dir_readable)):
        copy = str(tmp_path / name)
        reindent_run(compact, copy)
        copied, expected = output_files(copy), output_files(readable)
        assert set(copied) == set(expected)
        for key in expected:
            if os.path.basename(key[1]) == "domain_info.json":
                with open(copied[key], encoding="utf-8") as fa, open(expected[key], encoding="utf-8") as fb:
                    assert same_file_paths(json.load(fa), json.load(fb)), key
                continue
            with open(copied[key], "rb") as fa, open(expected[key], "rb") as fb:
                assert fa.read() == fb.read(), key


def test_readable_json_in_target_groups(executor_output_dir_readable_chunks, executor_output_dir_extra_donors_readable):
    """The reports written a group of targets at a time are indented too, and equal those of the whole family"""
    for path, indent in large_json_files(executor_output_dir_readable_chunks):
        with open(path, encoding="utf-8") as f:
            text = f.read()
        assert text == json.dumps(json.loads(text), indent=indent), path
    logs = log_text(os.path.dirname(executor_output_dir_readable_chunks))
    for family in ("PF01607", "PF02416"):
        assert f"{family}: target group 2 of 2 (1 targets, 1 intervals)" in logs, family
    grouped, whole = output_files(executor_output_dir_readable_chunks), output_files(executor_output_dir_extra_donors_readable)
    for key, path in whole.items():
        if key[0] == "sequence" and key[1].endswith("_report.json"):
            with open(path, "rb") as fa, open(grouped[key], "rb") as fb:
                assert fa.read() == fb.read(), key


def nextflow_log(output_dir: str) -> str:
    """The .nextflow.log of the run whose --outdir is run_dir/results"""
    with open(os.path.join(os.path.dirname(output_dir), ".nextflow.log"), encoding="utf-8") as f:
        return f.read()


def published_link_counts(output_dir: str) -> set:
    """The link counts of every published output file (pipeline_info/ and batches/ left out)"""
    return {os.stat(path).st_nlink for path in output_files(output_dir).values()}


def test_default_publish_mode_links_on_one_file_system(nextflow_output_dir_extra_donors, nextflow_output_dir_copy):
    """With no --publish_dir_mode, a run whose work folder and --outdir share a file system publishes by hard links,
    says so in its log, and gives the same outputs as copy mode"""
    assert min(published_link_counts(nextflow_output_dir_extra_donors)) >= 2
    log = nextflow_log(nextflow_output_dir_extra_donors)
    assert "Publishing results with --publish_dir_mode link (chosen automatically: the work folder" in log
    comparison = compare_outputs(nextflow_output_dir_copy, nextflow_output_dir_extra_donors)
    assert comparison["different"] == [] and comparison["only_executor"] == [] and comparison["only_nextflow"] == []


def test_explicit_publish_mode_is_kept(nextflow_output_dir_copy, nextflow_output_dir_link):
    """An explicit --publish_dir_mode is used as given, and logged as such (the link run's hard links are checked by
    test_link_mode_publishes_real_files_that_outlive_work, which then deletes its work folder)"""
    assert published_link_counts(nextflow_output_dir_copy) == {1}
    assert "Publishing results with --publish_dir_mode copy (as given)" in nextflow_log(nextflow_output_dir_copy)
    assert "Publishing results with --publish_dir_mode link (as given)" in nextflow_log(nextflow_output_dir_link)


OTHER_FS = os.environ.get("KRA_TEST_OTHER_FS")  # an existing folder on another file system than the test runs


def _other_fs_or_skip(tmp_path):
    if not (HMMER_AVAILABLE and NEXTFLOW_AVAILABLE):
        pytest.skip("HMMER or Nextflow not found")
    if not OTHER_FS or not os.path.isdir(OTHER_FS) or os.stat(OTHER_FS).st_dev == os.stat(str(tmp_path)).st_dev:
        pytest.skip("KRA_TEST_OTHER_FS is not a folder on another file system")
    other = os.path.join(OTHER_FS, f"kra_fixture_{os.getpid()}_{tmp_path.name}")
    assert not os.path.exists(other)
    return other


def test_publish_mode_across_file_systems(tmp_path):
    """Work folder and --outdir on different file systems: by default the run publishes by copies (and says why);
    an explicit link stops at start-up, before any task runs"""
    other = _other_fs_or_skip(tmp_path)
    try:
        out = run_nextflow_on_fixture(str(tmp_path / "auto"), output_dir=os.path.join(other, "auto_results"))
        assert published_link_counts(out) == {1}
        assert "Publishing results with --publish_dir_mode copy (chosen automatically: the work folder" in \
            nextflow_log(os.path.join(str(tmp_path / "auto"), "results"))
        text = run_nextflow_on_fixture(str(tmp_path / "link"), publish_dir_mode="link",
                                       output_dir=os.path.join(other, "link_results"), expect_failure=True)
        assert "--publish_dir_mode link needs the work folder and --outdir on one file system" in text
        assert not os.path.exists(os.path.join(other, "link_results", "all_sequences.json"))
        assert not os.path.isdir(str(tmp_path / "link" / "work")) or not any(
            n for n in os.listdir(str(tmp_path / "link" / "work")) if len(n) == 2)  # no task ran
    finally:
        shutil.rmtree(other, ignore_errors=True)


def test_automatic_link_stops_when_w_is_on_another_file_system(tmp_path):
    """The config chooses the mode from the default work folder (it cannot see -w); when -w is on another file system
    than --outdir, the run stops at start-up and says to give --publish_dir_mode copy"""
    other = _other_fs_or_skip(tmp_path)
    try:
        text = run_nextflow_on_fixture(str(tmp_path / "w"), work_dir=os.path.join(other, "work"), expect_failure=True)
        assert "--publish_dir_mode link needs the work folder and --outdir on one file system" in text
        assert "rerun with --publish_dir_mode copy" in text
        assert not os.path.exists(os.path.join(str(tmp_path / "w"), "results", "all_sequences.json"))
    finally:
        shutil.rmtree(other, ignore_errors=True)
