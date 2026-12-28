# Key-Residue-Annotate

A Python pipeline for genomic-scale protein function annotation, assigning both general and residue-specific information to novel proteins, while also leveraging conservation and GO term set comparisons to facilitate manual curation as a necessary follow-up step. The pipeline is aimed at assisting curators annotate and deposit proteins, providing a wide array of information that can be more easily verified than by standard procedures such as extensive unguided literature review.

## Installation

### Prerequisites

Download intermediary files from Zenodo, install InterProScan 5.73-104.0 and recreate conda env from YML in this repo.
- [Intermediary_Files-Zenodo](https://zenodo.org/records/15171019)
- [InterProScan](https://interproscan-docs.readthedocs.io/en/v5/HowToDownload.html)
- Recreate conda env from key_residue_annotate.yml

Alternatively:
- [Docker](https://www.docker.com/)
TO-DO: Container not yet made (as of 07/04/25)

### Install Docker

```bash
curl -fsSL https://get.docker.com | sudo sh
```

### Setup Docker

```bash
sudo groupadd docker
sudo usermod -aG docker $USER
docker login
```

## Usage

You may run the pipeline by defining a config.ini file or through command line, with the same arguments in either case. It is highly recommended to use a INI file, such as in the example for the H. sapiens reference proteome UP000005640:

```ini
[Inputs]
fasta = /home/eduardohorta/KRA/data/fasta/proteomes/HUMAN_UP000005640_9606_31_03_2025.fasta
hmm = /home/eduardohorta/KRA/resources/hmm/Pfam-A.hmm

[Paths]
iprscan_path = /home/eduardohorta/my_interproscan/interproscan-5.73-104.0/interproscan.sh
resource_dir = /home/eduardohorta/KRA/resources/
output_dir = /home/eduardohorta/KRA/git_repos/KRA/results/validation/HUMAN/
python = /home/eduardohorta/anaconda3/envs/key_residue_annotate/bin/python3
log = /home/eduardohorta/KRA/git_repos/KRA/logs/validation/HUMAN/executor_human.log

[Parameters]
output_format_iprscan = TSV
cpu_cores_iprscan = 11
number_jobs_iprscan = 1
seq_batch_size_iprscan = 2000
analyses_iprscan = panther,pfam,smart,gene3d,superfamily,prositepatterns,prositeprofiles,pirsf
enable_precalc_iprscan = True # Should be False in actual use with novel proteins
disable_res_iprscan = False
threads = 11
total_memory = 14
nucleotide = false
eco_codes =
```

Note that resource_dir should point to where you are keeping the intermediary files from Zenodo. Also from Zenodo, the pipeline will require both base Pfam-A.hmm and HMMPress-derived files (Pfam-A.hmm and Pfam-A.hmm.h3{p,m,i,f}).

Pleas consider that, while nucleotide FASTA input is supported (indicated by the nucleotide flag), it will be much slower than the expected amino acid input.

### Running with Nextflow

The same pipeline is available as a Nextflow workflow (main.nf), which is the recommended way to run it from now on. It gives the same outputs as executor.py on the same inputs. The main parameters mirror the INI file:

```bash
nextflow run main.nf -profile conda \
    --fasta proteome.fasta --hmm Pfam-A.hmm --resources resources/ --outdir results/ \
    --iprscan_path /path/to/interproscan.sh --cpu_cores_iprscan 8 --max_cpus 12 --max_memory 14.GB
```

Instead of running InterProScan, precomputed results can be given with `--iprscan_precomputed <dir>` (one `<sequence>/iprscan.tsv` per sequence, sequence names with `|` replaced by `-`), or InterProScan can be skipped with `--skip_iprscan true` (no GO comparison is made then). Other parameters: `--eco_codes` (transfer only donor annotations with these evidence codes, space-separated and written with their prefix, e.g. `--eco_codes "ECO:0000269 ECO:0000314"`; recorded in `pipeline_info/kra_settings.json`), `--bit_cutoffs` (gathering, trusted or noise), `--trim`, `--nucleotide` and `--extra_donors` (below).

`--threads` (default 11, capped by `--max_cpus`) is also how many sequences the last two steps, MERGE_REPORTS and MAKE_VIEW_JSONS, process at once, as `threads` does for executor.py. Each sequence in flight can take up to about 2 GB of memory on large proteomes with extra donors, so on a machine with little memory, lower `--threads`.

Results are published from Nextflow's work folder into `--outdir` by hard links when the two are on the same file system, and by copies otherwise (`--publish_dir_mode auto`, the default). The log says which was chosen and why. Hard links (`link`) make publishing almost instant and take no extra disk space. Every file in `--outdir` is still a real file, so the work folder can be deleted afterwards without losing any result. `auto` goes by the default work folder (`NXF_WORK`, else `work/` in the folder Nextflow is launched from). If `-w` puts the work folder on a different file system from `--outdir`, the run stops at start-up, before any task, and asks for `--publish_dir_mode copy`. An explicit `--publish_dir_mode copy` or `link` is used as given, and `link` also stops at start-up when the two folders are on different file systems.

Large families can take a lot of memory in the transfer step, which grows with the number of domain hits it holds at once: about 0.29 GB per hit for the protein kinase family (PF00069) with extra donors, or close to 150 GB for its 506 hits in the human proteome. The step therefore processes up to 16 of a family's domain hits at a time (`transfer_chunk_intervals` in the INI file, `--transfer-chunk-intervals` for executor.py, `--transfer_chunk_intervals` for Nextflow; `0` processes each family whole, as before). A protein's hits in one family are kept together. The results are the same whatever the value; a lower value uses less memory and takes a little longer.

The three largest outputs, the per-sequence PF*_report.json files, aggregated_report.json and PF*_ranges.json, are written as compact JSON, with no spaces or line breaks: a quarter to a third of their indented size (about 160 GB instead of 570 GB for the human proteome with extra donors). Any JSON reader opens them as before. To write them indented by 4, 4 and 2 spaces, as earlier versions did, set `readable_json = true` in the INI file (`--readable-json` for executor.py, `--readable_json` for Nextflow); the data is the same either way. A finished run can also be given a readable copy afterwards, without running it again: `python reindent_outputs.py <out> <new_out>` writes the copy to `<new_out>` (which must not exist) and leaves `<out>` unchanged. The copy has the same files as a run made with the option, its view_summary.json and run_summary.json recording the indented views' sizes.

### Extra donors

By default, annotations come only from the Swiss-Prot proteins in each domain's seed alignment. With `extra_donors = true` in the INI file (`--extra-donors` for executor.py, `--extra_donors` for Nextflow), Swiss-Prot reviewed proteins that carry the domain but are not in its seed are also used as donors, from each domain's `extra_donors.fasta` and `extra_donors.json` in resource_dir. This finds more annotations at a cost in precision. Every transferred annotation records which kind of donor supported it (`provenance`: seed, non_seed), and the PF*_ranges.json files carry a seed-only index (`annotations_seed`), so results can be filtered afterwards; annotations supported by both kinds of donor are the most reliable.

### Donor identity

Transferred annotations are more often right when the donor is close to the target. KRA therefore reports, for each transferred annotation, how identical its supporting donors are to the target's domain hit. Identity is the percentage of the target's residues in the match columns of the domain hit (upper-case letters in the hmmalign alignment) that the donor has identical in the same column, rounded to 2 decimals. It is measured over the domain, not the full proteins, and dividing by the target's residues keeps a short donor fragment from scoring high.

The level of detail is set with `identity_detail` in the INI file (`--identity-detail` for executor.py, `--identity_detail` for Nextflow):

- `summary` (default): the representative donor of each evidence code, paired position and additional key (`rep_primary_accession`, `rep_mnemo_name`) is the most identical donor of that group rather than the first one met, and carries its `identity`; each annotation gets `essentials.best_identity`, the identity of its closest supporting donor (the highest among its evidence representatives). GO terms are compared against the evidence representatives, so against the closest donor of each evidence code.
- `full`: as summary, plus `identity`, every supporting donor's identity grouped by tier (`seed`, `non_seed`, as in `provenance`; `unknown` if the seed alignment could not be read), most identical first. These are the distinct donors behind `essentials.count`; `count` can be larger when a donor's domain occurs more than once in it, and such a donor is listed with its highest identity, while each representative carries the identity of the copy that supplied that evidence code.
- `off`: no identity is computed and no field is added; representatives are the first donor met, as before this option existed.

Each domain hit also gets `donor_identity` (summary and full): `closest`, the most identical donor with annotations in the family (seed, plus extra donors when used), whether or not it supports any annotation on this hit, and `donors_compared`, how many such donors were compared; the target's own protein is never counted. In PF*_ranges.json, `essentials.best_identity` is kept per position, like `count`. The level, minimum donor identity and identity definition are written to `pipeline_info/kra_settings.json` in the output folder.

An optional minimum donor identity threshold (`min_donor_identity` in the INI file, `--min-donor-identity` for executor.py, `--min_donor_identity` for Nextflow; 0–100, default `0` = off) skips aligned donor rows below that percentage identity before transfer so they transfer no annotations to that domain hit.

## Overview

executor.py: controller script for all scripts in the pipeline. The Nextflow workflow (main.nf, with its modules in modules/local/) runs the same scripts and is the recommended way to run the pipeline.

run_hmmsearch.py: runs PyHMMER's hmmsearch with the input FASTA. It translates nucleotides if needed, but at a heavy price in performance.

seq_and_batch_prep.py: creates a mapping JSON linking batches and sequence IDs. Creates individual directories for each of the latter and writes a FASTA containing the respective sequence in each directory. It also translates individual sequences from nucleotides, with the same performance cost. Both this and the preceding use the same translation method from PyHMMER.

run_iprscan.py: runs InterProScan in successive runs using batches delimited in the previous step. Represents an important connection point to other existing workflows that use InterProScan. We only use the GO terms from the TSV files internally, but the user may leverage this and other outputs (JSON, XML, GFF3) in downstream analyses.

prepare_fasta_per_domain.py: checks for intermediary files for each domain in resource_dir, if so, prepare a multifasta with all protein subsequence hits to it and put it in its directory.

run_hmmalign.py: runs HMMER3's hmmalign for each domain.

transfer_annotations.py: transfer annotations per domain from source/seed sequences from the domain's origin MSA to all novel protein subsequences that were hits to that domain. Concentrates the bulk of our custom processing.

merge_reports_in_sequences.py: aggregates all a sequence's PF*_report.json into a single aggregated_report.json in the same directory.

make_view_jsons.py: reformats the JSON structures for each sequence to be used by Nightingale and React (a pending task as of 07/04/2025).

utils.py: contains utility functions used throughout the pipeline, such as those involved in logging.

decorators.py: contains decorators used for future optimizations.

## Output

Currently, the output files include:

PF*_report.json: transferred annotations and metadata per domain for a sequence, containing only data for subsequences that were hits for that domain. Each annotation records its supporting donors and their provenance (seed or extra donors). With `identity_detail` summary or full, it also records how identical they are to the target (see Donor identity). Its `GO` block holds, per evidence representative with GO terms, that donor's `rep_primary_accession` and the comparison of its GO terms with the target's (`terms` in common, `status`, `wang_sem_sim_bma_bp` and `wang_sem_sim_bma_mf`).

PF*/: one folder per family, with the hits FASTA, domain_info.json and the alignment (PF*_hmmalign.sth). There is no whole-family report: the per-sequence PF*_report.json files hold the transferred data. Runs made with earlier versions also hold PF*/PF*_report.json, every target of the family in one file, which nothing in KRA reads any more.

pipeline_info/kra_settings.json: the identity level, minimum donor identity and definition used for the run, and the ECO codes donors were filtered by when given (omitted only when `identity_detail` is off, `min_donor_identity` is 0 and no ECO codes are given).

aggregated_report.json: groups the same data as the files above, but for the whole sequence and all hits across domains.

PF*_ranges.json: versions of the PF*_report.json files for viewers, with each annotation grouped into ranges of consecutive positions. `view_version` (2) comes first. Inside a range, every value is kept per position, as `{position: value}`: whether it is a hit, counts, residues and best identity, and also each group's representative (`rep_primary_accession`, `rep_mnemo_name`) and its identity, the seed, extra-donor and unknown misses (`provenance`) and the paired-position flags. `essentials.type` and `essentials.description` are the same at every position of a range and are written once, and `GO` is `{position: {donor: block}}`.

view_summary.json: one per sequence folder (also for sequences without hits), counting what its PF*_ranges.json files hold, so a viewer can describe a protein without opening them. `summary_version` (1); `sequence_id` (null without hits); `view_bytes`, the size of its view files as written (compact by default, see `readable_json`); `types`, per annotation type, `ranges` (range entries) and `positions` (each annotated position counted once per type over the whole sequence: `all` when every annotation of that type there has the target residue match the donor's, `none` when none has, `some` otherwise); `families`, per Pfam family, `view_bytes` and per hit interval `start`, `end`, `closest_identity` (the closest donor's identity, null when `identity_detail` is off or no donor was compared), `ranges` per type and `conserved` (`positions` stored at conservation 0.8 or more, and how many of them the target `matched`).

run_summary.json: every sequence folder's view_summary.json in one file at the top of the output folder, `{"summary_version": 1, "proteins": {"<sequence folder>": ...}}`, sorted by folder name, as compact JSON.

iprscan.tsv: internally used, but may be consumed by downstream analyses. The same can be said of any other requested formats (JSON, XML, GFF3) from InterProScan.

## Post-processing: group site profile

group_site_profile.py profiles annotated sites over groups of input sequences that you define (clusters, subfamilies, clades). It runs after KRA, reads its output folder and writes nothing into it:

```bash
python group_site_profile.py --kra-out <KRA output folder> --groups groups.tsv --output-dir <new folder> [--label TEXT]
```

groups.tsv has two columns, sequence_id (exactly as in the FASTA header given to KRA) and group, and must list every sequence of the run. For each family it reads the alignment (PF*/PF*_hmmalign.sth) and the per-target report of every member of the alignment (sequences/<sequence>/PF*_report.json, or <sequence>/PF*_report.json in executor.py's output), one at a time and in sequence_id order, so its memory follows the largest single report and it works on any finished run. Where members disagree on the representative donor of an evidence code whose counts tie, or on a site's donor residue, the first member in sequence_id order decides; earlier versions read the whole-family report instead and may differ from today's profiles only in such ties. For each family, alignment column and annotation, every member is counted as match (KRA hit), miss, not_transferred (a residue but no transferred annotation there, e.g. when the member is the only donor), gap or no_domain. Each group is then compared with the rest of the run (Fisher's exact test, Benjamini-Hochberg within each family). Members of a family share alignment columns only within one run, so profile all groups in a single run. Profiles of different runs line up on the HMM match state, which every row carries. A "seed" view repeats the counts using only annotations supported by seed donors.

Outputs: units.tsv (one row per site, view and group), members.tsv (one row per site, view and member with the domain, with the interval and position of that member's own PF*_ranges.json), group_summary.tsv and profile.json (the same content, versioned, with model length, consensus strings per group and a stable unit_id per site, for a Nightingale viewer). The profile is descriptive: groups that follow lineage show lineage-specific residues, so read it together with the group sizes.



[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.15858571.svg)](https://doi.org/10.5281/zenodo.15858571)
