#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    nf-core/kra
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Key Residue Annotate (KRA) Pipeline
    A Nextflow DSL2 pipeline for genomic-scale protein function annotation using Pfam domains.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/Eduardo-HortaS/Key-Residue-Annotate_Py
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

import java.nio.file.Files
import java.nio.file.Path

// The file system holding a path, or its nearest existing parent (--outdir may not exist yet)
def fileStoreOf(Path path) {
    def p = path.toAbsolutePath().normalize()
    while (p != null && !Files.exists(p)) p = p.getParent()
    return p == null ? null : Files.getFileStore(p)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES/SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { HMMSEARCH            } from './modules/local/hmmsearch'
include { SEQ_BATCH_PREP       } from './modules/local/seq_batch_prep'
include { RUN_IPRSCAN          } from './modules/local/run_iprscan'
include { COLLECT_IPRSCAN      } from './modules/local/collect_iprscan'
include { PREPARE_FASTA        } from './modules/local/prepare_fasta'
include { HMMALIGN             } from './modules/local/hmmalign'
include { TRANSFER_ANNOTATIONS } from './modules/local/transfer_annotations'
include { MERGE_REPORTS        } from './modules/local/merge_reports'
include { MAKE_VIEW_JSONS      } from './modules/local/make_view_jsons'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow KRA {

    take:
    ch_fasta           // channel: [ path(fasta) ]
    ch_hmm             // channel: [ path(hmm) ]
    ch_resources       // channel: [ path(resources_dir) ]

    main:

    ch_versions = Channel.empty()

    // The resources directory is a single item reused by every domain task (HMMALIGN,
    // TRANSFER_ANNOTATIONS): as a queue channel it would let only one domain run.
    ch_resources = ch_resources.first()

    //
    // STEP 1: HMMSEARCH - Search input sequences against Pfam HMM database
    //
    HMMSEARCH (
        ch_fasta,
        ch_hmm
    )
    ch_versions = ch_versions.mix(HMMSEARCH.out.versions)

    //
    // STEP 2: SEQ_BATCH_PREP - Prepare sequence batches for InterProScan
    //
    SEQ_BATCH_PREP (
        ch_fasta,
        HMMSEARCH.out.hmmsearch_sequences_json
    )
    ch_versions = ch_versions.mix(SEQ_BATCH_PREP.out.versions)

    //
    // STEP 3: RUN_IPRSCAN - Run InterProScan on sequence batches
    // Processes batches in parallel, one per batch of all_sequences.json, through
    // run_iprscan.py as executor.py does. Per-sequence results can instead be supplied
    // with params.iprscan_precomputed (<dir>/<sequence>/iprscan.tsv), or skipped.
    //
    if (params.iprscan_precomputed) {
        ch_iprscan_by_sequence = Channel.fromPath(params.iprscan_precomputed, type: 'dir', checkIfExists: true).first()
    } else if (!params.skip_iprscan) {
        ch_batches = SEQ_BATCH_PREP.out.all_sequences_json.flatMap { json ->
            new groovy.json.JsonSlurper().parse(json).collect { name, seqs -> [ (name - 'batch_') as Integer, seqs ] }
        }
        RUN_IPRSCAN (
            ch_batches,
            SEQ_BATCH_PREP.out.sequence_fastas.first()
        )
        ch_versions = ch_versions.mix(RUN_IPRSCAN.out.versions.first())

        // Gather all per-sequence InterProScan results into one directory
        COLLECT_IPRSCAN (
            RUN_IPRSCAN.out.iprscan_results.collect()
        )
        ch_iprscan_by_sequence = COLLECT_IPRSCAN.out.iprscan_by_sequence.first()
    } else {
        // No InterProScan results when skipping
        ch_iprscan_by_sequence = Channel.value([])
    }
    ch_iprscan_results = ch_iprscan_by_sequence

    //
    // STEP 4: PREPARE_FASTA - Prepare per-domain FASTA files
    //
    PREPARE_FASTA (
        HMMSEARCH.out.hmmsearch_per_domain_json,
        ch_fasta,
        ch_resources
    )
    ch_versions = ch_versions.mix(PREPARE_FASTA.out.versions)

    //
    // STEP 5: HMMALIGN - Align sequences against domain HMMs
    // Processes domains in parallel
    //
    HMMALIGN (
        PREPARE_FASTA.out.domain_dirs.flatten(),
        ch_resources
    )
    ch_versions = ch_versions.mix(HMMALIGN.out.versions.first())

    // Collect all alignment results
    ch_aligned_domains = HMMALIGN.out.aligned_domains.collect()

    //
    // STEP 6: TRANSFER_ANNOTATIONS - Transfer annotations from seeds to targets
    // Processes domains in parallel
    //
    TRANSFER_ANNOTATIONS (
        HMMALIGN.out.aligned_domains.flatten(),
        ch_resources,
        ch_iprscan_by_sequence
    )
    ch_versions = ch_versions.mix(TRANSFER_ANNOTATIONS.out.versions.first())

    // Collect all domain reports and sequence directories with reports
    ch_domain_reports = TRANSFER_ANNOTATIONS.out.domain_reports.collect()
    ch_sequence_report_dirs = TRANSFER_ANNOTATIONS.out.sequence_dirs.flatten().collect()

    //
    // STEP 7: MERGE_REPORTS - Merge domain reports into sequence reports
    //
    MERGE_REPORTS (
        ch_sequence_report_dirs,
        SEQ_BATCH_PREP.out.all_sequences_json,
        ch_fasta,
        ch_iprscan_results
    )
    ch_versions = ch_versions.mix(MERGE_REPORTS.out.versions)

    //
    // STEP 8: MAKE_VIEW_JSONS - Create view JSONs for visualization
    //
    MAKE_VIEW_JSONS (
        MERGE_REPORTS.out.sequence_dirs.collect()
    )
    ch_versions = ch_versions.mix(MAKE_VIEW_JSONS.out.versions)

    emit:
    sequence_reports = MAKE_VIEW_JSONS.out.sequence_reports
    domain_reports   = ch_domain_reports
    versions         = ch_versions

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    //
    // VALIDATE INPUT PARAMETERS
    //
    if (!params.fasta) {
        error "Please provide an input FASTA file using --fasta"
    }
    if (!params.hmm) {
        error "Please provide a Pfam HMM file using --hmm"
    }
    if (!params.resources) {
        error "Please provide the resources directory using --resources"
    }
    if (!(params.identity_detail in ['off', 'summary', 'full'])) {
        error "--identity_detail must be off, summary or full (got '${params.identity_detail}')"
    }

    def min_donor_identity
    if (params.min_donor_identity instanceof Boolean || params.min_donor_identity == null) {
        error "--min_donor_identity must be a number between 0 and 100 (got '${params.min_donor_identity}')"
    }
    try {
        min_donor_identity = Double.parseDouble(params.min_donor_identity.toString())
    } catch (Exception e) {
        error "--min_donor_identity must be a number between 0 and 100 (got '${params.min_donor_identity}')"
    }
    if (Double.isNaN(min_donor_identity) || Double.isInfinite(min_donor_identity) || min_donor_identity < 0.0d || min_donor_identity > 100.0d) {
        error "--min_donor_identity must be a number between 0 and 100 (got '${params.min_donor_identity}')"
    }
    if (min_donor_identity == 0.0d) {
        min_donor_identity = 0.0d
    }
    if (params.transfer_chunk_intervals instanceof Boolean || !(params.transfer_chunk_intervals?.toString()?.trim() ==~ /\d+/)) {
        error "--transfer_chunk_intervals must be a whole number, 0 or more (0 = the whole family at once; got '${params.transfer_chunk_intervals}')"
    }

    //
    // PUBLISHING: hard links need the work folder and --outdir on one file system; check before any task runs, since
    // publishing would otherwise fail at the first output. nextflow.config chose the mode when it was auto, from the
    // default work folder, which -w may have changed
    //
    def automatic = params.publish_dir_mode_auto != null
    if (params.publish_dir_mode == 'link') {
        def work_store = fileStoreOf(workDir), out_store = fileStoreOf(file(params.outdir))
        if (work_store == null || work_store != out_store) {
            def why = automatic ? " Link was chosen automatically from the default work folder (${params.publish_dir_mode_auto}), but -w points to ${workDir}." : ""
            error "--publish_dir_mode link needs the work folder and --outdir on one file system (work: ${workDir}, outdir: ${params.outdir}).${why} Put both on one file system, or rerun with --publish_dir_mode copy."
        }
    }
    def how = !automatic ? "as given"
        : "chosen automatically: the work folder (${params.publish_dir_mode_auto}) and --outdir are on " +
          (params.publish_dir_mode == 'link' ? "one file system" : "different file systems")
    log.info "Publishing results with --publish_dir_mode ${params.publish_dir_mode} (${how})"

    //
    // RUN-LEVEL SETTINGS: identity level, minimum threshold and definition, and the ECO codes when given, as executor.py
    // writes them (utils.kra_settings); omitted only when identity_detail is off, min_donor_identity is 0 and no ECO
    // codes are given, so such a run matches pre-option outputs. The codes are those transfer_annotations.py receives
    // (split on whitespace) and filters by (utils.clean_eco_codes: quotes, brackets and commas stripped from the ends)
    //
    def eco_codes = params.eco_codes ? params.eco_codes.toString().tokenize().collect { it.replaceAll(/^[",\[\]]+|[",\[\]]+$/, '') } : []
    if (params.identity_detail != 'off' || min_donor_identity > 0.0d || eco_codes) {
        def settings_file = file("${params.outdir}/pipeline_info/kra_settings.json")
        settings_file.parent.mkdirs()
        def settings = [
            identity_detail    : params.identity_detail,
            min_donor_identity : min_donor_identity,
            identity_definition: "Percentage of the target's residues in the match columns of the domain hit (upper-case letters in the hmmalign alignment) that the donor has identical in the same column. Domain-level, not full-length; dividing by the target's residues keeps a short donor fragment from scoring high. Rounded to 2 decimals."
        ]
        if (eco_codes) {
            settings.eco_codes = eco_codes
        }
        settings_file.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(settings))
    }

    //
    // CREATE INPUT CHANNELS
    //
    ch_fasta     = Channel.fromPath(params.fasta, checkIfExists: true)
    ch_hmm       = Channel.fromPath(params.hmm, checkIfExists: true)
    ch_resources = Channel.fromPath(params.resources, checkIfExists: true)

    //
    // RUN MAIN WORKFLOW
    //
    KRA (
        ch_fasta,
        ch_hmm,
        ch_resources
    )

}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
