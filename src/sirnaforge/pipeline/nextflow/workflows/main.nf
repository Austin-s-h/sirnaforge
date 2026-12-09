#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    sirnaforge/pipeline/nextflow/workflows
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    siRNA Off-Target Analysis Pipeline - Embedded in Python Package
    Github: https://github.com/austin-s-h/sirnaforge
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES AND SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SIRNA_OFFTARGET_ANALYSIS } from './subworkflows/local/sirna_offtarget_analysis'
include { ZFN_OFFTARGET_ANALYSIS   } from './subworkflows/local/zfn_offtarget_analysis'

def zfnOptionalPath(value, sentinelName) {
    if (value) return file(value, checkIfExists: true)
    def sentinelDir = java.nio.file.Files.createTempDirectory('sirnaforge_zfn_optional_').toFile()
    def sentinel = new File(sentinelDir, sentinelName)
    sentinel.text = ''
    sentinel.deleteOnExit()
    sentinelDir.deleteOnExit()
    return file(sentinel.absolutePath, checkIfExists: true)
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow SIRNAFORGE_OFFTARGET {

    main:
    //
    // Print parameter summary
    //
    log.info """\
        ===============================================
         S I R N A F O R G E   O F F - T A R G E T
        ===============================================
        input                : ${params.input}
        outdir               : ${params.outdir}

        TRANSCRIPTOME SCREEN (OPTIONAL - Resource Intensive)
        transcriptome_fastas : ${params.transcriptome_fastas ?: 'Not provided'}
        transcriptome_indices: ${params.transcriptome_indices ?: 'Not provided'}
        transcriptome_species: ${params.transcriptome_species ?: 'N/A'}
        transcript_seed_species: ${params.transcript_seed_species ?: 'Not enabled'}
        transcript_seed_scope  : ${params.transcript_seed_scope ?: 'full_cdna'}
        evidence_plan        : ${params.evidence_plan ?: 'Not provided'}

        ANALYSIS PARAMETERS
        max_hits             : ${params.max_hits}
        bwa_k                : ${params.bwa_k}
        bwa_T                : ${params.bwa_T}
        seed_start           : ${params.seed_start}
        seed_end             : ${params.seed_end}

        RESOURCES
        max_memory           : ${params.max_memory}
        """
        .stripIndent()

    //
    // Validate required parameters
    //
    if (!params.input) {
        error "Input FASTA file must be specified with --input"
    }
    if (!file(params.input).exists()) {
        error "Input file does not exist: ${params.input}"
    }

    //
    // Refuse the parameters the #99 rename removed, by name. Nextflow accepts an unknown --param
    // silently, so a stale genome_indices would configure no reference at all and the run would
    // report success having screened nothing.
    //
    // Nextflow stores a hyphenated --genome-indices under the camelCase key genomeIndices, so every
    // supplied key is folded to snake_case before it is compared: checking the snake_case spellings
    // alone let the hyphenated form through, and a stale one screened nothing and reported success.
    def renamed_params = [
        genome_fastas : 'transcriptome_fastas',
        genome_indices: 'transcriptome_indices',
        genome_species: 'transcriptome_species',
        // #100's expected-plan file is screening_plan.json on disk, so a caller reaching for the
        // parameter by that name would otherwise be silently ignored rather than refused.
        screening_plan: 'evidence_plan',
    ]
    params.keySet().each { supplied ->
        def folded = supplied.toString().replaceAll('-', '_').replaceAll(/([a-z0-9])([A-Z])/, '$1_$2').toLowerCase()
        if (renamed_params.containsKey(folded)) {
            error "--${supplied} was renamed to --${renamed_params[folded]}: siRNA/miRNA screening references are transcriptomes, and 'genome' now means ZFN genomic DNA."
        }
    }

    //
    // Create input channel - simple file input
    //
    ch_input = channel.fromPath(params.input, checkIfExists: true)

    //
    // Screening references: FASTAs to index here and prefixes already built, in one channel.
    // Both forms are transcriptomes; the tuple's third element says which work each one needs.
    //
    ch_references = channel.empty()

    if (params.transcriptome_fastas) {
        ch_references = ch_references.mix(
            channel.from(params.transcriptome_fastas.split(','))
                .map { entry ->
                    def (species, fasta_path) = entry.split(':')
                    [species.trim(), file(fasta_path.trim(), checkIfExists: true), 'fasta']
                }
        )
    }

    if (params.transcriptome_indices) {
        ch_references = ch_references.mix(
            channel.from(params.transcriptome_indices.split(','))
                .map { entry ->
                    def (species, index_path) = entry.split(':')
                    [species.trim(), index_path.trim(), 'index']
                }
        )
    }

    //
    // #100: the expected-plan file, threaded through independently of the reference-indices
    // channel below. 'NO_EVIDENCE_PLAN' is the same optional-file sentinel zfn_genome_fasta uses:
    // a symlink Nextflow can stage even when nothing was supplied, so AGGREGATE_RESULTS's input
    // stays a plain `path` regardless of whether workflow.py passed a real plan.
    //
    def ch_evidence_plan = params.evidence_plan ? file(params.evidence_plan, checkIfExists: true) : file('NO_EVIDENCE_PLAN')

    // Check if ANY transcriptome off-target analysis is enabled
    def has_offtarget_data = params.transcriptome_fastas || params.transcriptome_indices

    // With no reference at all, skip alignment (miRNA-only mode)
    if (!has_offtarget_data) {
        log.info ""
        log.info "=" * 80
        log.info "NOTE: No transcriptome FASTAs or indices provided"
        log.info "Transcriptome off-target analysis: DISABLED"
        log.info "Running enabled lightweight seed analysis channels only (< 1GB RAM)"
        log.info ""
        log.info "To enable transcriptome off-target analysis, provide either:"
        log.info "  --transcriptome_fastas 'species:path,species2:path2' OR"
        log.info "  --transcriptome_indices 'species:index_prefix,species2:index_prefix2'"
        log.info "=" * 80
        log.info ""
    }

    //
    // SUBWORKFLOW: Route by design_mode
    //
    if (params.design_mode == 'zfn') {
        //
        // ZFN mode: one full-reference process preserves the same backend, search contract and
        // memory behavior as the direct route. Shard-level helpers remain available for internal
        // diagnostics, but this public path does not replicate a whole-genome load per shard.
        //
        if (!params.zfn_genome_fasta) error 'ZFN mode requires --zfn_genome_fasta'
        if (!params.zfn_params_json) error 'ZFN mode requires --zfn_params_json (use the public sirnaforge workflow command)'
        def zfn_genome = file(params.zfn_genome_fasta, checkIfExists: true)
        def zfn_contract = file(params.zfn_params_json, checkIfExists: true)
        def zfn_annot = zfnOptionalPath(params.zfn_annotation, 'NO_ANNOTATION')
        def zfn_annotation_config = zfnOptionalPath(params.zfn_annotation_config_json, 'NO_ANNOTATION_CONFIG')
        def zfn_index = zfnOptionalPath(params.zfn_search_space_index, 'NO_SEARCH_INDEX')

        ZFN_OFFTARGET_ANALYSIS(
            zfn_genome,
            zfn_contract,
            zfn_annot,
            zfn_annotation_config,
            zfn_index
        )
    } else {
        //
        // siRNA / miRNA mode: transcriptome alignment (bowtie by default) + miRNA seed analysis
        //
        SIRNA_OFFTARGET_ANALYSIS(
            ch_input,
            ch_references,
            params.max_hits,
            params.bwa_k,
            params.bwa_T,
            params.seed_start,
            params.seed_end,
            // #100: what this run expects to screen, independent of ch_references above -- a
            // species whose BUILD_BWA_INDEX later fails must still be able to reconcile as failed
            // rather than vanish from the expected list.
            params.transcriptome_species ?: '',
            ch_evidence_plan
        )
    }

    emit:
    // Outputs depend on design_mode; consumers must check which are populated
    combined_analyses    = params.design_mode != 'zfn' ? SIRNA_OFFTARGET_ANALYSIS.out.combined_analyses : channel.empty()
    combined_summary     = params.design_mode != 'zfn' ? SIRNA_OFFTARGET_ANALYSIS.out.combined_summary : channel.empty()
    final_summary        = params.design_mode != 'zfn' ? SIRNA_OFFTARGET_ANALYSIS.out.final_summary : channel.empty()
    zfn_sites            = params.design_mode == 'zfn' ? ZFN_OFFTARGET_ANALYSIS.out.sites : channel.empty()
    zfn_summary          = params.design_mode == 'zfn' ? ZFN_OFFTARGET_ANALYSIS.out.summary : channel.empty()
    versions             = params.design_mode == 'zfn' ? ZFN_OFFTARGET_ANALYSIS.out.versions : SIRNA_OFFTARGET_ANALYSIS.out.versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN ALL WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    SIRNAFORGE_OFFTARGET()
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
