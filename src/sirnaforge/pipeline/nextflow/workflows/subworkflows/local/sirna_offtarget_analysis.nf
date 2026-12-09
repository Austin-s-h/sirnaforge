/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SIRNA OFF-TARGET ANALYSIS SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BUILD_BWA_INDEX     } from '../../modules/local/build_bwa_index'
include { MIRNA_SEED_ANALYSIS } from '../../modules/local/mirna_seed_analysis'
include { TRANSCRIPT_SEED_ANALYSIS } from '../../modules/local/transcript_seed_analysis'
include { OFFTARGET_ANALYSIS  } from '../../modules/local/offtarget_analysis'
include { AGGREGATE_RESULTS   } from '../../modules/local/aggregate_results'

workflow SIRNA_OFFTARGET_ANALYSIS {
    take:
    candidates_fasta    // path: input FASTA file
    references          // channel: [species, path_or_prefix, type] where type is 'fasta' or 'index'
    max_hits           // val: maximum hits per candidate
    bwa_k              // val: BWA seed length
    bwa_T              // val: BWA minimum score threshold
    seed_start         // val: seed region start
    seed_end           // val: seed region end
    expected_species   // val: comma-separated species this run expects to screen (#100). Carried
                        // independently of `references`/the built-index channel below: deriving
                        // "expected" from which indices actually built loses a species whose
                        // BUILD_BWA_INDEX crashed instead of letting it reconcile as failed.
    evidence_plan       // path: serialized #100 ScreeningPlan JSON, or the NO_EVIDENCE_PLAN sentinel

    main:
    ch_versions = channel.empty()

    //
    // #100: gate the miRNA channel on a non-empty *resolved* species list rather than running it
    // unconditionally. Default behaviour is unchanged (the elvis fallback below still fires when
    // params.mirna_species is null or unset -- Nextflow's own CLI parsing collapses a
    // whitespace-only value to the same falsy empty string, so blank does not defeat it either).
    // A caller that wants the channel off must supply a value that is non-empty (so elvis leaves
    // it alone) but resolves to zero species after splitting -- e.g. a bare comma.
    //
    def ch_mirna_species_list = (params.mirna_species ?: 'chicken,rat,mouse,human,macaque')
        .split(',')
        .collect { it.trim() }
        .findAll { it }

    def ch_transcript_seed_species_list = (params.transcript_seed_species ?: '')
        .split(',')
        .collect { it.trim() }
        .findAll { it }

    ch_mirna_analysis = channel.empty()
    ch_mirna_summary = channel.empty()
    // MIRNA_SEED_ANALYSIS.out.evidence is a glob ("mirna_seed_*_evidence.json") emitted as one
    // List<Path> per batch invocation; flatten() so it mixes with OFFTARGET_ANALYSIS's one-file-
    // per-species evidence emission as individual paths, not a list nested inside a list.
    ch_mirna_evidence = channel.empty()
    ch_transcript_seed_evidence = channel.empty()

    if (ch_transcript_seed_species_list) {
        def transcript_seed_fastas = params.transcript_seed_fastas ?: ''
        ch_seed_references = transcript_seed_fastas
            ? channel.from(transcript_seed_fastas.split(',').collect { entry ->
                def (species, fasta_path) = entry.split(':', 2)
                [species.trim(), file(fasta_path.trim(), checkIfExists: true)]
            }).filter { species, _fasta -> ch_transcript_seed_species_list.contains(species) }
            : channel.empty()
        ch_transcript_seed_input = ch_seed_references
            .combine(candidates_fasta)
            .map { species, transcriptome_fasta, fasta_file ->
                tuple(species, transcriptome_fasta, fasta_file)
            }
        TRANSCRIPT_SEED_ANALYSIS(
            ch_transcript_seed_input,
            params.transcript_seed_scope ?: 'full_cdna',
            params.transcript_seed_site_identity ?: 'guide-transcript-scope-shared-seed-2-7.v1'
        )
        ch_versions = ch_versions.mix(TRANSCRIPT_SEED_ANALYSIS.out.versions)
        ch_transcript_seed_evidence = TRANSCRIPT_SEED_ANALYSIS.out.evidence
    }

    if (ch_mirna_species_list) {
        //
        // MODULE: miRNA seed match analysis (lightweight, <4GB RAM), only when species were
        // actually requested. Efficient batch mode: one process for all candidates.
        //
        pinned_manifest = params.mirna_reference_manifest ? file(params.mirna_reference_manifest, checkIfExists: true) : []
        pinned_fastas = pinned_manifest ? new groovy.json.JsonSlurper().parseText(pinned_manifest.text).references.collect { file(it.path, checkIfExists: true) } : []
        MIRNA_SEED_ANALYSIS(
            candidates_fasta,
            params.mirna_db ?: 'mirgenedb',
            ch_mirna_species_list.join(','),
            pinned_manifest,
            pinned_fastas
        )
        ch_versions = ch_versions.mix(MIRNA_SEED_ANALYSIS.out.versions)
        ch_mirna_analysis = MIRNA_SEED_ANALYSIS.out.analysis
        ch_mirna_summary = MIRNA_SEED_ANALYSIS.out.summary
        ch_mirna_evidence = MIRNA_SEED_ANALYSIS.out.evidence.flatten()
    }

    //
    // CONDITIONAL: transcriptome off-target analysis
    // Efficient pattern: one alignment session per reference, all candidates processed sequentially
    //
    ch_reference_indices = channel.empty()

    // Build BWA indices for FASTA files if provided
    references
        .filter { _species, _path, type -> type == 'fasta' }
        .map { species, path, _type -> [species, path] }
        .set { ch_reference_fastas }

    if (ch_reference_fastas) {
        BUILD_BWA_INDEX(ch_reference_fastas)
        ch_versions = ch_versions.mix(BUILD_BWA_INDEX.out.versions)

        // Add built indices to channel
        ch_reference_indices = ch_reference_indices.mix(
            BUILD_BWA_INDEX.out.index
                .map { species, index_prefix, index_files -> [species, index_prefix, index_files] }
        )
    }

    // Use existing indices
    ch_reference_indices = ch_reference_indices.mix(
        references
            .filter { _species, _path, type -> type == 'index' }
            .map { species, index_path, _type ->
                // Members of every supported index flavour; the ones the selected aligner did not build are absent.
                def index_files = ['.0123', '.amb', '.ann', '.bwt.2bit.64', '.pac',
                                   '.1.ebwt', '.2.ebwt', '.3.ebwt', '.4.ebwt', '.rev.1.ebwt', '.rev.2.ebwt',
                                   '.1.ebwtl', '.2.ebwtl', '.3.ebwtl', '.4.ebwtl', '.rev.1.ebwtl', '.rev.2.ebwtl']
                    .collect { suffix -> file("${index_path}${suffix}") }
                    .findAll { it.exists() }
                [species, file(index_path).name, index_files]
            }
    )

    //
    // EFFICIENT PATTERN: One analysis session per reference with all candidates
    // Instead of candidate × reference combinations (e.g., 100 × 3 = 300 processes),
    // we run 3 processes (one per reference), each processing all 100 candidates sequentially
    //
    // Combine the reference indices with the candidates FASTA file
    ch_reference_analysis_input = ch_reference_indices
        .combine(candidates_fasta)
        .map { species, index_path, index_files, fasta_file ->
            [species, index_path, index_files, fasta_file]
        }

    //
    // #100 (defect 11): a run that can screen nothing must not exit 0.
    //
    // With the miRNA channel deliberately off (a value that resolves to zero species, the idiom
    // documented above) AND no alignment unit to run, every channel collected below is empty.
    // `collect()` emits nothing at all for an empty source -- unlike `toList()`, which emits an
    // empty list -- so AGGREGATE_RESULTS never ran, no reconciliation was ever published, and the
    // pipeline reported success having screened nothing: the exact failure this evidence contract
    // exists to prevent, reachable through the subworkflow's own disable idiom.
    //
    // Two changes, and both are needed:
    //
    //  * the three `collect()` calls below get an `ifEmpty([])` floor, so AGGREGATE_RESULTS always
    //    runs and always publishes a reconciliation -- including on the paths where a reference
    //    WAS configured but no analysis unit ran (every entry filtered out by type, every
    //    BUILD_BWA_INDEX crashed), where the aggregate has an expected plan to reconcile against
    //    and can therefore report each unit as failed;
    //
    //  * this guard aborts the run outright when BOTH channels are off, because the floor alone
    //    cannot make that case honest: with nothing requested the expected plan may itself be
    //    empty, and a reconciliation over an empty plan has no shortfall to report -- it is
    //    byte-comparable to a clean screen. A non-zero exit is the only outcome that cannot be
    //    mistaken for success, so that is what this configuration gets.
    //
    // Reassigned rather than forked off `references`, so the check adds no second consumer of an
    // existing channel: this is the one channel whose emptiness means "not one unit will align".
    //
    if (!ch_mirna_species_list && !ch_transcript_seed_species_list) {
        ch_reference_analysis_input = ch_reference_analysis_input.ifEmpty {
            error(
                "Nothing to screen: --mirna_species resolved to zero species and no usable transcriptome " +
                "reference was configured, so neither screening channel can run and no evidence can be " +
                "published. Provide --transcriptome_fastas or --transcriptome_indices, or leave " +
                "--mirna_species at its default."
            )
        }
    }

    //
    // MODULE: Run off-target analysis once per reference (all candidates in batch)
    //
    ch_transcriptome_analysis = channel.empty()
    ch_transcriptome_summary = channel.empty()
    ch_transcriptome_evidence = channel.empty()
    if (!(params.skip_transcriptome_alignment ?: false)) {
        OFFTARGET_ANALYSIS(
            ch_reference_analysis_input,
            max_hits,
            bwa_k,
            bwa_T,
            seed_start,
            seed_end
        )
        ch_versions = ch_versions.mix(OFFTARGET_ANALYSIS.out.versions)
        ch_transcriptome_analysis = OFFTARGET_ANALYSIS.out.analysis
        ch_transcriptome_summary = OFFTARGET_ANALYSIS.out.summary
        ch_transcriptome_evidence = OFFTARGET_ANALYSIS.out.evidence
    }

    //
    // Collect all analysis results for aggregation
    //
    // Aggregate once after all upstream analyses complete.
    // mix(...).collect() keeps the shape simple for miRNA-only and transcriptome+miRNA runs alike.
    // ifEmpty([]) is the #100 floor described above: an empty collect() emits nothing, which
    // silently withheld AGGREGATE_RESULTS altogether; an empty list runs it on nothing, which is
    // what publishes "these units were expected and none of them produced anything".
    ch_all_analysis = ch_transcriptome_analysis
        .mix(ch_mirna_analysis)
        .collect()
        .ifEmpty([])

    ch_all_summary = ch_transcriptome_summary
        .mix(ch_mirna_summary)
        .collect()
        .ifEmpty([])

    // Every per-unit #100 evidence envelope, from both channels. Staged as a `path` input (not
    // `val`, unlike analysis/summary above) so AGGREGATE_RESULTS's own reconciliation -- which
    // globs its OWN task working directory -- actually finds them, rather than reconciling
    // against an empty local directory and marking every species failed regardless of outcome.
    ch_all_evidence = ch_transcriptome_evidence
        .mix(ch_mirna_evidence)
        .mix(ch_transcript_seed_evidence)
        .collect()
        .ifEmpty([])

    //
    // MODULE: Aggregate all results
    //
    // transcriptome_species is `expected_species` (#100), not something derived from
    // ch_reference_indices: the aggregator must reconcile every species this run intended to
    // screen, including one whose BUILD_BWA_INDEX crashed and therefore never reached
    // ch_reference_indices at all.
    //
    AGGREGATE_RESULTS(
        ch_all_analysis,
        ch_all_summary,
        expected_species,
        evidence_plan,
        ch_all_evidence
    )
    ch_versions = ch_versions.mix(AGGREGATE_RESULTS.out.versions)

    emit:
    combined_analyses    = AGGREGATE_RESULTS.out.combined_analyses
    combined_summary     = AGGREGATE_RESULTS.out.combined_summary
    final_summary        = AGGREGATE_RESULTS.out.final_summary
    versions            = ch_versions
}
