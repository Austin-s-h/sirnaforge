# Workflows

siRNAforge provides flexible workflows from quick gene-to-siRNA analysis to custom multi-step pipelines.

## Complete Workflow

The `workflow` command handles everything: gene search → design → scoring → filtering.

```bash
sirnaforge workflow TP53 --output-dir results/
```

(output-structure)=

### Output Structure

```
results/
├── sirnaforge/
│   ├── candidates_pass.csv          # ✓ Use these for experiments
│   └── candidates_all.csv           # All candidates with scores
├── transcripts/
│   ├── TP53_transcripts.fasta # Retrieved sequences
│   └── TP53_canonical.fasta   # Canonical isoform
├── logs/
│   └── workflow_summary.json  # Analysis statistics
└── off_target/
    └── input_candidates.fasta # For Nextflow pipeline
```

That tree is the default run. Two entries are conditional: `off_target/` stays empty under `--skip-off-targets` (the skip is honoured before any candidate FASTA is staged or any reference resolved), and `TP53_canonical.fasta` only appears on the gene-search path, so `--input-fasta` runs write just `<GENE>_transcripts.fasta`.

### Common Options

```bash
# Stricter quality filters
sirnaforge workflow TP53 --gc-min 35 --gc-max 55 --top-n 30

# More candidates
sirnaforge workflow BRCA1 --top-n 50

# Verbose output
sirnaforge workflow EGFR --verbose
```

## Step-by-Step Workflow

For more control, run individual commands:

```bash
# 1. Get transcripts
sirnaforge search TP53 -o transcripts.fasta

# 2. Design candidates
sirnaforge design transcripts.fasta -o candidates.csv --top-n 20
```

## Batch Processing

Process multiple genes efficiently:

```bash
for gene in TP53 BRCA1 EGFR KRAS; do
  sirnaforge workflow $gene --output-dir results/$gene
done
```

## ZFN Workflow

> ### ⚠️ EXPERIMENTAL — results are not decision-grade
>
> The ZFN arm ships **experimental** in 0.6.0 with known unfixed defects — half-site orientation
> handling, FokI seed-region weighting, off-target region classification, inverted
> `worst_site_score`/`best_offtarget_score` exports, and a default backend that rejects mismatch
> budgets above 3 — all tracked in
> [#82](https://github.com/Austin-s-h/sirnaforge/issues/82). **Do not use ZFN output for any
> decision without independent validation.** In particular the published CCR5 half-site pair does
> not match its own on-target site under the default strand-pairing rule, which also invalidates
> the ZFN validation runs recorded in this documentation set. See
> [ZFN Module Guide](zfn_module.md) for details.

Use the dedicated ZFN command when you want half-site constrained off-target discovery.

```bash
sirnaforge zfn \
  --zfn-left-half-site GTCATCCTCATC \
  --zfn-right-half-site CTTTTGCAGTTT \
  --zfn-search-space ensembl_human_hg38_primary \
  --zfn-spacer-lengths 5,6 \
  --zfn-max-mismatches 2 \
  --zfn-algorithm zfn_v2 \
  --output-dir zfn_output/
```

`CTTTTGCAGTTT` is the reverse complement of the published CCR5 (−) half-site `AAACTGCAAAAG`;
passing the published text verbatim returns 0 sites. Keep `--zfn-max-mismatches` at 3 or below
unless you also pass `--zfn-search-backend exhaustive_python`.

Expected artifacts:

- `zfn_output/sirnaforge/candidate_summary.json`
- `zfn_output/sirnaforge/offtarget_sites.csv`
- `zfn_output/logs/workflow_summary.json`

Advanced runtime controls:

- `SIRNAFORGE_ZFN_USE_NEXTFLOW=1` opts the public ZFN workflow into the embedded Nextflow route.
  The route runs the same typed, full-reference search in one process, preserving the direct path's
  backend, mismatch, seed and ranking settings without loading the whole genome once per shard.
  The direct Python route remains the default.
- `SIRNAFORGE_ZFN_SHARDING_JSON='{"enabled": true, "chunk_size_mb": 3, "overlap_bp": 40000}'` for custom shard/window behavior on large references.

(variant-targeting-documented-runs)=
## Variant Targeting (documented runs)

Five offline variant-resolution runs were executed with the bundled FASTA (`examples/sample_transcripts.fasta`) and demo VCF (`examples/variant_demo.vcf`). Minimal outputs live under `docs/documented_workflows/`:

- Summary: `docs/documented_workflows/variant_examples.json` (command, mode, min-af, resolved variants)
- Reports: `docs/documented_workflows/*/logs/resolved_variants.json`

Local VCF imports apply `--clinvar-filter-levels` to records identified by ClinVar
INFO fields (`CLNSIG` or `ALLELEID`) or a ClinVar accession. The default admits
Pathogenic, Likely pathogenic, and their combined classification. To include
Benign records, add `Benign` to the comma-separated list. Missing, unsupported,
or ambiguous clinical classifications stay unset and fail the ClinVar
allowlist. The original VCF INFO values are retained on imported records.

For multiallelic records, each ALT uses its own allele-specific `AF`, or its
`AC` divided by the site-wide `AN` when AF is unavailable. Missing frequency
evidence stays unset and bypasses the minimum-frequency filter.

Example commands mirrored in the summary:

```bash
# Avoid mode with default AF threshold
sirnaforge workflow TP53 --input-fasta examples/sample_transcripts.fasta --snp-file examples/variant_demo.vcf --variant-mode avoid --min-af 0.01 --output-dir workflow_output/avoid_baseline

# Target common alleles
sirnaforge workflow TP53 --input-fasta examples/sample_transcripts.fasta --snp-file examples/variant_demo.vcf --variant-mode target --min-af 0.03 --output-dir workflow_output/target_focus
```

## Docker Workflow

```bash
docker run --rm -v $(pwd):/data -w /data \
  ghcr.io/austin-s-h/sirnaforge:latest \
  sirnaforge workflow TP53 --output-dir results/
```

:::{note}
Inside the container, Nextflow uses the `local` profile automatically—no Docker-in-Docker needed.
:::

(nextflow-pipeline)=
## Nextflow Pipeline

siRNAforge runs off-target analysis via an embedded Nextflow workflow.

### Off-target analysis flow (mRNA + miRNA seed)

The `SIRNA_OFFTARGET_ANALYSIS` subworkflow runs two independent scans over the same
candidate FASTA and aggregates them into a single report. The **miRNA seed scan always
runs** (lightweight, no reference download beyond the miRNA database); the
**transcriptome scan is conditional** on a reference being supplied via
`--transcriptome_fastas` or `--transcriptome_indices`. There is no genomic scan for siRNA/miRNA:
siRNA acts on mRNA, so the transcriptome is the reference for on- and off-target alike (#99).

```{mermaid}
flowchart TD
    IN["Candidate guide FASTA<br/>(from design, or --input-candidates-fasta)"]

    IN --> MIR
    IN --> GATE

    subgraph MIRNA["miRNA seed scan — ALWAYS runs (MIRNA_SEED_ANALYSIS)"]
        direction TB
        MIR["run_mirna_seed_analysis()<br/>default db: mirgenedb<br/>default species: chicken,rat,mouse,human,macaque"]
        MIR --> SEED["Extract guide seed = guide positions 2-8"]
        SEED --> SCAN["Scan seed across every miRNA<br/>backend: pyahocorasick (exhaustive_python oracle)"]
        SCAN --> RAW["RAW alignments: seed match at any offset<br/>(*_mirna_analysis_raw.tsv)"]
        RAW --> FILT{"guide seed on the miRNA's<br/>own seed region?<br/>0-based coord == seed_start-1"}
        FILT -->|yes| HIT["Counted hit<br/>(*_mirna_analysis.tsv, total_hits)"]
        FILT -->|"no (e.g. 3' region)"| RAWONLY["Retained in *_raw only,<br/>NOT a hit"]
    end

    GATE{"--transcriptome_fastas /<br/>--transcriptome_indices<br/>provided?"}
    GATE -->|no| SKIP["Transcriptome scan skipped<br/>(miRNA-only run)"]
    GATE -->|yes| TXSCAN

    subgraph TXSCAN["Transcriptome scan — CONDITIONAL"]
        direction TB
        BIDX["BUILD_BWA_INDEX<br/>(only for FASTA inputs; indices reused as-is)"]
        BIDX --> OT["OFFTARGET_ANALYSIS per species<br/>run_bwa_alignment_analysis()<br/>one aligner session (bowtie by default), all candidates"]
        OT --> GHITS["Per-species alignments + seed_mismatches<br/>(species_analysis.tsv)"]
    end

    HIT --> AGG
    RAWONLY --> AGG
    GHITS --> AGG
    SKIP --> AGG

    subgraph AGGREGATE["AGGREGATE_RESULTS"]
        direction TB
        AGG["aggregate_results_cli()"]
        AGG --> AMIR["aggregate_mirna_results()"]
        AGG --> AGEN["aggregate_offtarget_results()<br/>(miRNA files excluded)"]
    end

    AMIR --> OUT["combined_*.tsv / combined*.json<br/>final_summary.txt"]
    AGEN --> OUT
```

Both scans compute `seed_mismatches` over the same seed window (guide positions 2–8), but
they answer different questions: the transcriptome scan finds where a guide aligns in the
target transcriptome (bowtie 1), while the miRNA scan asks whether a guide's seed mimics a
known miRNA seed. Only seed-region matches count as miRNA hits; perfect matches elsewhere in
a miRNA are kept as raw records for transparency but are not off-target hits. See
[Models & Scoring](models_and_scoring.md) for the scoring details.

```bash
# Full workflow (includes embedded Nextflow off-target analysis)
sirnaforge workflow TP53 --output-dir results/

# Off-target only (runs the embedded Nextflow workflow)
sirnaforge offtarget \
  --input-candidates-fasta results/off_target/input_candidates.fasta \
  --output-dir results/off_target \
  --species "human,mouse"
```

Advanced: discover and run the embedded pipeline directly:

```bash
PIPELINE_NF=$(pixi run --locked -e dev python -c "from sirnaforge.pipeline.nextflow.runner import NextflowRunner; print(NextflowRunner().get_main_workflow())")
nextflow run "$PIPELINE_NF" --help
```

## Developer Validation Notes

For maintainers and advanced users validating the internal ZFN Nextflow bridge behavior (including `pixi run --locked --manifest-path ... -e dev` usage outside repository root), see:

- [ZFN Nextflow Bridge: Sanity Validation](developer/zfn_nextflow_bridge_validation.md)
