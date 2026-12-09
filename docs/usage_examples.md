# Usage Examples

Scenario-driven snippets that build on the basics from [Getting Started](getting_started.md) and [Workflows](workflows.md). Each example combines Typer commands from `src/sirnaforge/` exactly as they run in production.

## Advanced Workflow Presets

### Publication-Quality Screen

```bash
pixi run --locked -e dev sirnaforge workflow TP53 \
  --output-dir tp53_publication \
  --top-n 50 \
  --gc-min 35 --gc-max 60 \
  --species "human,mouse,rat" \
  --design-mode mirna \
  --mirna-db mirgenedb \
  --mirna-species "human,mouse" \
  --modifications standard_2ome \
  --verbose
```

- Mirrors the stricter defaults enforced inside `sirnaforge/core/design.py` and `core/off_target.py` (multi-species alignments, miRNA-aware scoring, chemical modifications).
- Use the same flags inside Docker by prefixing with `docker run --rm -v $(pwd):/workspace -w /workspace ghcr.io/austin-s-h/sirnaforge:latest sirnaforge …`.

### Custom FASTA + Transcriptome Override

```bash
pixi run --locked -e dev sirnaforge workflow TP53 \
  --input-fasta examples/sample_transcripts.fasta \
  --transcriptome-fasta ensembl_mouse_cdna \
  --species "human,mouse" \
  --output-dir tp53_custom_inputs
```

- `--input-fasta` feeds the enumerator exactly the sequences you supply while still naming outputs with the positional gene argument.
- `--transcriptome-fasta` reindexes the transcriptome reference used by off-target analysis (local path, URL, or preset). Presets map to the cache registry defined in `sirnaforge/data/species_registry.py`.
- Pair with `--transcriptome-indices human:/refs/hs_cdna,mouse:/refs/mm_cdna` when you maintain your own cDNA indices (bowtie by default; add `--aligner bwa-mem2` for BWA indices) (the cDNA FASTA must be readable beside each prefix, and these are screened *in addition to* whatever `--species` resolves).

## Gene Search & Design Automations

### ZFN Constraint Composition

> **⚠️ EXPERIMENTAL.** The ZFN arm has known unfixed defects tracked in
> [#82](https://github.com/Austin-s-h/sirnaforge/issues/82); do not use ZFN output for any decision
> without independent validation. The right half-site below is the reverse complement
> (`CTTTTGCAGTTT`) of the published CCR5 (−) half-site `AAACTGCAAAAG`, because the published text
> matches no site at all under the default strand-pairing rule — see
> [ZFN Module Guide](zfn_module.md).

```bash
pixi run --locked -e dev sirnaforge zfn \
  --zfn-left-half-site GTCATCCTCATC \
  --zfn-right-half-site CTTTTGCAGTTT \
  --zfn-search-space ensembl_human_hg38_primary \
  --zfn-spacer-lengths 5,6 \
  --zfn-max-mismatches 2 \
  --zfn-max-mismatches-per-subfinger 1 \
  --zfn-subfinger-mutation "overall:3:substitution" \
  --zfn-subfinger-mutation "3:2:transition,transversion" \
  --output-dir zfn_panel_demo
```

- Use `--zfn-max-mismatches-per-subfinger` for the common baseline.
- Add `overall:...` constraints to cap mutation classes globally.
- Override individual subfingers with indexed entries when needed.

### Curated Transcript Panel

```bash
mkdir -p transcripts
for gene in TP53 BRCA1 EGFR KRAS; do
    pixi run --locked -e dev sirnaforge search "$gene" \
      --database ensembl \
      --output transcripts/${gene}.fasta \
      --verbose
done

pixi run --locked -e dev sirnaforge design transcripts/*.fasta \
  --output curated_panel.csv \
  --top-n 25 \
  --gc-min 40 --gc-max 55
```

- `sirnaforge search` talks to the live providers implemented in `sirnaforge/data/gene_search.py`; constraining `--database` avoids redundant API calls.
- `sirnaforge design` accepts globbed FASTA inputs, so you can mix curated transcripts before or after manual review.

## Batch Processing with QC Summaries

```bash
#!/usr/bin/env bash
set -euo pipefail

genes=(TP53 BRCA1 EGFR MYC KRAS)
out_dir="batch_$(date +%Y%m%d)"
mkdir -p "$out_dir"

for gene in "${genes[@]}"; do
  pixi run --locked -e dev sirnaforge workflow "$gene" \
    --output-dir "${out_dir}/${gene}" \
    --top-n 30 \
    --gc-min 35 --gc-max 60 \
    --species "human,mouse" \
    --verbose

  pass_csv="${out_dir}/${gene}/sirnaforge/candidates_pass.csv"
  total_csv="${out_dir}/${gene}/sirnaforge/candidates_all.csv"

  python - <<'PY'
import csv, pathlib, sys
pass_path, total_path = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
if not pass_path.exists() or not total_path.exists():
    raise SystemExit(f"Missing outputs for {pass_path.parent.parent.name}")
with total_path.open() as fh:
    total = sum(1 for _ in csv.DictReader(fh))
with pass_path.open() as fh:
    passing = sum(1 for _ in csv.DictReader(fh))
rate = 0 if total == 0 else passing * 100 / total
print(f"{pass_path.parent.parent.name}: {passing}/{total} ({rate:.1f}%)")
PY "$pass_csv" "$total_csv"
done
```

- Uses the exact CSV schema emitted by `workflow.py` (`sirnaforge/candidates_pass.csv` and `sirnaforge/candidates_all.csv`).
- Swap the inline Python block for pandas or DuckDB once you’re ready to integrate with LIMS.

## Design-Only with Chemical Modifications

```bash
pixi run --locked -e dev sirnaforge design custom_transcripts.fasta \
  --output custom_sirnas.csv \
  --top-n 50 \
  --gc-min 35 --gc-max 60 \
  --max-poly-runs 2 \
  --length 21 \
  --modifications fda_approved_onpattro
```

- Pattern files live in `examples/modification_patterns/` and are parsed by `sirnaforge/utils/modification_patterns.py`.
- Attach metadata afterwards with:

```bash
sirnaforge sequences annotate custom_sirnas.fasta modifications.json -o custom_sirnas_annotated.fasta
```

## miRNA-Biogenesis Mode

```bash
pixi run --locked -e dev sirnaforge workflow MIR21 \
  --design-mode mirna \
  --gc-min 32 --gc-max 52 \
  --top-n 60 \
  --mirna-db mirgenedb \
  --mirna-species "human" \
  --output-dir mirna_mode_demo
```

- Activates the alternative scoring weights and seed-cleanliness heuristics defined in `sirnaforge/models/sirna.py` (`DesignMode.MIRNA`).
- Expect additional `quality_flags` for miRNA-specific failures (dirty seed windows, lack of supplementary pairing, etc.).

## Nextflow Off-Target Pipeline Hand-Off

```bash
pixi run --locked -e dev sirnaforge workflow TP53 --output-dir tp53_nextflow

pixi run --locked -e dev sirnaforge offtarget \
  --input-candidates-fasta tp53_nextflow/off_target/input_candidates.fasta \
  --output-dir tp53_nextflow/off_target_results \
  --species "human,mouse"
```

- `off_target/input_candidates.fasta` contains both high-confidence and dirty-control guides.
- Name your own indices with `--transcriptome-indices human:/refs/hs_cdna,mouse:/refs/mm_cdna` for custom `bowtie-build` indices (or BWA builds with `--aligner bwa-mem2`) (readable cDNA FASTA required beside each prefix; the Ensembl defaults are still resolved unless `--transcriptome-fasta` narrows them).

## Docker-Friendly Pattern

Wrap any snippet with:

```bash
docker run --rm -v $(pwd):/workspace -w /workspace \
  ghcr.io/austin-s-h/sirnaforge:latest \
  sirnaforge <command> <args>
```

- The image caches Ensembl transcriptomes and miRNA databases (see {ref}`Installation → Docker <docker-full-bioinformatics-stack>`).
- Replace `--rm` with `--name sirnaforge_batch` for long-lived runs so you can inspect logs mid-execution.

## See Also

- [Getting Started](getting_started.md) — installation and your first workflow.
- [Workflows](workflows.md) — command-by-command explanations and output diagrams.
- [Scoring Overview](scoring.md) — interpret the metrics in `candidates_pass.csv`.
- [CLI Reference](cli_reference.md) — authoritative `--help` output captured during the docs build.
