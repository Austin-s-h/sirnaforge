"""Pandera schemas for siRNAforge data validation.

This module defines pandera schemas for validating the structure and content
of various table-like outputs from the siRNAforge pipeline.

Modern schemas using class-based approach with type annotations for improved
type safety, error reporting, and maintainability.

Use schemas: MySchema.validate(df) - validation errors provide detailed feedback.
"""

from collections.abc import Callable

# ``Optional[Series[...]]`` is how pandera spells "this column may be absent", so UP045's
# ``X | None`` rewrite is not equivalent here. That is what every bare UP045 suppression below
# means, and it is stated here rather than restated on each of the 46 of them.
from typing import Any, Optional, TypeVar, cast

import pandas as pd
import pandera.pandas as pa
from pandera.pandas import DataFrameModel, Field
from pandera.typing.pandas import Series

from sirnaforge.models.policy import DECLARED_FILTER_IDS, FilterEvaluation

# Typed alias for pandera's dataframe_check decorator to satisfy mypy
F = TypeVar("F", bound=Callable[..., Any])
# Pandera's dataframe_check has a complex decorator signature; cast for mypy.
dataframe_check_typed = cast(Callable[[F], F], pa.dataframe_check)


# Schema configuration for better error reporting
class SchemaConfig:
    """Common configuration settings for all pandera schemas.

    Provides consistent validation behavior across all siRNAforge data schemas
    with type coercion, strict column checking, and flexible column ordering.
    """

    coerce = True
    strict = True  # Ensure no unexpected columns
    ordered = False  # Allow columns in any order


class SiRNACandidateSchema(DataFrameModel):
    """Validation schema for siRNA candidate results (CSV output).

    Ensures data integrity and biological validity of siRNA design results with
    comprehensive checks for sequence composition, thermodynamic parameters,
    and scoring metrics. Includes optimal value ranges for key metrics based
    on research-backed thermodynamic principles.

    Expected columns include sequences, thermodynamic scores (asymmetry, MFE,
    duplex stability), off-target counts, and composite quality scores.
    """

    class Config(SchemaConfig):
        """Schema configuration with improved error reporting."""

        description = "siRNA candidate validation schema"
        title = "SiRNA Design Results"
        # Allow DataFrames without modification columns (add as empty/null)
        add_missing_columns = True
        strict = False  # Don't reject DataFrames missing modification columns

    # Identity fields
    id: Series[str] = Field(description="Unique siRNA candidate identifier")
    transcript_id: Series[str] = Field(description="Source transcript ID (e.g., ENST00000123456)")
    position: Series[int] = Field(ge=1, description="1-based start position in transcript")

    # Sequence fields with validation
    guide_sequence: Series[str] = Field(description="Guide strand sequence (antisense, 19-23 nt)")
    passenger_sequence: Series[str] = Field(description="Passenger strand sequence (sense, 19-23 nt)")

    # Quantitative properties
    gc_content: Series[float] = Field(ge=0.0, le=100.0, description="GC content % (optimal: 35-60%)")
    asymmetry_score: Series[float] = Field(ge=0.0, le=1.0, description="Thermodynamic asymmetry score (optimal: ≥0.65)")
    paired_fraction: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="Fraction of guide bases paired in its own MFE structure (gates EXCESS_PAIRING, not scored)",
    )

    # Target-site accessibility from RNAplfold on the transcript. Windows are anchored on the
    # site's 3' end, the end the guide seed pairs. Null when no transcript context was available.
    target_accessibility_p: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="P(target-site 8 nt pairing guide positions 1-8 are unpaired); the scored term input",
        nullable=True,
        coerce=True,
    )
    target_accessibility_p_17mer: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="P(3'-most 17 nt of the target site are unpaired); reported only",
        nullable=True,
        coerce=True,
    )
    target_accessibility_p_site: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="P(the entire target site is unpaired); reported only",
        nullable=True,
        coerce=True,
    )

    # Thermodynamic details (nullable if backend not available)
    structure: Series[Any] = Field(description="Guide secondary structure in dot-bracket notation", nullable=True)
    mfe: Series[float] = Field(
        description="Guide minimum free energy in kcal/mol (0.0 = open chain, the physical floor)", nullable=True
    )
    duplex_stability_dg: Series[float] = Field(
        description="siRNA duplex ΔG in kcal/mol (fully paired 21mer: -32 to -43)", nullable=True
    )
    duplex_stability_score: Series[float] = Field(
        ge=0.0, le=1.0, description="Duplex stability score [0-1], normalized per nucleotide", nullable=True
    )
    dg_5p: Series[float] = Field(description="Guide 5' end ΔG kcal/mol (terminal 7 bp)", nullable=True)
    dg_3p: Series[float] = Field(description="Guide 3' end ΔG kcal/mol (terminal 7 bp)", nullable=True)
    delta_dg_end: Series[float] = Field(
        description="End asymmetry ΔΔG = dg_5p - dg_3p (optimal: +2 to +6)", nullable=True
    )
    melting_temp_c: Series[float] = Field(description="Duplex melting temperature °C (optimal: 60-78°C)", nullable=True)

    # Off-target analysis results
    off_target_screened: Series[bool] = Field(
        description="True if off-target screening ran (0 hits then means clean, not unscreened)",
        nullable=True,
        coerce=True,
    )
    off_target_count: Series[int] = Field(
        ge=0, description="Number of genuine off-target sites (on-target, ortholog, repeat excluded, goal: ≤3)"
    )

    # Hit classification metrics
    on_target_hits: Series[pd.Int64Dtype] = Field(
        ge=0, description="Hits classified as on-target (query gene in query species)", nullable=True, coerce=True
    )
    ortholog_hits: Series[pd.Int64Dtype] = Field(
        ge=0, description="Hits classified as ortholog (same gene, other species)", nullable=True, coerce=True
    )
    repeat_hits: Series[pd.Int64Dtype] = Field(
        ge=0, description="Hits classified as repeat element", nullable=True, coerce=True
    )
    ortholog_species: Series[str] = Field(
        description="Comma-separated canonical species with ortholog hits", nullable=True, coerce=True
    )

    # Repeat detection (design-time k-mer frequency check)
    repeat_flagged: Series[pd.BooleanDtype] = Field(
        description="True if guide exceeds repeat transcript-fraction threshold", nullable=True, coerce=True
    )
    repeat_transcript_fraction: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="Fraction of reference transcripts containing this guide",
        nullable=True,
        coerce=True,
    )

    # miRNA-specific columns (populated when design_mode == "mirna")
    # Using proper types with nullable=True for optional miRNA-mode fields
    guide_pos1_base: Series[str] = Field(
        description="Nucleotide at guide position 1 (for Argonaute selection)",
        nullable=True,
        coerce=True,
    )
    pos1_pairing_state: Series[str] = Field(
        description="Pairing state at position 1: perfect, wobble, or mismatch",
        nullable=True,
        coerce=True,
    )
    seed_class: Series[str] = Field(
        description="Seed match class: 6mer, 7mer-m8, 7mer-a1, or 8mer",
        nullable=True,
        coerce=True,
    )
    supp_13_16_score: Series[float] = Field(
        description="3' supplementary pairing score (positions 13-16)",
        nullable=True,
        coerce=True,
    )
    seed_7mer_hits: Series[pd.Int64Dtype] = Field(
        description="Number of 7mer seed matches in off-target analysis",
        nullable=True,
    )
    seed_8mer_hits: Series[pd.Int64Dtype] = Field(
        description="Number of 8mer seed matches in off-target analysis",
        nullable=True,
    )
    seed_hits_weighted: Series[float] = Field(
        description="Weighted seed hits by 3' UTR abundance (if expression data provided)",
        nullable=True,
        coerce=True,
    )
    off_target_seed_risk_class: Series[str] = Field(
        description="Off-target risk classification: low, medium, high",
        nullable=True,
        coerce=True,
    )

    # Transcript hit metrics
    transcript_hit_count: Series[int] = Field(ge=0, description="Number of input transcripts containing this guide")
    transcript_hit_fraction: Series[float] = Field(
        ge=0.0, le=1.0, description="Fraction of input transcripts hit by this guide (1.0 = all transcripts)"
    )

    # Reported, non-scoring evidence (both left the composite in issue #96)
    isoform_coverage: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="Protein-coding isoform coverage, reported and the optional gate input (null if none)",
        nullable=True,
        coerce=True,
    )
    conservation_score: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="Cross-species conservation fraction, reported only (null in single-species runs)",
        nullable=True,
        coerce=True,
    )
    empirical_score: Series[float] = Field(
        ge=0.0,
        le=1.0,
        description="Empirical design-rule score, reported and the min_empirical_score gate input",
        nullable=True,
        coerce=True,
    )

    # Scoring results. design_score and composite_score are different vectors over different term
    # sets and are not comparable; both are nullable because each exists only at its own stage.
    design_score: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Design-stage score on the active experimental design vector (null if a term could not be computed)",
        nullable=True,
        coerce=True,
    )
    composite_score: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Post-screen score on postscreen_{sirna,mirna}_v4 (null before screening)",
        nullable=True,
        coerce=True,
    )
    score_off_target: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Contribution of off-target term to composite score",
        nullable=True,
        coerce=True,
    )
    score_target_accessibility: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Contribution of target-site accessibility term to the score",
        nullable=True,
        coerce=True,
    )
    score_asymmetry: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Contribution of asymmetry term to the score",
        nullable=True,
        coerce=True,
    )
    score_gc_content: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Contribution of GC content term to the score",
        nullable=True,
        coerce=True,
    )
    score_ago_start: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Contribution of the Argonaute-start term (miRNA mode only)",
        nullable=True,
        coerce=True,
    )
    score_supp_13_16: Series[float] = Field(
        ge=0.0,
        le=100.0,
        description="Contribution of the 3' supplementary pairing term (miRNA mode only)",
        nullable=True,
        coerce=True,
    )
    scored_after_screening: Series[pd.BooleanDtype] = Field(
        description="True if composite_score was computed post-screening",
        nullable=True,
        coerce=True,
    )
    weight_set_version: Series[str] = Field(
        description="Scoring weight set version used for this candidate",
        nullable=True,
        coerce=True,
    )
    weight_vector: Series[str] = Field(
        description="Name of the exact weight vector that produced the score (recorded in the run manifest)",
        nullable=True,
        coerce=True,
    )

    # Quality control: allow legacy booleans or new status strings
    passes_filters: Series[Any] = Field(description="Filter result: PASS or failure reason (GC_OUT_OF_RANGE, etc.)")

    # What the resolved selection was willing to claim about the row -- distinct from
    # passes_filters, which only answers whether a gate rejected the candidate (#100). ``Optional``
    # (not just ``nullable``) so an older run's CSV that predates this column stays absent rather
    # than being materialised as a value by ``add_missing_columns``; check_selection_state_values
    # enforces the SelectionState vocabulary only on rows that actually carry it.
    selection_state: Optional[Series[str]] = Field(  # noqa: UP045
        description="SelectionState value: eligible | provisional_incomplete_evidence | "
        "withheld_incomplete_evidence | not_eligible | not_selected",
        nullable=True,
        coerce=True,
    )

    # The remaining columns build_candidate_row emits that this schema did not declare (#100): a
    # column absent here was never rejected (Config.strict=False), but also never validated, and
    # the empty-frame fallback that builds a zero-row CSV's header from to_schema().columns.keys()
    # dropped every one of them. Declared ``Optional`` throughout so an older CSV without them is
    # still valid, and so the empty-frame fallback can find them.
    screen_query_id: Optional[Series[str]] = Field(  # noqa: UP045
        description="Query id this candidate was screened under (qname on its hit rows)",
        nullable=True,
        coerce=True,
    )
    quality_issues: Optional[Series[str]] = Field(  # noqa: UP045
        description="Semicolon-joined list of detected quality concerns",
        nullable=True,
        coerce=True,
    )
    max_poly_run_length: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Longest run of identical adjacent bases in the guide; gate input", nullable=True
    )
    off_target_penalty: Optional[Series[float]] = Field(  # noqa: UP045
        ge=0,
        description="SUPERSEDED by score_off_target; kept for continuity, do not gate or rank on it",
        nullable=True,
        coerce=True,
    )
    on_target_confirmed: Optional[Series[bool]] = Field(  # noqa: UP045
        description="Whether any hit was recognised as the query gene",
        nullable=True,
        coerce=True,
    )
    undetermined_hits: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0,
        description="Hits whose class could not be decided because the hit species has no transcript index",
        nullable=True,
    )
    transcriptome_hits_total: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Total genuine off-target transcriptome hits (any mismatch count)", nullable=True
    )
    transcriptome_hits_0mm: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Perfect-match subset of transcriptome_hits_total (0 mismatches)", nullable=True
    )
    transcriptome_hits_1mm: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="1-mismatch subset of transcriptome_hits_total", nullable=True
    )
    transcriptome_hits_2mm: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="2-mismatch subset of transcriptome_hits_total", nullable=True
    )
    transcriptome_hits_seed_0mm: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Transcriptome hits with perfect seed match (positions 2-8), all species", nullable=True
    )
    transcriptome_hits_0mm_query: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Perfect-match liabilities in the query species (or unlabelled); gate input", nullable=True
    )
    transcriptome_hits_1mm_query: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="1-mismatch liabilities in the query species (or unlabelled); gate input", nullable=True
    )
    transcriptome_hits_2mm_query: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="2-mismatch liabilities in the query species (or unlabelled); gate input", nullable=True
    )
    mirna_hits_total: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Total miRNA seed match hits", nullable=True
    )
    mirna_hits_0mm_seed: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Perfect miRNA seed matches (positions 2-8)", nullable=True
    )
    mirna_hits_1mm_seed: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="miRNA seed matches with 1 mismatch in seed", nullable=True
    )
    mirna_hits_high_risk: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="High-risk miRNA hits (perfect seed + low offtarget_score)", nullable=True
    )
    mirna_hits_0mm_seed_query: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="Perfect miRNA seed matches labelled with the query species; gate input", nullable=True
    )
    mirna_hits_high_risk_query: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0, description="High-risk miRNA hits labelled with the query species; gate input", nullable=True
    )
    total_offtarget_hits_query: Optional[Series[pd.Int64Dtype]] = Field(  # noqa: UP045
        ge=0,
        description="Query-species transcriptome liabilities plus query-species miRNA hits; gate input",
        nullable=True,
    )

    # Chemical modification columns (optional, nullable)
    # Using add_missing_columns to auto-add with null values
    guide_overhang: Series[str] = Field(
        description="Guide strand 3' overhang sequence (e.g., dTdT, UU)",
        nullable=True,
        coerce=True,
    )
    guide_modifications: Series[str] = Field(
        description="Guide strand modification summary",
        nullable=True,
        coerce=True,
    )
    passenger_overhang: Series[str] = Field(
        description="Passenger strand 3' overhang sequence",
        nullable=True,
        coerce=True,
    )
    passenger_modifications: Series[str] = Field(
        description="Passenger strand modification summary",
        nullable=True,
        coerce=True,
    )

    # Variant-aware annotations (optional; populated when variant mode enabled)
    variant_mode: Series[str] = Field(
        description="Variant handling mode for this candidate (avoid/target/both)",
        nullable=True,
        coerce=True,
    )
    allele_specific: Series[bool] = Field(
        description="Whether the candidate is allele-specific due to variant context",
        nullable=True,
        coerce=True,
    )
    targeted_alleles: Series[str] = Field(
        description="JSON-encoded list of alleles this candidate targets",
        nullable=True,
        coerce=True,
    )
    overlapped_variants: Series[str] = Field(
        description="JSON-encoded list of overlapped variants",
        nullable=True,
        coerce=True,
    )

    # One observed-value column per declared filter (#100/#101): a client re-applying a gate's own
    # descriptor needs the value the gate actually compared, not only its verdict. Left as plain
    # nullable floats -- unlike the verdict columns below, an observed value has no fixed
    # vocabulary to check against, only a type. ``Optional`` so an older CSV without a given
    # filter's observed column is still valid rather than gaining a materialised null column.
    gc_content_min_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value gc_content_min was compared against", nullable=True, coerce=True
    )
    gc_content_max_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value gc_content_max was compared against", nullable=True, coerce=True
    )
    max_poly_runs_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_poly_runs was compared against", nullable=True, coerce=True
    )
    max_repeat_transcript_fraction_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_repeat_transcript_fraction was compared against", nullable=True, coerce=True
    )
    max_paired_fraction_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_paired_fraction was compared against", nullable=True, coerce=True
    )
    min_asymmetry_score_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value min_asymmetry_score was compared against", nullable=True, coerce=True
    )
    min_empirical_score_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value min_empirical_score was compared against", nullable=True, coerce=True
    )
    min_isoform_coverage_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value min_isoform_coverage was compared against", nullable=True, coerce=True
    )
    max_off_target_count_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_off_target_count was compared against", nullable=True, coerce=True
    )
    max_transcriptome_hits_0mm_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_transcriptome_hits_0mm was compared against", nullable=True, coerce=True
    )
    max_transcriptome_hits_1mm_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_transcriptome_hits_1mm was compared against", nullable=True, coerce=True
    )
    max_transcriptome_hits_2mm_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_transcriptome_hits_2mm was compared against", nullable=True, coerce=True
    )
    max_transcriptome_seed_perfect_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_transcriptome_seed_perfect was compared against", nullable=True, coerce=True
    )
    max_transcript_seed_sites_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed complementary transcript-seed site count", nullable=True, coerce=True
    )
    max_mirna_perfect_seed_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_mirna_perfect_seed was compared against", nullable=True, coerce=True
    )
    max_mirna_1mm_seed_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_mirna_1mm_seed was compared against", nullable=True, coerce=True
    )
    fail_on_high_risk_mirna_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value fail_on_high_risk_mirna was compared against", nullable=True, coerce=True
    )
    max_total_offtarget_hits_observed: Optional[Series[float]] = Field(  # noqa: UP045
        description="Observed value max_total_offtarget_hits was compared against", nullable=True, coerce=True
    )

    @dataframe_check_typed
    def check_passes_filters_values(cls, df: pd.DataFrame) -> bool:
        """Ensure passes_filters contains allowed filter status values.

        Derives the allow-list from SiRNACandidate.FilterStatus enum to prevent drift.
        """
        # Import here to avoid circular dependency
        from sirnaforge.models.sirna import SiRNACandidate  # noqa: PLC0415

        allowed_prefixes = {s.value for s in SiRNACandidate.FilterStatus}
        series = df["passes_filters"]

        def _ok(v: Any) -> bool:
            if isinstance(v, bool):
                return True
            if not isinstance(v, str):
                return False
            # Allow exact matches or strings that start with allowed prefixes (e.g., "TRANSCRIPTOME_PERFECT_MATCH (9 hits)")
            return v in allowed_prefixes or any(v.startswith(prefix) for prefix in allowed_prefixes)

        return bool(series.map(_ok).all())

    @dataframe_check_typed
    def check_selection_state_values(cls, df: pd.DataFrame) -> bool:
        """Ensure a present selection_state column only holds SelectionState values.

        Derives the allow-list from SelectionState to prevent drift. The column is declared
        ``Optional`` (see above), so an older CSV that predates it is not checked at all -- only a
        selection_state column that is actually present must spell one of the five known states.
        """
        if "selection_state" not in df.columns:
            return True
        # Import here to avoid circular dependency: sirna.py imports this module for
        # SiRNACandidateSchema.
        from sirnaforge.models.sirna import SelectionState  # noqa: PLC0415

        allowed = {s.value for s in SelectionState}
        series = df["selection_state"]
        return bool(series.map(lambda v: v is None or v in allowed).all())

    @dataframe_check_typed
    def check_filter_verdict_values(cls, df: pd.DataFrame) -> bool:
        """Ensure every present ``{filter_id}_verdict`` column holds a FilterEvaluation value.

        Derives the allow-list from FilterEvaluation to prevent drift, mirroring
        check_passes_filters_values. The verdict columns are not declared as schema fields at all
        (#100): declaring them would let ``add_missing_columns`` materialise a column an older
        run's CSV never had, so only columns actually present in the frame are checked here.
        """
        allowed = {v.value for v in FilterEvaluation}
        declared_columns = {f"{filter_id}_verdict" for filter_id in DECLARED_FILTER_IDS}
        verdict_columns = [
            column
            for column in df.columns
            if column in declared_columns or (column.startswith("species_liability_") and column.endswith("_verdict"))
        ]
        return all(bool(df[column].map(lambda v: v in allowed).all()) for column in verdict_columns)

    @dataframe_check_typed
    def check_sequence_lengths(cls, df: pd.DataFrame) -> bool:
        """Validate siRNA sequences are in functional range (19-23 nt)."""
        guide_lengths = df["guide_sequence"].str.len()
        passenger_lengths = df["passenger_sequence"].str.len()
        return bool(guide_lengths.between(19, 23).all() and passenger_lengths.between(19, 23).all())

    @dataframe_check_typed
    def check_nucleotide_sequences(cls, df: pd.DataFrame) -> bool:
        """Validate sequences contain only valid RNA/DNA bases."""
        guide_valid = df["guide_sequence"].str.match(r"^[ATCGU]+$").all()
        passenger_valid = df["passenger_sequence"].str.match(r"^[ATCGU]+$").all()
        return bool(guide_valid and passenger_valid)


class ORFValidationSchema(DataFrameModel):
    """Validation schema for open reading frame analysis results (tab-delimited output).

    Validates ORF detection and characterization results with proper handling
    of nullable fields for cases where no valid ORF is found. Includes metrics
    for transcript composition, ORF boundaries, codon usage, and GC content
    within coding regions.

    Used to validate outputs from ORF analysis tools and ensure data consistency
    for downstream siRNA target validation.
    """

    class Config(SchemaConfig):
        """Schema configuration."""

        description = "ORF validation analysis schema"
        title = "ORF Analysis Results"
        strict = False  # Allow different dtypes for nullable fields

    # Basic sequence information
    transcript_id: Series[str] = Field(description="Transcript identifier")
    sequence_length: Series[int] = Field(ge=1, description="Total transcript length in nucleotides")
    gc_content: Series[float] = Field(ge=0.0, le=100.0, description="Overall transcript GC content %")

    # ORF detection results
    orfs_found: Series[int] = Field(ge=0, description="Total number of open reading frames detected")
    has_valid_orf: Series[bool] = Field(description="True if transcript contains a valid protein-coding ORF")

    # Longest ORF details (nullable if no ORF found) - allowing flexible types
    longest_orf_start: Series[Any] = Field(description="Start position of longest ORF (1-based)", nullable=True)
    longest_orf_end: Series[Any] = Field(description="End position of longest ORF (1-based)", nullable=True)
    longest_orf_length: Series[Any] = Field(description="Longest ORF length in nucleotides", nullable=True)
    longest_orf_frame: Series[Any] = Field(description="Reading frame of longest ORF (0, 1, or 2)", nullable=True)

    # Codon information (nullable)
    start_codon: Series[Any] = Field(description="Start codon of longest ORF (usually ATG)", nullable=True)
    stop_codon: Series[Any] = Field(description="Stop codon of longest ORF (TAA, TAG, or TGA)", nullable=True)

    # ORF-specific GC content
    orf_gc_content: Series[Any] = Field(description="GC content % of the longest ORF region", nullable=True)

    # UTR/CDS characterization can be present in outputs but is not required by schema.
    # We intentionally omit these from the schema so tests with legacy columns still pass,
    # while Config.strict=False allows extra columns like utr5_length, utr3_length, etc.


class OffTargetHitsSchema(DataFrameModel):
    """DEPRECATED: Use MiRNAAlignmentSchema or GenomeAlignmentSchema instead.

    Legacy validation schema for off-target analysis results (TSV output).
    This schema is too generic and doesn't match actual BWA output format.

    **Migration Guide:**
    - For miRNA seed analysis → Use `MiRNAAlignmentSchema`
    - For transcriptome alignments → Use `GenomeAlignmentSchema`

    Will be removed in v0.3.0.
    """

    class Config(SchemaConfig):
        """Schema configuration with relaxed strictness for external tool outputs."""

        description = "DEPRECATED: Generic off-target schema"
        title = "Off-target Prediction Results (DEPRECATED)"
        strict = False  # More lenient for external tool outputs

    # Query information
    qname: Series[str] = Field(description="Query siRNA sequence identifier")

    # Target identification (nullable for no-hit cases)
    target_id: Series[Any] = Field(description="Off-target sequence/gene identifier", nullable=True)
    species: Series[Any] = Field(description="Target organism/species name", nullable=True)

    # Genomic location (nullable)
    chromosome: Series[Any] = Field(description="Chromosome or contig name", nullable=True)
    position: Series[Any] = Field(description="Genomic coordinate of potential off-target", nullable=True)
    strand: Series[Any] = Field(description="Strand orientation (+ or -)", nullable=True)

    # Alignment metrics (nullable)
    mismatches: Series[Any] = Field(description="Number of base mismatches with target", nullable=True)
    alignment_score: Series[Any] = Field(description="Sequence alignment score", nullable=True)
    offtarget_score: Series[Any] = Field(description="Off-target risk penalty score", nullable=True)

    # Target sequence with alignment (nullable)
    target_sequence: Series[Any] = Field(description="Aligned target sequence with mismatch notation", nullable=True)


class MiRNAAlignmentSchema(DataFrameModel):
    """Pandera schema for miRNA seed match alignment results (TSV/DataFrame).

    Validates tabular data from miRNA seed analysis (in-process scanner by default; BWA-MEM2 opt-in).
    Each row represents one alignment between an siRNA candidate
    and a miRNA seed region.

    **Use this for:**
    - Reading `*_mirna_analysis.tsv` files
    - Validating pandas DataFrames from miRNA analysis
    - Bulk operations on miRNA alignment results

    **Corresponding Pydantic model:** `models.off_target.MiRNAHit` (for single rows)
    """

    class Config(SchemaConfig):
        """Schema configuration."""

        description = "miRNA seed match alignment results"
        title = "miRNA Alignment DataFrame"
        strict = True  # Enforce exact column match
        coerce = True  # Auto-convert types

    # Query information
    qname: Series[str] = Field(description="Query siRNA sequence identifier")
    qseq: Series[str] = Field(
        str_matches=r"^[ATCGUN-]+$",
        description="Query sequence (siRNA candidate, uppercase nucleotides)",
    )

    # miRNA-specific fields
    species: Series[str] = Field(description="Species code (e.g., 'hsa', 'mmu')")
    database: Series[str] = Field(description="miRNA database source (mirgenedb, mirbase, etc.)")
    mirna_id: Series[str] = Field(description="miRNA identifier from database")

    # Alignment details
    coord: Series[int] = Field(ge=0, description="Alignment coordinate (0-based)")
    strand: Series[str] = Field(isin=["+", "-"], description="Strand orientation (+/-)")
    cigar: Series[str] = Field(description="CIGAR string describing alignment")
    mapq: Series[int] = Field(ge=0, le=255, description="Mapping quality (0-255)")

    # Scoring
    as_score: Series[pd.Int64Dtype] = Field(nullable=True, description="Alignment score (AS tag)")
    # See OffTargetHit.nm: a GUIDE-level distance, so clipped/inserted/bulged guide bases
    # count as mismatch-equivalents and nm >= the aligner's NM tag on partial or gapped hits.
    nm: Series[int] = Field(
        ge=0,
        description=(
            "Guide mismatch-equivalent count: aligner edit distance plus guide bases left "
            "unpaired by clipping or gaps (>= the NM tag)"
        ),
    )
    seed_mismatches: Series[int] = Field(ge=0, description="Mismatches in seed region (positions 2-8)")
    offtarget_score: Series[float] = Field(ge=0.0, description="Off-target penalty score")

    @dataframe_check_typed
    def validate_seed_mismatches(cls, df: pd.DataFrame) -> bool:
        """Ensure seed_mismatches <= nm (total mismatches)."""
        return bool((df["seed_mismatches"] <= df["nm"]).all())

    @dataframe_check_typed
    def validate_perfect_match_score(cls, df: pd.DataFrame) -> bool:
        """Perfect matches (nm=0) should have offtarget_score == 0.0 (highest risk)."""
        if df.empty:
            return True
        perfect_matches = df["nm"] == 0
        if perfect_matches.any():
            return bool((~perfect_matches | (df["offtarget_score"] == 0.0)).all())
        return True


class GenomeAlignmentSchema(DataFrameModel):
    """Pandera schema for genome/transcriptome off-target alignment results (TSV/DataFrame).

    Validates tabular data from BWA-MEM2 genome/transcriptome analysis.
    Each row represents one potential off-target alignment in the genome.

    **Use this for:**
    - Reading `*_analysis.tsv` files from genome alignment
    - Validating pandas DataFrames from transcriptome off-target analysis
    - Bulk operations on genome alignment results

    ``strict=True`` over 12 columns, and ``transcriptome/*_analysis.tsv`` no longer has only one shape: the
    workflow writes the seven classification columns back onto those files on any run whose aggregate
    came back header-only, so that artifact appears with 12 and with 19 columns and this schema
    rejects the wider one. Use :class:`AggregatedOffTargetSchema`, which accepts either, unless you
    specifically mean to require the producer's shape.

    **Corresponding Pydantic model:** `models.off_target.OffTargetHit` (for single rows)
    """

    class Config(SchemaConfig):
        """Schema configuration."""

        description = "Genome/transcriptome off-target alignment results"
        title = "Genome Alignment DataFrame"
        strict = True
        coerce = True

    # Query information
    qname: Series[str] = Field(description="Query siRNA sequence identifier")
    qseq: Series[str] = Field(
        str_matches=r"^[ATCGUN-]+$",
        description="Query sequence (siRNA candidate)",
    )

    # Reference provenance
    species: Series[str] = Field(description="Target species identifier (e.g., human, mouse)")

    # Target information
    rname: Series[str] = Field(description="Reference sequence name (chromosome/transcript)")

    # Alignment details
    coord: Series[int] = Field(ge=0, description="Alignment coordinate (0-based)")
    strand: Series[str] = Field(isin=["+", "-"], description="Strand orientation (+/-)")
    cigar: Series[str] = Field(description="CIGAR string describing alignment")
    mapq: Series[int] = Field(ge=0, le=255, description="Mapping quality (0-255)")

    # Scoring
    as_score: Series[pd.Int64Dtype] = Field(nullable=True, description="Alignment score (AS tag)")
    # See OffTargetHit.nm: a GUIDE-level distance, so clipped/inserted/bulged guide bases
    # count as mismatch-equivalents and nm >= the aligner's NM tag on partial or gapped hits.
    nm: Series[int] = Field(
        ge=0,
        description=(
            "Guide mismatch-equivalent count: aligner edit distance plus guide bases left "
            "unpaired by clipping or gaps (>= the NM tag)"
        ),
    )
    seed_mismatches: Series[int] = Field(ge=0, description="Mismatches in seed region (positions 2-8)")
    offtarget_score: Series[float] = Field(ge=0.0, description="Off-target penalty score")

    @dataframe_check_typed
    def validate_seed_mismatches(cls, df: pd.DataFrame) -> bool:
        """Ensure seed_mismatches <= nm (total mismatches)."""
        return bool((df["seed_mismatches"] <= df["nm"]).all())

    @dataframe_check_typed
    def validate_score_consistency(cls, df: pd.DataFrame) -> bool:
        """Perfect matches should have offtarget_score == 0.0 (highest risk)."""
        if df.empty:
            return True
        perfect_matches = df["nm"] == 0
        if perfect_matches.any():
            return bool((~perfect_matches | (df["offtarget_score"] == 0.0)).all())
        return True


HIT_CLASS_VALUES: tuple[str, ...] = ("on_target", "ortholog", "repeat", "off_target", "undetermined")
BOOLEAN_CELL_VALUES: tuple[str, ...] = ("True", "False")
#: How an ORTHOLOG verdict was evidenced. ``not_applicable`` is every non-ortholog row: a
#: symbol-heuristic ortholog is not a validated one, so the tiers are published, not assumed (#101).
ORTHOLOG_EVIDENCE_VALUES: tuple[str, ...] = ("gene_id", "symbol_heuristic", "not_applicable")
#: What every classification column holds on a row the producer wrote and no classifier has decided.
#: Mirrors ``core.hit_annotation.UNCLASSIFIED_CELL``; kept here rather than imported to avoid a
#: models -> core dependency.
UNCLASSIFIED_CELL_VALUE = "not_classified"


class AggregatedOffTargetSchema(GenomeAlignmentSchema):
    """Pandera schema for the *published* aggregated off-target table (`combined_offtargets.tsv`).

    `aggregate_offtarget_results` -- the producer, whichever entry point invokes it -- writes all
    seven classification columns, so the published column set no longer depends on how the run was
    started. On a row nothing has classified yet every one of them holds
    :data:`UNCLASSIFIED_CELL_VALUE`, which is why each column's vocabulary admits it: the verdicts
    are filled in place by the Python workflow, not appended as new columns.

    The columns stay **optional** so a table written by an earlier version, and the per-species
    `transcriptome/*_analysis.tsv` files as the aligner writes them, still validate against this schema.

    The flag columns are typed as strings over `("True", "False")` deliberately: these tables are
    read as text, and coercing the string `"False"` to `bool` yields `True`.
    """

    class Config(SchemaConfig):
        """Accept either published shape; reject columns from neither."""

        description = "Published aggregated off-target table, with or without the classification columns"
        title = "Aggregated Off-Target DataFrame"
        strict = True
        coerce = True

    hit_class: Optional[Series[str]] = Field(  # noqa: UP045
        isin=[*HIT_CLASS_VALUES, UNCLASSIFIED_CELL_VALUE],
        description="Persisted hit class; 'undetermined' means no reference existed to decide it",
    )
    matched_symbol: Optional[Series[str]] = Field(  # noqa: UP045
        str_length={"min_value": 1},
        description="Symbol that ESTABLISHED the class, or 'unknown'; not a per-hit gene name",
    )
    symbol_lookup_missing: Optional[Series[str]] = Field(  # noqa: UP045
        isin=[*BOOLEAN_CELL_VALUES, UNCLASSIFIED_CELL_VALUE],
        description="The hit species' index carries no symbol for this transcript",
    )
    hit_symbol: Optional[Series[str]] = Field(  # noqa: UP045
        str_length={"min_value": 1},
        description="Gene symbol resolved for rname, independent of class, or 'unknown'",
    )
    hit_symbol_missing: Optional[Series[str]] = Field(  # noqa: UP045
        isin=[*BOOLEAN_CELL_VALUES, UNCLASSIFIED_CELL_VALUE],
        description="hit_symbol could not be resolved for this row",
    )
    species_index_missing: Optional[Series[str]] = Field(  # noqa: UP045
        isin=[*BOOLEAN_CELL_VALUES, UNCLASSIFIED_CELL_VALUE],
        description="No transcript index exists for this row's species at all",
    )
    ortholog_evidence: Optional[Series[str]] = Field(  # noqa: UP045
        isin=[*ORTHOLOG_EVIDENCE_VALUES, UNCLASSIFIED_CELL_VALUE],
        description="Evidence tier behind an ORTHOLOG verdict; 'not_applicable' for every other class",
    )
