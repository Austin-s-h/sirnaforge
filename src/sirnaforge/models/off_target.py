"""Pydantic models for off-target analysis data structures.

This module provides validated data models for:
- Alignment results (transcriptome aligner hits and miRNA seed matches)
- Aggregated off-target summaries
- Analysis metadata and statistics

Using Pydantic ensures type safety, automatic validation, and clean
serialization to JSON/TSV formats.
"""

import re
from abc import ABC, abstractmethod
from datetime import datetime
from enum import Enum
from pathlib import Path
from typing import Any, ClassVar

from pydantic import BaseModel, Field

from sirnaforge.utils.typed_decorators import field_serializer_typed, field_validator_typed


class AlignmentStrand(str, Enum):
    """Genomic strand orientation."""

    FORWARD = "+"
    REVERSE = "-"


class AnalysisMode(str, Enum):
    """BWA alignment analysis mode."""

    MIRNA_SEED = "mirna_seed"
    TRANSCRIPTOME = "transcriptome"


class MiRNADatabase(str, Enum):
    """Supported miRNA database sources.

    Values correspond to database identifiers used by MiRNADatabaseManager.
    Using str enum allows seamless string comparison while providing validation.
    """

    MIRGENEDB = "mirgenedb"  # MirGeneDB - high-confidence, manually curated
    MIRBASE = "mirbase"  # miRBase - comprehensive, all mature miRNAs
    MIRBASE_HIGH_CONF = "mirbase_high_conf"  # miRBase high-confidence subset
    MIRBASE_HAIRPIN = "mirbase_hairpin"  # miRBase precursor hairpins
    TARGETSCAN = "targetscan"  # TargetScan miRNA family data


# Base classes for shared functionality
class BaseAlignmentHit(BaseModel, ABC):
    """Base class for alignment hits with common fields and validators.

    This abstract base class contains all shared fields and validation logic
    for both off-target and miRNA alignment hits.
    """

    model_config = {"frozen": False, "validate_assignment": True}

    # Query information (common to all hits)
    qname: str = Field(description="Query siRNA sequence identifier")
    qseq: str = Field(description="Query sequence (siRNA candidate)")

    # Alignment details (common to all hits)
    coord: int = Field(ge=0, description="Alignment coordinate (0-based)")
    strand: AlignmentStrand = Field(description="Strand orientation")
    cigar: str = Field(description="CIGAR string describing alignment")
    mapq: int = Field(ge=0, le=255, description="Mapping quality (0-255)")

    # Scoring (common to all hits)
    as_score: int | None = Field(default=None, description="Alignment score (AS tag)")
    # nm is a GUIDE-level distance, not the aligner's NM tag: clipped, inserted and bulged
    # bases are mismatch-equivalents because those guide positions never paired with the
    # target, so nm >= NM for any partial or gapped alignment. The mismatch-stratified
    # transcriptome_hits_{0,1,2}mm counters are read off this field, which is what keeps a
    # 15M6S "NM:i:0" partial hit out of the perfect-match stratum.
    nm: int = Field(
        ge=0,
        description=(
            "Guide mismatch-equivalent count: aligner edit distance plus guide bases left "
            "unpaired by clipping or gaps (>= the NM tag)"
        ),
    )
    seed_mismatches: int = Field(ge=0, description="Mismatches in seed region (positions 2-8)")
    offtarget_score: float = Field(ge=0.0, description="Off-target penalty score")

    @field_validator_typed("qseq")
    @classmethod
    def validate_sequence(cls, v: str) -> str:
        """Ensure sequence contains only valid nucleotide characters."""
        if not v:
            raise ValueError("Query sequence cannot be empty")
        valid_chars = set("ATCGUN-")
        if not set(v.upper()).issubset(valid_chars):
            raise ValueError(f"Invalid nucleotide characters in sequence: {v}")
        return v.upper()

    @field_validator_typed("cigar")
    @classmethod
    def validate_cigar(cls, v: str) -> str:
        """Basic CIGAR string validation."""
        if not v or v == "*":
            return v
        # CIGAR should be numbers followed by operation letters
        if not re.match(r"^(\d+[MIDNSHPX=])+$", v):
            raise ValueError(f"Invalid CIGAR string format: {v}")
        return v

    #: The TSV column order, declared once per subclass. ``to_dict`` is keyed on it and
    #: :meth:`tsv_header` is joined from it, so a header cannot drift from the row beneath it --
    #: both are written to the same file by ``core/off_target.py``.
    TSV_COLUMNS: ClassVar[tuple[str, ...]]

    @abstractmethod
    def _tsv_values(self) -> dict[str, Any]:
        """Serialised value per column name; ordering is :attr:`TSV_COLUMNS`'s job, not this one's."""

    def to_dict(self) -> dict[str, Any]:
        """Convert to dictionary for TSV/JSON serialization, in :attr:`TSV_COLUMNS` order."""
        values = self._tsv_values()
        return {column: values[column] for column in self.TSV_COLUMNS}

    def to_tsv_row(self) -> str:
        """Convert to TSV row format."""
        d = self.to_dict()
        return "\t".join(str(d[k]) for k in d)

    @classmethod
    def tsv_header(cls) -> str:
        """Get TSV header line."""
        return "\t".join(cls.TSV_COLUMNS)


class OffTargetHit(BaseAlignmentHit):
    """Single off-target alignment hit from BWA analysis.

    Represents one potential off-target binding site identified by
    sequence alignment against a reference genome or transcriptome.
    """

    # Target information (specific to genome/transcriptome hits)
    species: str = Field(description="Reference species identifier for this hit")
    rname: str = Field(description="Reference sequence identifier (chromosome, transcript, etc.)")

    TSV_COLUMNS: ClassVar[tuple[str, ...]] = (
        "qname",
        "qseq",
        "species",
        "rname",
        "coord",
        "strand",
        "cigar",
        "mapq",
        "as_score",
        "nm",
        "seed_mismatches",
        "offtarget_score",
    )

    def _tsv_values(self) -> dict[str, Any]:
        """Serialised value per column name."""
        return {
            "qname": self.qname,
            "qseq": self.qseq,
            "species": self.species,
            "rname": self.rname,
            "coord": self.coord,
            "strand": self.strand.value,
            "cigar": self.cigar,
            "mapq": self.mapq,
            "as_score": self.as_score if self.as_score is not None else "NA",
            "nm": self.nm,
            "seed_mismatches": self.seed_mismatches,
            "offtarget_score": self.offtarget_score,
        }


class MiRNAHit(BaseAlignmentHit):
    """Single miRNA seed match hit from BWA analysis.

    Represents a potential miRNA-like seed match identified by
    alignment against miRNA databases.
    """

    # miRNA-specific information
    species: str = Field(description="Species of miRNA database")
    database: MiRNADatabase | str = Field(
        description="miRNA database source (mirgenedb, mirbase, mirbase_high_conf, etc.)"
    )
    mirna_id: str = Field(description="miRNA identifier (e.g., hsa-miR-21-5p)")

    TSV_COLUMNS: ClassVar[tuple[str, ...]] = (
        "qname",
        "qseq",
        "species",
        "database",
        "mirna_id",
        "coord",
        "strand",
        "cigar",
        "mapq",
        "as_score",
        "nm",
        "seed_mismatches",
        "offtarget_score",
    )

    def _tsv_values(self) -> dict[str, Any]:
        """Serialised value per column name."""
        return {
            "qname": self.qname,
            "qseq": self.qseq,
            "species": self.species,
            "database": self.database,
            "mirna_id": self.mirna_id,
            "coord": self.coord,
            "strand": self.strand.value,
            "cigar": self.cigar,
            "mapq": self.mapq,
            "as_score": self.as_score if self.as_score is not None else "NA",
            "nm": self.nm,
            "seed_mismatches": self.seed_mismatches,
            "offtarget_score": self.offtarget_score,
        }


class BaseSummary(BaseModel):
    """Base class for analysis summary statistics with common metadata fields."""

    model_config = {"frozen": False}

    candidate_id: str = Field(description="Candidate identifier")
    total_sequences: int = Field(ge=0, description="Number of sequences analyzed")
    total_hits: int = Field(
        ge=0,
        description="Total validated hits (high-quality seed region matches)",
    )

    # Common metadata
    timestamp: str = Field(default_factory=lambda: datetime.now().isoformat(), description="Analysis timestamp")
    status: str = Field(default="completed", description="Analysis status")
    # Kept separate from `status`, which `aggregate_offtarget_results` already reads as a free-text
    # value ("completed"/"failed"/"partial"): this carries the #100 four-value ExecutionOutcome
    # vocabulary (complete/failed/not_requested/censored) so a censored-but-technically-completed
    # run is distinguishable from a clean one without repurposing a field another reader depends on.
    evidence_status: str | None = Field(
        default=None, description="ExecutionOutcome.status value (complete/failed/not_requested/censored), if known"
    )


class AnalysisSummary(BaseSummary):
    """Summary statistics for a single candidate's off-target analysis."""

    species: str = Field(description="Target species analyzed")
    mode: AnalysisMode = Field(description="Analysis mode used")

    # Alignment statistics
    mean_mapq: float | None = Field(default=None, ge=0.0, le=255.0, description="Mean mapping quality")
    # Mean of OffTargetHit.nm, which is a GUIDE-level distance rather than the aligner's NM tag,
    # so this value rose for any run containing clipped or gapped hits (a 15M6S/NM:i:0 hit
    # contributes 6, not 0). It is not comparable with the same field from a pre-0.6.0 summary
    # JSON, and it is not the aligner's mean edit distance.
    mean_mismatches: float | None = Field(
        default=None,
        ge=0.0,
        description=(
            "Mean guide mismatch-equivalent count over hits (mean of nm, not of the aligner's "
            "NM tag; counts guide bases left unpaired by clipping or gaps)"
        ),
    )
    mean_seed_mismatches: float | None = Field(default=None, ge=0.0, description="Mean seed region mismatches")


class MiRNASummary(BaseSummary):
    """Summary statistics for miRNA seed match analysis.

    The counts come in matched pairs, and the two levels must not be mixed: ``total_hits`` and
    ``filtered_hits_per_species`` are seed-region hits, while ``total_raw_alignments`` and
    ``hits_per_species`` are every alignment the scan produced. Each total is the sum of its
    own per-species mapping. Every species in ``species_analyzed`` appears in both mappings,
    reading 0 when it contributed nothing -- an absent key would be indistinguishable from a
    species that was screened and came back clean.

    Beware that ``AggregatedMiRNASummary.hits_per_species`` carries the same name at the
    filtered level, because aggregation reads the filtered analysis files: it reconciles with
    ``filtered_hits_per_species`` here, not with ``hits_per_species``.
    """

    mirna_database: MiRNADatabase | str = Field(description="miRNA database used (mirgenedb, mirbase, etc.)")
    species_analyzed: list[str] = Field(description="List of species analyzed")
    hits_per_species: dict[str, int] = Field(
        default_factory=dict,
        description="Raw alignment counts by species (includes low-quality matches)",
    )
    filtered_hits_per_species: dict[str, int] = Field(
        default_factory=dict,
        description="Seed-region hit counts by species (the per-species breakdown of total_hits)",
    )
    total_raw_alignments: int = Field(
        default=0,
        ge=0,
        description="Total raw alignments across all species (sum of hits_per_species)",
    )

    # Analysis parameters
    parameters: dict[str, Any] = Field(
        default_factory=lambda: {"seed_start": 2, "seed_end": 8, "mode": "mirna_seed"},
        description="Analysis parameters",
    )


class BaseAggregatedSummary(BaseModel):
    """Base class for aggregated analysis summaries with common fields."""

    model_config = {"frozen": False}

    species_analyzed: list[str] = Field(description="List of species analyzed")
    analysis_files_processed: int = Field(ge=0, description="Number of analysis files processed")

    # Common file paths
    combined_tsv: Path | None = Field(default=None, description="Path to combined TSV file")
    combined_json: Path | None = Field(
        default=None,
        description="Deprecated: no longer written. Kept so an archived run's summary still parses.",
    )
    summary_file: Path | None = Field(default=None, description="Path to summary file")

    # Common metadata
    timestamp: str = Field(default_factory=lambda: datetime.now().isoformat(), description="Aggregation timestamp")

    @field_serializer_typed("combined_tsv", "combined_json", "summary_file")
    def serialize_path(self, path: Path | None) -> str | None:
        """Serialize Path objects to strings for JSON compatibility."""
        return str(path) if path is not None else None


class AggregatedOffTargetSummary(BaseAggregatedSummary):
    """Summary of aggregated off-target results across multiple candidates and genomes."""

    total_results: int = Field(ge=0, description="Total off-target hits aggregated")
    hits_per_species: dict[str, int] = Field(
        default_factory=dict,
        description="Hit counts keyed by the species label present in aggregated TSVs",
    )
    human_hits: int = Field(
        default=0,
        ge=0,
        description="Total hits assigned to the human species bucket",
    )
    other_species_hits: int = Field(
        default=0,
        ge=0,
        description="Hits assigned to non-human species (per-species detail available in hits_per_species)",
    )
    species_file_counts: dict[str, int] = Field(
        default_factory=dict,
        description="Count of *_analysis.tsv files DISCOVERED per requested species (not necessarily usable)",
    )
    usable_species_file_counts: dict[str, int] = Field(
        default_factory=dict,
        description="Count of *_analysis.tsv files per species that were read and validated",
    )
    rejected_species_files: dict[str, list[str]] = Field(
        default_factory=dict,
        description=(
            "Per species, one 'filename: reason' entry for every discovered analysis file that could "
            "not be read or validated. The field a per-species rejection is carried in"
        ),
    )
    species_screened: list[str] = Field(
        default_factory=list,
        description=(
            "Species with at least one usable alignment file. The positive evidence that a search ran: "
            "a species absent from this list has no hit count, not a hit count of zero"
        ),
    )
    unscreened_species: list[str] = Field(
        default_factory=list,
        description=(
            "Species requested for analysis with no usable alignment evidence, whether because no file "
            "was produced or because every file was rejected (superset of missing_species)"
        ),
    )
    missing_species: list[str] = Field(
        default_factory=list,
        description="Species requested for analysis that produced no transcriptome alignment files at all",
    )
    status: str = Field(
        default="completed",
        description="Aggregation status: completed only when every requested species was screened",
    )


class AggregatedMiRNASummary(BaseAggregatedSummary):
    """Summary of aggregated miRNA results across multiple candidates."""

    total_mirna_hits: int = Field(ge=0, description="Total miRNA seed matches")
    mirna_database: MiRNADatabase | str = Field(description="miRNA database used (mirgenedb, mirbase, etc.)")

    hits_per_species: dict[str, int] = Field(default_factory=dict, description="Hit counts by species")
    hits_per_candidate: dict[str, int] = Field(default_factory=dict, description="Hit counts by candidate")
    human_hits: int = Field(
        default=0,
        ge=0,
        description="miRNA hits bucketed as human (aliases handled via utils.species)",
    )
    other_species_hits: int = Field(
        default=0,
        ge=0,
        description="miRNA hits assigned to non-human species",
    )

    total_candidates: int = Field(ge=0, description="Total candidates analyzed")

    # Mirrors AggregatedOffTargetSummary's positive-evidence pair, so a species with no rows in
    # combined_mirna_hits.tsv is distinguishable from a species that was never actually screened.
    # Unlike the transcriptome side, one candidate's *_mirna_analysis.tsv already spans every
    # requested species, so file presence carries no per-species signal here -- the #100 evidence
    # envelope is the only positive signal available. No envelope is therefore no signal: a run that
    # never wrote one (pre-#100, or run_mirna_seed_analysis called without evidence_dir) claims
    # nothing screened rather than everything. The permissive reading was removed with #100 because
    # it was reached on every real pipeline run -- the envelopes were never staged where this
    # aggregate searched -- so absence of evidence was being reported as a complete screen.
    species_screened: list[str] = Field(
        default_factory=list,
        description="Species with a COMPLETE mirna_seed evidence envelope from at least one candidate",
    )
    unscreened_species: list[str] = Field(
        default_factory=list,
        description="Requested species with no COMPLETE mirna_seed evidence envelope from any candidate",
    )
