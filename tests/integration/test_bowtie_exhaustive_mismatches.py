"""Planted-site regression: the default aligner reports every site within the mismatch budget.

A seed-and-extend aligner only reports a site that shares a long exact stretch with the guide, so
single- and double-mismatch sites went missing. Every site below is planted on a random contig,
on both strands, and must come back with its exact mismatch positions in guide coordinates.
"""

from __future__ import annotations

import itertools
import random
import shutil
from pathlib import Path

import pytest

from sirnaforge.core.aligner_backend import DEFAULT_ALIGNER
from sirnaforge.core.off_target import BwaAnalyzer, build_bwa_index, validate_index_files

pytestmark = [pytest.mark.integration, pytest.mark.requires_tools]

GUIDE = "CACCGGGAAAGCCACTTCCCC"
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}


def _revcomp(seq: str) -> str:
    return "".join(COMPLEMENT[base] for base in reversed(seq))


def _mutate(guide: str, positions: tuple[int, ...]) -> str:
    """Substitute each 1-based guide position with a different base."""
    bases = list(guide)
    for position in positions:
        bases[position - 1] = next(base for base in "ACGT" if base != bases[position - 1])
    return "".join(bases)


def _planted_reference(path: Path) -> dict[str, tuple[int, ...]]:
    """Write one contig per planted site; return contig name -> planted mismatch positions."""
    rng = random.Random(20261207)
    length = len(GUIDE)
    layouts: list[tuple[int, ...]] = [()] * 3
    layouts += [(p,) for p in range(1, length + 1)]
    layouts += list(itertools.combinations(range(1, length + 1), 2))
    layouts += [tuple(sorted(rng.sample(range(1, length + 1), 3))) for _ in range(60)]

    planted: dict[str, tuple[int, ...]] = {}
    records = []
    for index, positions in enumerate(layouts):
        strand = "plus" if index % 2 == 0 else "minus"
        site = _mutate(GUIDE, positions)
        # The guide pairs with the target; a minus-strand site is the reverse complement in the contig.
        stored = site if strand == "plus" else _revcomp(site)
        flank_5 = "".join(rng.choice("ACGT") for _ in range(120))
        flank_3 = "".join(rng.choice("ACGT") for _ in range(120))
        name = f"site{index:04d}_{strand}_nm{len(positions)}"
        planted[name] = positions
        records.append(f">{name}\n{flank_5}{stored}{flank_3}\n")
    path.write_text("".join(records), encoding="utf-8")
    return planted


@pytest.fixture(scope="module")
def screen(tmp_path_factory: pytest.TempPathFactory):
    """Index the planted reference once and screen the guide against it."""
    for tool in ("bowtie", "bowtie-build"):
        if shutil.which(tool) is None:
            pytest.skip(f"{tool} is not installed in this environment")
    work = tmp_path_factory.mktemp("planted")
    planted = _planted_reference(work / "planted.fa")
    index_prefix = work / "planted_bowtie_index"
    build_bwa_index(work / "planted.fa", index_prefix, aligner="bowtie")
    assert validate_index_files(index_prefix, tool="bowtie")
    analyzer = BwaAnalyzer(index_prefix)
    hits, outcome = analyzer.analyze_sequences_with_outcome({"guide": GUIDE})
    return planted, hits, outcome, index_prefix


def test_bowtie_is_the_default_aligner(screen) -> None:
    """The analyzer picks bowtie without being told to."""
    assert DEFAULT_ALIGNER == "bowtie"
    assert BwaAnalyzer("unused_prefix").aligner == "bowtie"


def test_every_site_within_two_mismatches_is_reported_with_exact_positions(screen) -> None:
    """Exact, one- and two-mismatch sites are found 100%, on both strands, with the planted positions."""
    planted, hits, outcome, _ = screen
    assert outcome.completed
    assert outcome.submitted == outcome.processed == 1

    by_site = {hit["rname"]: hit for hit in hits}
    expected = {name: positions for name, positions in planted.items() if len(positions) <= 2}
    assert expected, "the fixture must plant sites within the gate budget"

    missing = sorted(set(expected) - set(by_site))
    assert not missing, f"{len(missing)} of {len(expected)} sites within nm<=2 were not reported: {missing[:5]}"
    for name, positions in expected.items():
        hit = by_site[name]
        assert hit["mismatch_positions"] == list(positions), name
        assert hit["nm"] == len(positions), name
        assert hit["cigar"] == f"{len(GUIDE)}M", f"{name} was clipped: {hit['cigar']}"
        assert hit["strand"] == ("+" if "_plus_" in name else "-"), name


def test_default_budget_is_two_mismatches_and_three_is_opt_in(screen) -> None:
    """The default reports nothing beyond two mismatches; ``max_mismatches=3`` adds every three-mismatch site."""
    planted, hits, _, index_prefix = screen
    three = {name for name, positions in planted.items() if len(positions) == 3}
    assert max(hit["nm"] for hit in hits) <= 2
    assert not three & {hit["rname"] for hit in hits}

    wider, outcome = BwaAnalyzer(index_prefix, max_mismatches=3).analyze_sequences_with_outcome({"guide": GUIDE})
    assert outcome.completed
    assert three <= {hit["rname"] for hit in wider}
    assert max(hit["nm"] for hit in wider) <= 3


def test_a_guide_with_no_site_is_processed_not_lost(tmp_path: Path) -> None:
    """A guide with zero sites still counts as processed, so a clean screen is distinguishable from none."""
    for tool in ("bowtie", "bowtie-build"):
        if shutil.which(tool) is None:
            pytest.skip(f"{tool} is not installed in this environment")
    reference = tmp_path / "ref.fa"
    reference.write_text(f">contig\n{'ACGT' * 40}\n", encoding="utf-8")
    index_prefix = tmp_path / "ref_bowtie_index"
    build_bwa_index(reference, index_prefix, aligner="bowtie")

    hits, outcome = BwaAnalyzer(index_prefix).analyze_sequences_with_outcome({"lonely": "GGGGGGGGGGGGGGGGGGGGG"})

    assert hits == []
    assert outcome.completed
    assert outcome.submitted == outcome.processed == 1
