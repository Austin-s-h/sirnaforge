"""Backend selection reaches workflow configuration and reproducible search settings."""

from pathlib import Path

import pytest

from sirnaforge.workflow import SiRNAWorkflow, WorkflowConfig

pytestmark = pytest.mark.unit


@pytest.mark.parametrize("aligner", ["bowtie", "bwa-mem2", "bwa-mem3"])
def test_backend_selection_is_explicit_and_preserved(tmp_path: Path, aligner: str) -> None:
    """Backend selection is explicit and preserved."""
    config = WorkflowConfig(output_dir=tmp_path / "run", gene_query="test", aligner=aligner)
    assert config.aligner == aligner
    settings = SiRNAWorkflow._plan_search_settings({"aligner": config.aligner, "bwa_k": 12})
    assert settings["aligner"] == aligner
    assert settings["bwa_k"] == 12


def test_bowtie_is_the_workflow_default(tmp_path: Path) -> None:
    """A config that names no aligner screens with bowtie."""
    assert WorkflowConfig(output_dir=tmp_path / "run", gene_query="test").aligner == "bowtie"


def test_bad_backend_fails_before_output_creation(tmp_path: Path) -> None:
    """Bad backend fails before output creation."""
    output = tmp_path / "run"
    with pytest.raises(ValueError, match="Unsupported aligner"):
        WorkflowConfig(output_dir=output, gene_query="test", aligner="bwa")
    assert not output.exists()


def test_conflicting_backend_sources_fail_before_output_creation(tmp_path: Path) -> None:
    """Conflicting backend sources fail before output creation."""
    output = tmp_path / "run"
    with pytest.raises(ValueError, match="Conflicting aligner"):
        WorkflowConfig(
            output_dir=output,
            gene_query="test",
            aligner="bwa-mem3",
            nextflow_config={"aligner": "bowtie"},
        )
    assert not output.exists()


def test_bowtie_mismatch_budget_defaults_to_two_and_is_validated(tmp_path: Path) -> None:
    """The budget defaults to 2, is recorded in the plan settings, and rejects values bowtie cannot run."""
    assert WorkflowConfig(output_dir=tmp_path / "a", gene_query="test").bowtie_mismatches == 2
    assert WorkflowConfig(output_dir=tmp_path / "b", gene_query="test", bowtie_mismatches=3).bowtie_mismatches == 3
    assert SiRNAWorkflow._plan_search_settings({"aligner": "bowtie", "bowtie_mismatches": 2})["bowtie_mismatches"] == 2
    output = tmp_path / "c"
    with pytest.raises(ValueError, match="between 0 and 3"):
        WorkflowConfig(output_dir=output, gene_query="test", bowtie_mismatches=4)
    assert not output.exists()


@pytest.mark.parametrize(
    ("aligner", "expected"),
    [("bowtie", {"aligner": "bowtie", "bowtie_mismatches": 3}), ("bwa-mem2", {"aligner": "bwa-mem2"})],
)
def test_selected_aligner_and_budget_reach_the_nextflow_parameters(
    tmp_path: Path, aligner: str, expected: dict
) -> None:
    """The pipeline is told which aligner (and bowtie budget) to use, rather than falling back to its defaults."""
    config = WorkflowConfig(output_dir=tmp_path / "run", gene_query="test", aligner=aligner, bowtie_mismatches=3)
    params: dict = {}
    SiRNAWorkflow(config)._apply_aligner_params(params)
    assert params == expected
