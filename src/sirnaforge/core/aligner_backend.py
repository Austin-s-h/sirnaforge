"""Backend definitions for transcriptome alignment and index handling."""

from __future__ import annotations

import re
import subprocess  # nosec B404
from dataclasses import dataclass
from functools import lru_cache
from typing import Literal

from sirnaforge.utils.subprocess_utils import _get_executable_path

AlignerName = Literal["bowtie", "bwa-mem2", "bwa-mem3"]

#: Default transcriptome aligner. bowtie 1 searches end to end (``-v``), so every site within the
#: mismatch budget is reported, with its mismatch positions; the BWA backends are seed-and-extend.
DEFAULT_ALIGNER: AlignerName = "bowtie"

#: Mismatches bowtie 1 may report per site (``-v``, 0-3). The gates read ``nm <= 2``. Raising it
#: multiplies the rows the screen holds and writes (see the CHANGELOG for measured memory).
DEFAULT_BOWTIE_MISMATCHES = 2
SUPPORTED_ALIGNERS: tuple[AlignerName, ...] = ("bowtie", "bwa-mem2", "bwa-mem3")


@dataclass(frozen=True, slots=True)
class AlignerBackend:
    """Executable and index contract for one supported aligner."""

    name: AlignerName
    version: str
    index_extensions: tuple[str, ...]


def normalize_aligner(value: str) -> AlignerName:
    """Validate a public backend selector."""
    if value not in SUPPORTED_ALIGNERS:
        raise ValueError(f"Unsupported aligner {value!r}; choose 'bowtie', 'bwa-mem2' or 'bwa-mem3'")
    return value


@lru_cache(maxsize=3)
def get_aligner_version(name: str) -> str | None:
    """Read the selected executable's version banner, or None when it is unavailable."""
    backend = normalize_aligner(name)
    executable = _get_executable_path(backend)
    if executable is None:
        return None
    try:
        completed = subprocess.run(  # nosec B603
            [executable, "--version" if backend == "bowtie" else "version"],
            capture_output=True,
            text=True,
            timeout=10,
            check=True,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    output = (completed.stdout or completed.stderr).strip()
    if backend == "bowtie":
        # "bowtie-align-s version 1.3.1" on the first line.
        banner = re.search(r"(?m)^\S+ version (\d+(?:\.\d+)+)", output)
        return banner.group(1) if banner else (output.splitlines()[0] if output else None)
    match = re.search(r"(?m)^(\d+(?:\.\d+)+(?:[-+][\w.-]+)?)$", output)
    return match.group(1) if match else (output.splitlines()[0] if output else None)


def aligner_identity(name: str) -> dict[str, str | None]:
    """Stable backend identity persisted with an index stamp."""
    backend = normalize_aligner(name)
    return {"name": backend, "version": get_aligner_version(backend)}
