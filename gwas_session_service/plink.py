from __future__ import annotations

import shlex
import subprocess
from pathlib import Path

from .exceptions import PlinkExecutionError


class PlinkRunner:
    """Execute PLINK commands and write detailed logs to disk."""

    def __init__(self, binary: str = "plink") -> None:
        self.binary = binary

    def run(self, arguments: list[str], log_path: Path) -> subprocess.CompletedProcess[str]:
        command = [self.binary, *arguments]
        completed = subprocess.run(command, capture_output=True, text=True, check=False)
        log_path.parent.mkdir(parents=True, exist_ok=True)
        log_path.write_text(
            "\n".join([
                f"COMMAND: {shlex.join(command)}",
                "",
                "STDOUT:",
                completed.stdout,
                "",
                "STDERR:",
                completed.stderr,
            ]),
            encoding="utf-8",
        )
        if completed.returncode != 0:
            raise PlinkExecutionError(
                f"PLINK failed with exit code {completed.returncode}. See log: {log_path}"
            )
        return completed
