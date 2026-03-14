from __future__ import annotations

from dataclasses import dataclass, field
from datetime import datetime, timezone
from enum import Enum
from pathlib import Path
from typing import Any


def utc_now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat()


class SessionStatus(str, Enum):
    AWAITING_INPUT = "awaiting_input"
    VALIDATING = "validating"
    RUNNING_QC = "running_qc"
    RUNNING_PCA = "running_pca"
    RUNNING_GWAS = "running_gwas"
    COMPLETED = "completed"
    FAILED = "failed"


class PhenotypeModel(str, Enum):
    BINARY = "binary"
    QUANTITATIVE = "quantitative"


@dataclass(slots=True)
class ValidationReport:
    valid: bool
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    sample_count: int = 0
    variant_count: int = 0
    phenotype_model: PhenotypeModel | None = None


@dataclass(slots=True)
class SessionManifest:
    session_id: str
    session_dir: Path
    status: SessionStatus = SessionStatus.AWAITING_INPUT
    created_at: str = field(default_factory=utc_now_iso)
    updated_at: str = field(default_factory=utc_now_iso)
    input_files: dict[str, str] = field(default_factory=dict)
    outputs: dict[str, str] = field(default_factory=dict)
    metadata: dict[str, Any] = field(default_factory=dict)
    last_error: str | None = None

    def touch(self) -> None:
        self.updated_at = utc_now_iso()

    def to_dict(self) -> dict[str, Any]:
        return {
            "session_id": self.session_id,
            "session_dir": str(self.session_dir),
            "status": self.status.value,
            "created_at": self.created_at,
            "updated_at": self.updated_at,
            "input_files": self.input_files,
            "outputs": self.outputs,
            "metadata": self.metadata,
            "last_error": self.last_error,
        }

    @classmethod
    def from_dict(cls, payload: dict[str, Any]) -> "SessionManifest":
        return cls(
            session_id=payload["session_id"],
            session_dir=Path(payload["session_dir"]),
            status=SessionStatus(payload["status"]),
            created_at=payload["created_at"],
            updated_at=payload["updated_at"],
            input_files=dict(payload.get("input_files", {})),
            outputs=dict(payload.get("outputs", {})),
            metadata=dict(payload.get("metadata", {})),
            last_error=payload.get("last_error"),
        )
