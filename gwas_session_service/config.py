from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass(slots=True)
class QCConfig:
    """Standard GWAS quality-control thresholds."""

    maf: float = 0.01
    hwe: float = 1e-6
    geno: float = 0.01
    mind: float = 0.01
    heterozygosity_sd: float = 3.0
    indep_window_kb: int = 200
    indep_step_variants: int = 50
    indep_r2: float = 0.25
    rel_cutoff: float = 0.125
    pca_components: int = 10
    association_pcs: int = 10


@dataclass(slots=True)
class PipelineConfig:
    workspace: Path
    plink_binary: str = "plink"
    qc: QCConfig = field(default_factory=QCConfig)
    log_level: str = "INFO"

    def __post_init__(self) -> None:
        self.workspace = Path(self.workspace).expanduser().resolve()
