from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from .config import QCConfig
from .plink import PlinkRunner


@dataclass(slots=True)
class QCSummary:
    initial_samples: int
    initial_variants: int
    final_samples: int
    final_variants: int
    qc_dataset_prefix: Path


class QCPipeline:
    """Run a standard GWAS QC workflow."""

    def __init__(self, plink_runner: PlinkRunner, qc_config: QCConfig) -> None:
        self.plink_runner = plink_runner
        self.qc_config = qc_config

    def run(self, dataset_prefix: Path, qc_dir: Path, logs_dir: Path) -> QCSummary:
        qc_dir.mkdir(parents=True, exist_ok=True)
        initial_samples = self._count_lines(dataset_prefix.with_suffix(".fam"))
        initial_variants = self._count_lines(dataset_prefix.with_suffix(".bim"))

        standard_prefix = qc_dir / "standard_qc"
        self.plink_runner.run(
            [
                "--bfile", str(dataset_prefix),
                "--maf", str(self.qc_config.maf),
                "--hwe", str(self.qc_config.hwe),
                "--geno", str(self.qc_config.geno),
                "--mind", str(self.qc_config.mind),
                "--write-snplist", "--make-just-fam",
                "--out", str(standard_prefix),
            ],
            log_path=logs_dir / "01_standard_qc.log",
        )

        pruned_prefix = qc_dir / "independent_variants"
        self.plink_runner.run(
            [
                "--bfile", str(dataset_prefix),
                "--keep", str(standard_prefix.with_suffix(".fam")),
                "--extract", str(standard_prefix.with_suffix(".snplist")),
                "--indep-pairwise",
                str(self.qc_config.indep_window_kb),
                str(self.qc_config.indep_step_variants),
                str(self.qc_config.indep_r2),
                "--out", str(pruned_prefix),
            ],
            log_path=logs_dir / "02_pruning.log",
        )

        heterozygosity_prefix = qc_dir / "heterozygosity"
        self.plink_runner.run(
            [
                "--bfile", str(dataset_prefix),
                "--keep", str(standard_prefix.with_suffix(".fam")),
                "--extract", str(pruned_prefix.with_suffix(".prune.in")),
                "--het", "--out", str(heterozygosity_prefix),
            ],
            log_path=logs_dir / "03_heterozygosity.log",
        )
        heterozygosity_keep = qc_dir / "heterozygosity_qced.keep"
        self._filter_heterozygosity(heterozygosity_prefix.with_suffix(".het"), heterozygosity_keep)

        relatedness_prefix = qc_dir / "relatedness"
        self.plink_runner.run(
            [
                "--bfile", str(dataset_prefix),
                "--extract", str(pruned_prefix.with_suffix(".prune.in")),
                "--keep", str(heterozygosity_keep),
                "--rel-cutoff", str(self.qc_config.rel_cutoff),
                "--out", str(relatedness_prefix),
            ],
            log_path=logs_dir / "04_relatedness.log",
        )

        final_prefix = qc_dir / "dataset_qc"
        self.plink_runner.run(
            [
                "--bfile", str(dataset_prefix),
                "--keep", str(relatedness_prefix.with_suffix(".rel.id")),
                "--extract", str(standard_prefix.with_suffix(".snplist")),
                "--make-bed", "--out", str(final_prefix),
            ],
            log_path=logs_dir / "05_make_clean_dataset.log",
        )

        return QCSummary(
            initial_samples=initial_samples,
            initial_variants=initial_variants,
            final_samples=self._count_lines(final_prefix.with_suffix(".fam")),
            final_variants=self._count_lines(final_prefix.with_suffix(".bim")),
            qc_dataset_prefix=final_prefix,
        )

    @staticmethod
    def _count_lines(path: Path) -> int:
        with path.open("r", encoding="utf-8") as handle:
            return sum(1 for line in handle if line.strip())

    def _filter_heterozygosity(self, het_path: Path, keep_path: Path) -> None:
        """Remove heterozygosity outliers beyond mean ± N standard deviations."""
        het = pd.read_csv(het_path, sep=r"\s+")
        mean_f = het["F"].mean()
        sd_f = het["F"].std(ddof=1)
        low = mean_f - self.qc_config.heterozygosity_sd * sd_f
        high = mean_f + self.qc_config.heterozygosity_sd * sd_f
        kept = het.loc[het["F"].between(low, high), ["FID", "IID"]]
        kept.to_csv(keep_path, sep="\t", index=False, header=False)
