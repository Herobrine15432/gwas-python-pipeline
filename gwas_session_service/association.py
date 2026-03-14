from __future__ import annotations

from pathlib import Path

from .config import QCConfig
from .models import PhenotypeModel
from .plink import PlinkRunner


class AssociationPipeline:
    """Run PCA and association testing on the cleaned dataset."""

    def __init__(self, plink_runner: PlinkRunner, qc_config: QCConfig) -> None:
        self.plink_runner = plink_runner
        self.qc_config = qc_config

    def run_pca(self, dataset_prefix: Path, pca_dir: Path, logs_dir: Path) -> Path:
        pca_dir.mkdir(parents=True, exist_ok=True)
        pca_prefix = pca_dir / "dataset_pca"
        self.plink_runner.run(
            ["--bfile", str(dataset_prefix), "--pca", str(self.qc_config.pca_components), "header", "tabs", "--out", str(pca_prefix)],
            log_path=logs_dir / "06_pca.log",
        )
        return pca_prefix.with_suffix(".eigenvec")

    def run_association(
        self,
        dataset_prefix: Path,
        phenotype_model: PhenotypeModel,
        eigenvec_path: Path,
        gwas_dir: Path,
        logs_dir: Path,
    ) -> Path:
        gwas_dir.mkdir(parents=True, exist_ok=True)
        gwas_prefix = gwas_dir / "association"
        header = eigenvec_path.read_text(encoding="utf-8").splitlines()[0].replace("\t", " ").split()
        pcs = [col for col in header if col.startswith("PC")]
        covars = ",".join(pcs[: self.qc_config.association_pcs])
        base = [
            "--bfile", str(dataset_prefix),
            "--covar", str(eigenvec_path),
            "--covar-name", covars,
            "--allow-no-sex",
            "--out", str(gwas_prefix),
        ]
        if phenotype_model is PhenotypeModel.BINARY:
            self.plink_runner.run([*base, "--logistic", "hide-covar"], log_path=logs_dir / "07_gwas_logistic.log")
            return gwas_prefix.with_suffix(".assoc.logistic")
        self.plink_runner.run([*base, "--linear", "hide-covar"], log_path=logs_dir / "07_gwas_linear.log")
        return gwas_prefix.with_suffix(".assoc.linear")
