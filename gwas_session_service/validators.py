from __future__ import annotations

from pathlib import Path

import pandas as pd

from .exceptions import InputValidationError
from .models import PhenotypeModel, ValidationReport
from .plink import PlinkRunner

_PLINK_BED_MAGIC = b"\x6c\x1b\x01"


class PlinkInputValidator:
    """Validate that .bed/.bim/.fam exist and are structurally plausible."""

    def __init__(self, plink_runner: PlinkRunner) -> None:
        self.plink_runner = plink_runner

    def validate(self, dataset_prefix: Path, logs_dir: Path) -> ValidationReport:
        bed = dataset_prefix.with_suffix(".bed")
        bim = dataset_prefix.with_suffix(".bim")
        fam = dataset_prefix.with_suffix(".fam")
        errors: list[str] = []
        for path in (bed, bim, fam):
            if not path.exists():
                errors.append(f"Missing required input file: {path.name}")
        if errors:
            return ValidationReport(valid=False, errors=errors)
        try:
            self._validate_bed_header(bed)
            sample_count = self._validate_fam(fam)
            variant_count = self._validate_bim(bim)
            phenotype_model = self._infer_phenotype_model(fam)
        except InputValidationError as exc:
            return ValidationReport(valid=False, errors=[str(exc)])
        try:
            self.plink_runner.run(
                ["--bfile", str(dataset_prefix), "--missing", "--out", str(logs_dir / "input_validation")],
                log_path=logs_dir / "input_validation_command.log",
            )
        except Exception as exc:
            return ValidationReport(valid=False, errors=[f"PLINK could not load the dataset: {exc}"])
        return ValidationReport(
            valid=True,
            sample_count=sample_count,
            variant_count=variant_count,
            phenotype_model=phenotype_model,
        )

    def _validate_bed_header(self, bed_path: Path) -> None:
        with bed_path.open("rb") as handle:
            if handle.read(3) != _PLINK_BED_MAGIC:
                raise InputValidationError("The .bed file does not look like a valid PLINK BED file.")

    def _validate_fam(self, fam_path: Path) -> int:
        fam = pd.read_csv(fam_path, sep=r"\s+", header=None, dtype=str)
        if fam.shape[1] != 6:
            raise InputValidationError(f"The .fam file must contain 6 columns, found {fam.shape[1]}.")
        return len(fam)

    def _validate_bim(self, bim_path: Path) -> int:
        bim = pd.read_csv(bim_path, sep=r"\s+", header=None, dtype=str)
        if bim.shape[1] != 6:
            raise InputValidationError(f"The .bim file must contain 6 columns, found {bim.shape[1]}.")
        return len(bim)

    def _infer_phenotype_model(self, fam_path: Path) -> PhenotypeModel:
        fam = pd.read_csv(fam_path, sep=r"\s+", header=None, dtype=str)
        phenotype = fam[5].astype(str).str.strip()
        observed = {x for x in phenotype.tolist() if x not in {"0", "-9", "NA", "nan"}}
        if not observed:
            raise InputValidationError("No non-missing phenotype values were found in the .fam file.")
        if observed.issubset({"1", "2"}):
            if len(observed) < 2:
                raise InputValidationError("Binary phenotype detected, but only one class is present.")
            return PhenotypeModel.BINARY
        numeric = pd.to_numeric(phenotype.replace({"NA": None, "nan": None}), errors="coerce").dropna()
        if numeric.nunique() < 2:
            raise InputValidationError("The phenotype column contains fewer than two distinct values.")
        return PhenotypeModel.QUANTITATIVE
