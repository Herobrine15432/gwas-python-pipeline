from __future__ import annotations

import logging
from pathlib import Path

from .association import AssociationPipeline
from .config import PipelineConfig
from .exceptions import GWASError
from .models import SessionManifest, SessionStatus
from .plink import PlinkRunner
from .plots import plot_manhattan, plot_pca, plot_qq, write_result_tables, write_summary_json
from .qc import QCPipeline
from .session_store import SessionStore
from .validators import PlinkInputValidator

LOGGER = logging.getLogger(__name__)


class GWASAnalysisService:
    """Session-oriented entry point for a PLINK-based GWAS pipeline."""

    def __init__(self, config: PipelineConfig) -> None:
        self.config = config
        self.store = SessionStore(config.workspace)
        self.plink_runner = PlinkRunner(config.plink_binary)
        self.validator = PlinkInputValidator(self.plink_runner)
        self.qc_pipeline = QCPipeline(self.plink_runner, config.qc)
        self.association_pipeline = AssociationPipeline(self.plink_runner, config.qc)

    def required_input_description(self) -> dict[str, str]:
        return {
            "bed": "PLINK binary genotype matrix (.bed)",
            "bim": "PLINK variant table with 6 columns (.bim)",
            "fam": "PLINK sample table with 6 columns and phenotype in column 6 (.fam)",
        }

    def create_session(self, session_id: str) -> SessionManifest:
        return self.store.create_session(session_id)

    def get_session(self, session_id: str) -> SessionManifest:
        return self.store.load(session_id)

    def register_input_file(self, session_id: str, source_path: str | Path) -> Path:
        return self.store.stage_input_file(session_id, source_path)

    def has_all_required_inputs(self, session_id: str) -> bool:
        return {"bed", "bim", "fam"}.issubset(self.store.load(session_id).input_files)

    def clear_inputs(self, session_id: str) -> SessionManifest:
        return self.store.clear_inputs(session_id)

    def run(self, session_id: str) -> SessionManifest:
        manifest = self.store.load(session_id)
        if not self.has_all_required_inputs(session_id):
            raise GWASError("The session does not yet contain all required inputs (.bed, .bim, .fam).")

        session_dir = manifest.session_dir
        dataset_prefix = self.store.dataset_prefix(session_id)
        logs_dir = session_dir / "logs"
        outputs_dir = session_dir / "outputs"
        plots_dir = session_dir / "plots"
        outputs_dir.mkdir(parents=True, exist_ok=True)
        plots_dir.mkdir(parents=True, exist_ok=True)

        try:
            manifest.status = SessionStatus.VALIDATING
            self.store.save(manifest)
            validation = self.validator.validate(dataset_prefix, logs_dir)
            if not validation.valid:
                reset_manifest = self.store.clear_inputs(session_id)
                reset_manifest.last_error = " | ".join(validation.errors)
                self.store.save(reset_manifest)
                return reset_manifest

            manifest = self.store.load(session_id)
            manifest.metadata.update({
                "sample_count_input": validation.sample_count,
                "variant_count_input": validation.variant_count,
                "phenotype_model": validation.phenotype_model.value if validation.phenotype_model else None,
            })
            self.store.save(manifest)

            manifest.status = SessionStatus.RUNNING_QC
            self.store.save(manifest)
            qc_summary = self.qc_pipeline.run(dataset_prefix, session_dir / "qc", logs_dir)
            manifest.metadata.update({
                "sample_count_after_qc": qc_summary.final_samples,
                "variant_count_after_qc": qc_summary.final_variants,
            })
            self.store.save(manifest)

            manifest.status = SessionStatus.RUNNING_PCA
            self.store.save(manifest)
            eigenvec_path = self.association_pipeline.run_pca(qc_summary.qc_dataset_prefix, session_dir / "pca", logs_dir)
            pca_plot_path = plots_dir / "pca_scatter.png"
            plot_pca(eigenvec_path, pca_plot_path)

            manifest.status = SessionStatus.RUNNING_GWAS
            self.store.save(manifest)
            association_path = self.association_pipeline.run_association(
                qc_summary.qc_dataset_prefix,
                validation.phenotype_model,
                eigenvec_path,
                session_dir / "gwas",
                logs_dir,
            )
            manhattan_path = plots_dir / "manhattan.png"
            qq_path = plots_dir / "qq_plot.png"
            association_table = plot_manhattan(association_path, manhattan_path)
            plot_qq(association_table, qq_path)

            association_results_path = outputs_dir / "association_results.tsv"
            significant_results_path = outputs_dir / "significant_variants.tsv"
            counts = write_result_tables(association_table, association_results_path, significant_results_path)
            summary_path = outputs_dir / "analysis_summary.json"
            write_summary_json({
                "session_id": session_id,
                "phenotype_model": validation.phenotype_model.value if validation.phenotype_model else None,
                "input_samples": qc_summary.initial_samples,
                "input_variants": qc_summary.initial_variants,
                "post_qc_samples": qc_summary.final_samples,
                "post_qc_variants": qc_summary.final_variants,
                **counts,
            }, summary_path)

            manifest.outputs = {
                "qc_prefix": str(qc_summary.qc_dataset_prefix),
                "eigenvec": str(eigenvec_path),
                "association_raw": str(association_path),
                "association_results_tsv": str(association_results_path),
                "significant_variants_tsv": str(significant_results_path),
                "pca_scatter_png": str(pca_plot_path),
                "manhattan_png": str(manhattan_path),
                "qq_plot_png": str(qq_path),
                "analysis_summary_json": str(summary_path),
            }
            manifest.last_error = None
            manifest.status = SessionStatus.COMPLETED
            self.store.save(manifest)
            return manifest
        except Exception as exc:
            manifest = self.store.load(session_id)
            manifest.status = SessionStatus.FAILED
            manifest.last_error = str(exc)
            self.store.save(manifest)
            return manifest
