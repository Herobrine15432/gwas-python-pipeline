from __future__ import annotations

import json
import re
import shutil
from pathlib import Path

from .exceptions import SessionError
from .models import SessionManifest, SessionStatus

_ALLOWED_SESSION_ID = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,127}$")


class SessionStore:
    """Create, load, and update analysis sessions on disk."""

    def __init__(self, workspace: Path) -> None:
        self.workspace = Path(workspace)
        self.sessions_root = self.workspace / "sessions"
        self.sessions_root.mkdir(parents=True, exist_ok=True)

    def validate_session_id(self, session_id: str) -> None:
        if not _ALLOWED_SESSION_ID.fullmatch(session_id):
            raise SessionError("Invalid session_id.")

    def session_dir(self, session_id: str) -> Path:
        self.validate_session_id(session_id)
        return self.sessions_root / session_id

    def manifest_path(self, session_id: str) -> Path:
        return self.session_dir(session_id) / "session.json"

    def dataset_prefix(self, session_id: str) -> Path:
        return self.session_dir(session_id) / "inputs" / "dataset"

    def create_session(self, session_id: str) -> SessionManifest:
        session_dir = self.session_dir(session_id)
        if session_dir.exists():
            raise SessionError(f"Session '{session_id}' already exists.")
        for relative in ("inputs", "logs", "qc", "pca", "gwas", "plots", "outputs"):
            (session_dir / relative).mkdir(parents=True, exist_ok=True)
        manifest = SessionManifest(session_id=session_id, session_dir=session_dir)
        self.save(manifest)
        return manifest

    def exists(self, session_id: str) -> bool:
        return self.manifest_path(session_id).exists()

    def load(self, session_id: str) -> SessionManifest:
        path = self.manifest_path(session_id)
        if not path.exists():
            raise SessionError(f"Session '{session_id}' does not exist.")
        return SessionManifest.from_dict(json.loads(path.read_text(encoding="utf-8")))

    def save(self, manifest: SessionManifest) -> None:
        manifest.touch()
        (manifest.session_dir / "session.json").write_text(
            json.dumps(manifest.to_dict(), indent=2, sort_keys=True),
            encoding="utf-8",
        )

    def stage_input_file(self, session_id: str, source_path: str | Path) -> Path:
        manifest = self.load(session_id)
        source = Path(source_path).expanduser().resolve()
        if not source.exists():
            raise SessionError(f"Input file not found: {source}")
        ext = source.suffix.lower()
        if ext not in {".bed", ".bim", ".fam"}:
            raise SessionError("Unsupported file type. Expected .bed, .bim, or .fam.")
        destination = self.dataset_prefix(session_id).with_suffix(ext)
        shutil.copy2(source, destination)
        manifest.input_files[ext.removeprefix(".")] = str(destination)
        manifest.last_error = None
        manifest.status = SessionStatus.AWAITING_INPUT
        self.save(manifest)
        return destination

    def clear_inputs(self, session_id: str) -> SessionManifest:
        manifest = self.load(session_id)
        prefix = self.dataset_prefix(session_id)
        for ext in (".bed", ".bim", ".fam"):
            path = prefix.with_suffix(ext)
            if path.exists():
                path.unlink()
        manifest.input_files = {}
        manifest.outputs = {}
        manifest.metadata = {}
        manifest.status = SessionStatus.AWAITING_INPUT
        self.save(manifest)
        return manifest
