from __future__ import annotations

import argparse
import json
from pathlib import Path

from .config import PipelineConfig
from .service import GWASAnalysisService


def main() -> None:
    parser = argparse.ArgumentParser(description="Run a session-oriented PLINK GWAS pipeline.")
    parser.add_argument("session_id")
    parser.add_argument("bed")
    parser.add_argument("bim")
    parser.add_argument("fam")
    parser.add_argument("--workspace", default="./workspace")
    parser.add_argument("--plink", default="plink")
    args = parser.parse_args()

    service = GWASAnalysisService(PipelineConfig(workspace=Path(args.workspace), plink_binary=args.plink))
    if not service.store.exists(args.session_id):
        service.create_session(args.session_id)
    for path in (args.bed, args.bim, args.fam):
        service.register_input_file(args.session_id, path)
    manifest = service.run(args.session_id)
    print(json.dumps(manifest.to_dict(), indent=2))


if __name__ == "__main__":
    main()
