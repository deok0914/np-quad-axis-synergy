"""
Asynchronous Background Job Worker for WebApp & Google Drive Bridge (`drive_antigravity_bridge.py`).
Reads `<job_dir>/job_spec.json`, writes live progress to `<job_dir>/job_status.json` and `worker.log`,
executes DuckDB resolution -> Stage 1~7 (`standard` + `--strict`) -> HTML Report -> PubMed RAG Manuscript.
"""

from __future__ import annotations

import argparse
import json
import logging
import traceback
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, Optional

from generate_synergy_report import generate_full_synergy_report
from pubmed_rag_manuscript_agent import draft_manuscript_for_slug


def _write_status(job_dir: Path, payload: Dict[str, Any]) -> None:
    payload["updated_at"] = datetime.now().isoformat(timespec="seconds")
    (job_dir / "job_status.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )


def run_job_directory(job_dir: Path, project_root: Optional[Path] = None) -> int:
    job_dir = job_dir.resolve()
    root = (project_root or Path(".")).resolve()
    spec_file = job_dir / "job_spec.json"
    if not spec_file.is_file():
        raise FileNotFoundError(f"Missing job_spec.json in {job_dir}")

    log_file = job_dir / "worker.log"
    fh = logging.FileHandler(log_file, encoding="utf-8")
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    root_logger = logging.getLogger()
    root_logger.setLevel(logging.INFO)
    root_logger.addHandler(fh)

    spec = json.loads(spec_file.read_text(encoding="utf-8"))
    job_id = str(spec.get("job_id") or job_dir.name)

    _write_status(job_dir, {
        "job_id": job_id,
        "state": "running",
        "progress_pct": 10,
        "message": "DuckDB 처방 리졸브 및 Stage 1~7 양익 파이프라인 실행 중...",
    })

    try:
        formula_slug = spec.get("formula_slug")
        herbs = spec.get("herbs")
        if isinstance(herbs, str):
            herbs = [h.strip() for h in herbs.split(",") if h.strip()]
        processing = spec.get("processing")
        out_slug = spec.get("herb_slug") or spec.get("out_slug")
        uploads = spec.get("uploaded_files") or {}
        scrna_p = Path(uploads["scrna_csv"]) if uploads.get("scrna_csv") else None
        visium_p = Path(uploads["visium_csv"]) if uploads.get("visium_csv") else None
        n_perms = int(spec.get("n_ppi_perms", 1000))
        herb_weights = spec.get("herb_weights") or None
        herb_processings = spec.get("herb_processings") or None
        custom_compounds = spec.get("custom_compounds") or None
        administration_route = str(spec.get("administration_route") or "oral")
        parenteral_config = spec.get("parenteral_config") or None

        bundle = generate_full_synergy_report(
            project_root=root,
            formula_slug=None if (administration_route == "injectable" or herbs or herb_weights or (custom_compounds and not formula_slug)) else (formula_slug or "Scutellaria_Coptis_Colitis"),
            herb_queries=herbs if herbs else None,
            processing_override=processing,
            out_slug=out_slug,
            scrna_path=scrna_p,
            visium_path=visium_p,
            n_ppi_perms=n_perms,
            herb_weights=herb_weights,
            herb_processings=herb_processings,
            custom_compounds=custom_compounds,
            online_string=bool(spec.get("online_string", True)),
            administration_route=administration_route,
            parenteral_config=parenteral_config,
        )
        resolved_slug = str(bundle["manifest"]["slug"])

        _write_status(job_dir, {
            "job_id": job_id,
            "state": "running",
            "herb_slug": resolved_slug,
            "progress_pct": 85,
            "message": "PubMed RAG 논문 초안 생성 및 PMID 무결성 감사 실행 중...",
        })

        rag_res = draft_manuscript_for_slug(
            project_root=root,
            slug=resolved_slug,
            no_llm=True,
            online_pubmed=bool(spec.get("online_pubmed", False)),
        )

        _write_status(job_dir, {
            "job_id": job_id,
            "state": "completed",
            "herb_slug": resolved_slug,
            "progress_pct": 100,
            "message": "양익 시너지 분석, 통합 HTML 리포트 및 PubMed RAG 논문 초안 생성이 완료되었습니다.",
            "report_html": bundle["report_html"],
            "manuscript_md": rag_res["manuscript_md"],
            "audit_passed": rag_res["audit"]["audit_passed"],
        })
        return 0
    except Exception as exc:
        tb = traceback.format_exc()
        logging.error("Job failed (%s): %s\n%s", job_id, exc, tb)
        _write_status(job_dir, {
            "job_id": job_id,
            "state": "failed",
            "progress_pct": 100,
            "message": f"실행 오류: {exc}",
            "traceback": tb,
        })
        return 1
    finally:
        root_logger.removeHandler(fh)
        fh.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Async Background Job Worker for NP Dual-Axis Synergy")
    parser.add_argument("--job-dir", type=Path, required=True)
    parser.add_argument("--project-root", type=Path, default=Path("."))
    args = parser.parse_args()
    raise SystemExit(run_job_directory(args.job_dir, args.project_root))


if __name__ == "__main__":
    main()
