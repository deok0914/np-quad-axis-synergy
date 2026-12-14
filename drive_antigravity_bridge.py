"""
Google Drive <-> Local Workspace Bridge for PC Antigravity Automation.
Watches `<DRIVE_ROOT>/inbox_jobs/*.json`, runs the pipeline in `<LOCAL_PROJECT_ROOT>`,
and mirrors outputs back to `<DRIVE_ROOT>/outbox_results/<job_id>/`.
"""

from __future__ import annotations

import argparse
import json
import logging
import shutil
import subprocess
import sys
import time
from pathlib import Path

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
)
logger = logging.getLogger("drive_bridge")


def ensure_bridge_dirs(drive_root: Path, local_root: Path) -> dict[str, Path]:
    paths = {
        "inbox": drive_root / "inbox_jobs",
        "processing": drive_root / "processing_jobs",
        "done": drive_root / "completed_jobs",
        "failed": drive_root / "failed_jobs",
        "outbox": drive_root / "outbox_results",
        "local_jobs": local_root / "jobs",
        "local_reports": local_root / "reports",
    }
    for p in paths.values():
        p.mkdir(parents=True, exist_ok=True)
    return paths


def process_one_job(job_json: Path, dirs: dict[str, Path], local_root: Path) -> None:
    job_name = job_json.stem
    claimed = dirs["processing"] / job_json.name
    shutil.move(str(job_json), str(claimed))
    logger.info("새 드라이브 작업 감지 및 접수: %s", job_name)

    try:
        spec = json.loads(claimed.read_text(encoding="utf-8"))
        job_id = str(spec.get("job_id") or job_name)
        local_job_dir = dirs["local_jobs"] / job_id
        local_job_dir.mkdir(parents=True, exist_ok=True)

        job_files_dir = claimed.parent / f"{job_name}_files"
        if job_files_dir.is_dir():
            local_up_dir = local_root / "data/uploads" / job_id
            local_up_dir.mkdir(parents=True, exist_ok=True)
            for f in job_files_dir.iterdir():
                if f.is_file():
                    shutil.copy2(f, local_up_dir / f.name)
            uploads = spec.get("uploaded_files") or {}
            for k, v in list(uploads.items()):
                if v:
                    cand = local_up_dir / Path(str(v)).name
                    if cand.is_file():
                        uploads[k] = str(cand.resolve())
            spec["uploaded_files"] = uploads

        spec["job_id"] = job_id
        (local_job_dir / "job_spec.json").write_text(
            json.dumps(spec, ensure_ascii=False, indent=2), encoding="utf-8"
        )

        worker_script = local_root / "job_worker.py"
        cmd = [sys.executable, str(worker_script), "--job-dir", str(local_job_dir)]
        proc = subprocess.run(cmd, cwd=str(local_root), check=False)

        drive_out_dir = dirs["outbox"] / job_id
        drive_out_dir.mkdir(parents=True, exist_ok=True)

        log_src = local_job_dir / "worker.log"
        if log_src.is_file():
            shutil.copy2(log_src, drive_out_dir / "worker.log")

        herb_slug = None
        st_file = local_job_dir / "job_status.json"
        if st_file.is_file():
            st_data = json.loads(st_file.read_text(encoding="utf-8"))
            shutil.copy2(st_file, drive_out_dir / "job_status.json")
            herb_slug = st_data.get("herb_slug")

        if herb_slug:
            rep_src = dirs["local_reports"] / str(herb_slug)
            if rep_src.is_dir():
                shutil.copytree(rep_src, drive_out_dir / "reports", dirs_exist=True)

        if proc.returncode == 0:
            shutil.move(str(claimed), str(dirs["done"] / claimed.name))
        else:
            shutil.move(str(claimed), str(dirs["failed"] / claimed.name))

    except Exception as exc:
        logger.exception("브리지 처리 중 예외 발생 (%s): %s", job_name, exc)
        if claimed.exists():
            shutil.move(str(claimed), str(dirs["failed"] / claimed.name))


def watch_loop(drive_root: Path, local_root: Path, poll_sec: float = 5.0) -> None:
    dirs = ensure_bridge_dirs(drive_root, local_root)
    logger.info("드라이브 감시 시작 | Drive: %s | Local: %s", dirs["inbox"], local_root)
    while True:
        try:
            for jfile in sorted(dirs["inbox"].glob("*.json"), key=lambda p: p.stat().st_mtime):
                if jfile.is_file():
                    process_one_job(jfile, dirs, local_root)
        except Exception as exc:
            logger.error("감시 루프 오류: %s", exc)
        time.sleep(poll_sec)


def main() -> None:
    parser = argparse.ArgumentParser(description="Google Drive to Local Antigravity Pipeline Bridge")
    parser.add_argument("--drive-root", type=Path, required=True)
    parser.add_argument("--local-root", type=Path, required=True)
    parser.add_argument("--poll-sec", type=float, default=5.0)
    parser.add_argument("--once", action="store_true")
    args = parser.parse_args()

    if args.once:
        dirs = ensure_bridge_dirs(args.drive_root.resolve(), args.local_root.resolve())
        for jfile in sorted(dirs["inbox"].glob("*.json")):
            process_one_job(jfile, dirs, args.local_root.resolve())
    else:
        watch_loop(args.drive_root.resolve(), args.local_root.resolve(), poll_sec=args.poll_sec)


if __name__ == "__main__":
    main()
