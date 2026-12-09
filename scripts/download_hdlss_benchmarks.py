"""下载并校验 4 个公开 HDLSS 组学基准数据集（n ≈ 100–187）。

包含：
- GSE66360 (NCBI GEO, GPL570): 人急性心梗 (AMI) vs 健康对照，外周血循环内皮细胞 (n=99)
- GSE59867 (NCBI GEO, GPL6244): 人 STEMI 急性心梗 vs 稳定型冠心病，外周血 PBMC (n=157 at Day 1+CAD, 436 total)
- Prostate (OpenML ID 45099): Singh et al. 前列腺癌基因表达 (n=102, p=12,600)
- SMK_CAN_187 (OpenML ID 45100): Spira et al. 吸烟者肺癌气道上皮表达 (n=187, p=19,993)
"""
from __future__ import annotations

import concurrent.futures
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE_DIR = ROOT / "datasets" / "hdlss_benchmarks"

TARGETS = [
    {
        "dataset": "GSE66360",
        "path": "datasets/hdlss_benchmarks/GSE66360/original/GSE66360_series_matrix.txt.gz",
        "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE66nnn/GSE66360/matrix/GSE66360_series_matrix.txt.gz",
        "role": "series_matrix",
    },
    {
        "dataset": "GSE66360",
        "path": "datasets/hdlss_benchmarks/GSE66360/annotation/GPL570.annot.gz",
        "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
        "role": "platform_annotation",
    },
    {
        "dataset": "GSE59867",
        "path": "datasets/hdlss_benchmarks/GSE59867/original/GSE59867_series_matrix.txt.gz",
        "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE59nnn/GSE59867/matrix/GSE59867_series_matrix.txt.gz",
        "role": "series_matrix",
    },
    {
        "dataset": "GSE59867",
        "path": "datasets/hdlss_benchmarks/GSE59867/annotation/GPL6244.annot.gz",
        "source_url": "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL6nnn/GPL6244/annot/GPL6244.annot.gz",
        "role": "platform_annotation",
    },
    {
        "dataset": "Prostate",
        "path": "datasets/hdlss_benchmarks/Prostate/original/Prostate_openml_45099.arff",
        "source_url": "https://openml.org/data/v1/download/22112160/Prostate.arff",
        "role": "openml_arff",
    },
    {
        "dataset": "SMK_CAN_187",
        "path": "datasets/hdlss_benchmarks/SMK_CAN_187/original/SMK_openml_45100.arff",
        "source_url": "https://openml.org/data/v1/download/22112161/SMK.arff",
        "role": "openml_arff",
    },
]


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def download_one(item: dict) -> dict:
    target = (ROOT / item["path"]).resolve()
    if not target.is_relative_to(ROOT):
        raise ValueError(f"Path escapes workspace: {item['path']}")
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists() and target.stat().st_size > 0:
        state = "existing"
    else:
        partial = target.with_name(target.name + ".part")
        result = subprocess.run(
            [
                "curl.exe",
                "--fail",
                "--location",
                "--silent",
                "--show-error",
                "--retry",
                "3",
                "--connect-timeout",
                "30",
                "--max-time",
                "1200",
                item["source_url"],
                "--output",
                str(partial),
            ],
            capture_output=True,
            text=True,
        )
        if result.returncode != 0:
            raise RuntimeError(f"{item['path']}: {result.stderr.strip()}")
        partial.replace(target)
        state = "downloaded"
    digest = sha256(target)
    size = target.stat().st_size
    print(f"[{state}] {item['path']} ({size:,} bytes, sha256={digest[:12]}...)", flush=True)
    return {
        **item,
        "bytes": size,
        "sha256": digest,
        "status": state,
    }


def main() -> None:
    results = []
    failures = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        fut_map = {pool.submit(download_one, item): item for item in TARGETS}
        for fut in concurrent.futures.as_completed(fut_map):
            try:
                results.append(fut.result())
            except Exception as exc:
                failures.append({"path": fut_map[fut]["path"], "error": str(exc)})
                print(f"[FAILED] {exc}", flush=True)

    record = {
        "updated_at_utc": datetime.now(timezone.utc).isoformat(),
        "results": sorted(results, key=lambda r: r["path"]),
        "failures": failures,
    }
    BASE_DIR.mkdir(parents=True, exist_ok=True)
    out_path = BASE_DIR / "download_records.json"
    out_path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"Saved download records to {out_path}", flush=True)
    if failures:
        raise SystemExit(f"{len(failures)} downloads failed.")


if __name__ == "__main__":
    main()
