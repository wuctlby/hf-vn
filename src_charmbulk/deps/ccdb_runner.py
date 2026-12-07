"""Inspect ALICE run metadata from CCDB and upload TH2F track-weight maps."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import copy
from datetime import datetime, timezone
import multiprocessing as mp
import os
from pathlib import Path
import sys
from dataclasses import dataclass

import ROOT
import yaml

SCRIPT_DIR = Path(__file__).resolve().parent
SRC_CHARMBULK_DIR = SCRIPT_DIR.parent
if str(SRC_CHARMBULK_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_CHARMBULK_DIR))

from utils_common import open_yaml
from utils_log import logger

KERNEL_DIR = SCRIPT_DIR / "ccdb"
DATASETS_DIR = SCRIPT_DIR / "datasets"
UPLOADED_CCDB_DIR = DATASETS_DIR / "uploaded_ccdb"
INSPECT_SRC = KERNEL_DIR / "inspectRunsFromCCDB.C"
UPLOAD_SRC = KERNEL_DIR / "uploadToCCDBAndVerify.C"

CCDB_BASE_PATH = "Users/c/chuntai/TrackEff"
CCDB_TEST_URL = "http://ccdb-test.cern.ch:8080"
CCDB_PROD_URL = "http://alice-ccdb.cern.ch"
WEIGHT_FILE = "trk_eff_map.root"
MARGIN_MS = 10000
INSPECT_CHUNK_SIZE = 15
INSPECT_WORKERS = 8


def init_worker(src: Path, load_only: bool = False) -> None:
    """Compile (if modified, via ACLiC '+O') or load precompiled kernel .so."""
    ROOT.gROOT.SetBatch(True)
    if load_only:
        so_path = src.with_name(f"{src.stem}_C.so")
        if ROOT.gSystem.Load(str(so_path)) < 0:
            raise RuntimeError(f"Failed to load compiled library: {so_path}")
    elif ROOT.gROOT.LoadMacro(f"{src}+O") != 0:
        raise RuntimeError(f"Failed to compile ACLiC kernel: {src}")


def _inspect_chunk(runlist: list[int], output: str) -> None:
    if int(ROOT.inspectRunsFromCCDB("", runlist, output)) != 0:
        raise RuntimeError(f"inspectRunsFromCCDB failed/missing runs for {output}")


def inspect_runs(runlist_file: str | Path) -> Path:
    """Query CCDB run durations and B-field polarity into runinfo_*.txt."""
    rl = Path(runlist_file)
    output = rl.with_name(f"{rl.stem.replace('runlist', 'runinfo')}.txt")
    runlist = [
        int(line.strip().split()[0])
        for line in rl.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]

    init_worker(INSPECT_SRC)

    chunks = [runlist[i : i + INSPECT_CHUNK_SIZE] for i in range(0, len(runlist), INSPECT_CHUNK_SIZE)]
    parts = [output.with_name(f"{output.stem}_part{i}{output.suffix}") for i in range(len(chunks))]

    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(
        max_workers=min(INSPECT_WORKERS, len(chunks)),
        mp_context=ctx,
        initializer=init_worker,
        initargs=(INSPECT_SRC, True),
    ) as pool:
        for fut in [pool.submit(_inspect_chunk, c, str(p)) for c, p in zip(chunks, parts)]:
            fut.result()

    tmp = output.with_suffix(f".tmp.{os.getpid()}")
    with open(tmp, "w", encoding="utf-8") as out_f:
        for idx, part in enumerate(parts):
            with open(part, "r", encoding="utf-8") as pf:
                if idx > 0:
                    next(pf, None)
                out_f.write(pf.read())
            part.unlink()
    os.replace(tmp, output)

    loaded = load_runinfo(output)
    missing = [r for r in runlist if r not in loaded]
    if missing:
        raise RuntimeError(f"Missing {len(missing)} requested runs in {output}: {missing}")
    logger.info("Inspected %d runs -> %s", len(loaded), output)
    return output


def load_runinfo(path: str | Path) -> dict[int, tuple[int, int]]:
    """Parse runinfo TSV into {run: (sor_ms, eor_ms)}."""
    info: dict[int, tuple[int, int]] = {}
    for lineno, raw in enumerate(Path(path).read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        cols = line.split()
        if cols[0].upper() == "RUN":
            continue
        run, sor, eor = int(cols[0]), int(cols[1]), int(cols[2])
        if sor <= 0 or eor < sor:
            raise ValueError(f"Invalid timestamps at {path}:{lineno}: run={run}, SOR={sor}, EOR={eor}")
        if run in info:
            raise ValueError(f"Duplicate run {run} at {path}:{lineno}")
        info[run] = (sor, eor)
    return info

def archive_prod_upload(
    job_cfg: dict,
    ccdb_path: str,
    direct: bool,
    archive_dir: Path = UPLOADED_CCDB_DIR,
) -> Path:
    """Copy verified PROD job_cfg to datasets/uploaded_ccdb/ccdb_<dataset>.yaml with timestamp and history."""
    dataset = job_cfg["dataset"]
    archive_path = Path(archive_dir) / f"ccdb_{dataset}.yaml"
    existing = open_yaml(archive_path) if archive_path.is_file() else {}
    uploads = dict(existing.get("uploads", {}))
    prev = dict(uploads.get(ccdb_path, {}))
    history = list(prev.get("history", []))
    if isinstance(prev.get("latest"), dict):
        history.append(prev["latest"])

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    entry: dict = {
        "uploaded_at_utc": now_utc,
        "browse_url": f"{CCDB_PROD_URL}/browse/{ccdb_path}",
        "upload_mode": "direct" if direct else "test_then_prod",
        "config": copy.deepcopy(dict(job_cfg)),
    }
    if isinstance(prev.get("latest"), dict) and isinstance(prev["latest"].get("config"), dict):
        old_cfg = prev["latest"]["config"]
        changed = {
            k: {"old": copy.deepcopy(old_cfg.get(k)), "new": copy.deepcopy(job_cfg.get(k))}
            for k in dict.fromkeys([*old_cfg.keys(), *job_cfg.keys()])
            if old_cfg.get(k) != job_cfg.get(k)
        }
        if changed:
            entry["changed_from_prev"] = changed

    uploads[ccdb_path] = {"latest": entry, "history": history}
    archive_path.parent.mkdir(parents=True, exist_ok=True)
    tmp = archive_path.with_suffix(f".yaml.tmp.{os.getpid()}")
    with open(tmp, "w", encoding="utf-8") as f:
        yaml.safe_dump({"dataset": dataset, "updated_at_utc": now_utc, "uploads": uploads}, f, sort_keys=False)
    os.replace(tmp, archive_path)
    logger.info("Archived PROD config -> %s", archive_path)
    return archive_path


def _decode_timestamp(ts: int) -> str:
    """Convert milliseconds since epoch to UTC string."""
    return datetime.fromtimestamp(ts / 1000.0, tz=timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


@dataclass
class UploadItem:
    # input
    input_file: str
    object_name: str
    # ccdb config
    ccdb_path: str
    sor: int
    eor: int
    # metadata
    key: str
    runs: list[int]
    first_run: int
    last_run: int
    dataset: str
    source_hist: str
    marginMs: int = MARGIN_MS # 10 seconds

    def print_summary(self, mode_tag: str) -> None:
        """Print a summary of the upload item."""
        print("\n" + "=" * 78)
        print(f"CCDB PLAN | {self.dataset} | {mode_tag} | {self.ccdb_path} | {self.key}")
        print(f"    Object: {self.object_name} | {self.first_run}-{self.last_run} ({len(self.runs)} runs)")
        print(f"    Time Window: [{_decode_timestamp(self.sor - self.marginMs)}, {_decode_timestamp(self.eor + self.marginMs)})")
        print(f"    Timestamps: SOR={self.sor} ms, EOR={self.eor} ms (margin=+/-{self.marginMs} ms)")
        print(f"    Input File: {self.input_file} | Source Histogram: {self.source_hist}")
        print("=" * 78)


def run_upload_job(
    job_cfg: dict,
    runinfo: dict[int, tuple[int, int]],
    *,
    dry_run: bool = False,
    test_only: bool = False,
    direct: bool = False,
    archive_dir: Path = UPLOADED_CCDB_DIR,
) -> None:
    """Validate, summarize, and upload one CCDB job (default test_then_prod)."""
    if test_only and direct:
        raise ValueError("Cannot set both test_only=True and direct=True")

    mode = job_cfg.get("mode", "all")
    object_name = job_cfg["object_name"]
    source_hist = object_name.removesuffix("Weights")
    subpath = (job_cfg.get("ccdb_path") or "").strip().strip("/")
    path_parts = [CCDB_BASE_PATH, *([subpath] if subpath else []), object_name.removeprefix("h"), job_cfg["dataset"], mode]
    ccdb_path = "/".join(path_parts)

    runinfo_runs = sorted(runinfo.keys())
    upload_items: list[UploadItem] = []

    if mode == "all":
        runs = job_cfg.get("runs") or []
        missing_runinfo = [r for r in runinfo_runs if r not in runs]
        if missing_runinfo:
            logger.warning("ALL mode: %d runs in runinfo not listed in job runs: %s", len(missing_runinfo), missing_runinfo)
        missing_runs = [r for r in runs if r not in runinfo]
        if missing_runs:
            raise ValueError(f"ALL mode: {len(missing_runs)} job runs not found in runinfo: {missing_runs}")

        min_sor = min(runinfo[r][0] for r in runinfo_runs)
        max_eor = max(runinfo[r][1] for r in runinfo_runs)
        input_file = Path(job_cfg["input_path"]) / WEIGHT_FILE
        if not input_file.is_file():
            raise FileNotFoundError(f"Missing weight file: {input_file}")
        upload_items.append(UploadItem(
            key="all",
            runs=runinfo_runs,
            input_file=str(input_file),
            object_name=object_name,
            ccdb_path=ccdb_path,
            sor=min_sor,
            eor=max_eor,
            first_run=runinfo_runs[0],
            last_run=runinfo_runs[-1],
            dataset=job_cfg["dataset"],
            source_hist=source_hist,
        ))

    elif mode == "group":
        groups = job_cfg.get("runs") or []
        if not groups or not isinstance(groups[0], list):
            raise ValueError("GROUP mode expects 'runs' as a non-empty list of run lists")

        covered = {r for g in groups for r in g}
        missing_runinfo = [r for r in runinfo_runs if r not in covered]
        if missing_runinfo:
            logger.warning("GROUP mode: %d runs in runinfo not covered by any group: %s", len(missing_runinfo), missing_runinfo)

        seen_runs: dict[int, str] = {}
        for i, g_runs in enumerate(groups, 1):
            key = f"group_{i}"
            if not g_runs:
                raise ValueError(f"GROUP mode: {key} cannot be empty")
            for r in g_runs:
                if r not in runinfo:
                    raise ValueError(f"GROUP mode: {key} run {r} not found in runinfo")
                if r in seen_runs:
                    raise ValueError(f"GROUP mode: duplicate run {r} in {seen_runs[r]} and {key}")
                seen_runs[r] = key

            g_sorted = sorted(g_runs)
            min_sor = min(runinfo[r][0] for r in g_sorted)
            max_eor = max(runinfo[r][1] for r in g_sorted)
            if upload_items:
                prev = upload_items[-1]
                if prev.last_run >= g_sorted[0] or prev.eor >= min_sor:
                    raise ValueError(f"GROUP mode: groups not strictly ascending: {prev.key} -> {key}")
                if prev.eor + MARGIN_MS >= min_sor - MARGIN_MS:
                    raise ValueError(f"GROUP mode: validity overlap with margin={MARGIN_MS}ms: {prev.key} -> {key}")

            input_file = Path(job_cfg["input_path"]) / key / WEIGHT_FILE
            if not input_file.is_file():
                raise FileNotFoundError(f"Missing weight file: {input_file}")
            upload_items.append(UploadItem(
                key=key,
                runs=g_sorted,
                input_file=str(input_file),
                object_name=object_name,
                ccdb_path=ccdb_path,
                sor=min_sor,
                eor=max_eor,
                first_run=g_sorted[0],
                last_run=g_sorted[-1],
                dataset=job_cfg["dataset"],
                source_hist=source_hist,
            ))

    elif mode == "run_by_run":
        runs = job_cfg.get("runs") or []
        missing_runs = [r for r in runs if r not in runinfo]
        missing_runinfo = [r for r in runinfo_runs if r not in runs]
        if missing_runs:
            raise ValueError(f"Run-by-run mode: {len(missing_runs)} job runs not in runinfo: {missing_runs}")
        if missing_runinfo:
            raise ValueError(f"Run-by-run mode: {len(missing_runinfo)} runs in runinfo not in job runs: {missing_runinfo}")

        for r in sorted(runs):
            sor, eor = runinfo[r]
            if upload_items and upload_items[-1].eor + MARGIN_MS >= sor - MARGIN_MS:
                raise ValueError(f"Run-by-run mode: validity overlap with margin={MARGIN_MS}ms: {upload_items[-1].key} -> {r}")
            input_file = Path(job_cfg["input_path"]) / str(r) / WEIGHT_FILE
            if not input_file.is_file():
                raise FileNotFoundError(f"Missing weight file: {input_file}")
            upload_items.append(UploadItem(
                key=str(r),
                runs=[r],
                input_file=str(input_file),
                object_name=object_name,
                ccdb_path=ccdb_path,
                sor=sor,
                eor=eor,
                first_run=r,
                last_run=r,
                dataset=job_cfg["dataset"],
                source_hist=source_hist,
            ))
    else:
        raise ValueError(f"Unsupported mode: {mode!r}")

    run_mode = "test_only" if test_only else ("direct" if direct else "test_then_prod")
    to_print = upload_items if len(upload_items) <= 12 else upload_items[:3] + [None] + upload_items[-3:]
    for it in to_print:
        if it is None:
            print(f"\n... ({len(upload_items) - 6} intermediate items omitted) ...", flush=True)
        else:
            it.print_summary(run_mode)

    if dry_run:
        logger.info("[DRY-RUN] Validation passed (%d items -> %s)", len(upload_items), ccdb_path)
        return

    init_worker(UPLOAD_SRC)

    if not direct:
        for idx, it in enumerate(upload_items, 1):
            logger.info("[%d/%d] Uploading [TEST] %s (%d-%d) -> %s/%s", idx, len(upload_items), it.key, it.first_run, it.last_run, CCDB_TEST_URL, ccdb_path)
            rc = int(ROOT.uploadTrackWeightsToCCDB(
                it.input_file, it.object_name, it.ccdb_path, it.sor, it.eor,
                it.first_run, it.last_run, it.dataset, it.source_hist, True, it.marginMs,
            ))
            if rc != 0:
                raise RuntimeError(f"Upload failed for {it.key} ({it.first_run}-{it.last_run}, rc={rc})")
        print(f"\nCheck CCDB test: {CCDB_TEST_URL}/browse/{ccdb_path}\n", flush=True)
        if test_only:
            return
        if input("Type 'valid' to upload to PROD (anything else aborts): ").strip() != "valid":
            logger.warning("Aborted before PROD upload; production CCDB untouched.")
            return
    else:
        logger.warning("DIRECT MODE: skipping %s and uploading directly to %s/%s", CCDB_TEST_URL, CCDB_PROD_URL, ccdb_path)

    for idx, it in enumerate(upload_items, 1):
        logger.info("[%d/%d] Uploading [PROD] %s (%d-%d) -> %s/%s", idx, len(upload_items), it.key, it.first_run, it.last_run, CCDB_PROD_URL, ccdb_path)
        rc = int(ROOT.uploadTrackWeightsToCCDB(
            it.input_file, it.object_name, it.ccdb_path, it.sor, it.eor,
            it.first_run, it.last_run, it.dataset, it.source_hist, False, it.marginMs,
        ))
        if rc != 0:
            raise RuntimeError(f"Upload failed for {it.key} ({it.first_run}-{it.last_run}, rc={rc})")

    archive_path = archive_prod_upload(job_cfg, ccdb_path, direct, archive_dir=archive_dir)
    print(f"\n[PROD UPLOADED] {CCDB_PROD_URL}/browse/{ccdb_path}\nArchived: {archive_path}\n", flush=True)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description="Inspect ALICE CCDB runs and upload TH2F track-weight maps.")
    parser.add_argument("config", nargs="?", default=str(SCRIPT_DIR / "config_ccdb_runner.yaml"))
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--test", action="store_true", help="Upload to ccdb-test (8080) only")
    parser.add_argument("--direct", action="store_true", help="Skip test and upload directly to PROD")
    args = parser.parse_args(argv)

    cfg = open_yaml(args.config)
    ops = cfg.get("operations", {})

    if ops.get("inspect", False):
        if args.dry_run:
            logger.info("[DRY-RUN] Would inspect runlist: %s", cfg["inspect"]["runlist"])
        else:
            inspect_runs(cfg["inspect"]["runlist"])

    if ops.get("upload", False):
        if args.test and args.direct:
            raise ValueError("Cannot set both --test and --direct")

        runinfo_cache: dict[str, dict[int, tuple[int, int]]] = {}
        for idx, job_cfg in enumerate(cfg.get("upload", [])):
            if not job_cfg.get("enabled", True):
                continue
            if args.dry_run:
                logger.info("[DRY-RUN] Would upload job %s ", job_cfg["dataset"])
                logger.info("from %s with runinfo %s", job_cfg["input_path"], job_cfg["runinfo_path"])
            ri_path = job_cfg["runinfo_path"]
            if ri_path not in runinfo_cache:
                runinfo_cache[ri_path] = load_runinfo(ri_path)
            run_upload_job(
                job_cfg,
                runinfo_cache[ri_path],
                dry_run=args.dry_run,
                test_only=args.test,
                direct=args.direct,
            )


if __name__ == "__main__":
    main()
