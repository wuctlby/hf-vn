import multiprocessing as mp
import os
import pathlib as pl
from concurrent.futures import ProcessPoolExecutor

import ROOT

SCRIPT_DIR = pl.Path(__file__).parent.resolve()
KERNEL_DIR = SCRIPT_DIR / "ccdb"
INSPECT_SRC = KERNEL_DIR / "inspectRunsFromCCDB.C"
INSPECT_SO_PATH = INSPECT_SRC.with_name(f"{INSPECT_SRC.stem}_{INSPECT_SRC.suffix.lstrip('.')}.so")


def _init_worker(so_path: str) -> None:
    # Load the precompiled shared library in each worker process
    ROOT.gROOT.SetBatch(True)
    if ROOT.gSystem.Load(so_path) < 0:
        raise RuntimeError(f"Failed to load compiled library: {so_path}")

def _inspect_runs(runlist: list[int], output: str) -> None:
    ROOT.inspectRunsFromCCDB("", runlist, output)

def inspect_runs(runlist_file: str) -> None:
    # Compile once in the main process to avoid ACLiC race conditions
    if ROOT.gROOT.LoadMacro(f"{INSPECT_SRC}+O") != 0:
        raise RuntimeError(f"Failed to compile ACLiC kernel: {INSPECT_SRC}")

    runlist_file = pl.Path(runlist_file)
    if not runlist_file.exists():
        raise FileNotFoundError(f"Run list file not found: {runlist_file}")
    output = runlist_file.with_name(f"{runlist_file.stem.replace('runlist', 'runinfo')}.txt")
    assert output != runlist_file, f"runlist_file should start with 'runlist', got: {runlist_file.name}"

    with open(runlist_file, "r") as f:
        runlist = [int(line.strip()) for line in f if line.strip()]

    runlist_grouped = [runlist[i : i + 15] for i in range(0, len(runlist), 15)]
    output_grouped = [
        output.parent / f"{output.stem}_part{i}{output.suffix}"
        for i in range(len(runlist_grouped))
    ]

    # Use a multiprocessing context with 'spawn' to avoid GIL
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(
        max_workers=8, mp_context=ctx,
        initializer=_init_worker,
        initargs=(str(INSPECT_SO_PATH),),
    ) as executor:
        futures = [
            executor.submit(_inspect_runs, group, str(out))
            for group, out in zip(runlist_grouped, output_grouped)
        ]
        for future in futures:
            future.result()

    temp_output = output.parent / f"{output.stem}_temp{output.suffix}"
    with open(temp_output, "w") as temp_f:
        for idx, part_file in enumerate(output_grouped):
            with open(part_file, "r") as f:
                if idx > 0:
                    next(f, None)  # Skip repeated header line
                temp_f.write(f.read())
            part_file.unlink()

    os.replace(temp_output, output)


if __name__ == "__main__":
    inspect_runs("/home/wuct/ALICE/reps/hf-vn-dev/dev-v0pT/src_charmbulk/deps/datasets/runlist_2023_pass4.txt")