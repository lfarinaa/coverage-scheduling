"""Analyses every tilepy benchmark case (output/benchmark/*/tilepy.npz) with v0/ctaUtils.analyseCaseCached, in parallel, filling cache/ so that the
notebook v0/ctaComparison.ipynb only reads the results. Run in the main environment from the repository root:
    python tools/analyseBenchmark.py [processes]
Three processes by default: a large case holds about 1 GB of disc matrices.
"""
import sys
import time
from multiprocessing import Pool
from pathlib import Path

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
import ctaUtils


def analyse(path):
    """Analyse one case and return its name, wall time in s, and either 'ok' or the error text."""
    start = time.perf_counter()
    try:
        ctaUtils.analyseCaseCached(path)
        status = "ok"
    except Exception as error:          # report and go on: one bad case must not stop the batch
        status = f"error: {error!r}"
    return path.parent.name, time.perf_counter() - start, status


def main():
    """Analyse all cases found, printing one line per case as it finishes."""
    paths = sorted((root / "output" / "benchmark").glob("*/tilepy.npz"))
    processes = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with Pool(processes) as pool:
        for index, (name, seconds, status) in enumerate(pool.imap_unordered(analyse, paths)):
            print(f"[{index + 1}/{len(paths)}] {name}: {seconds:.1f} s, {status}", flush=True)


if __name__ == "__main__":
    main()
