"""Computes everything the addendum notebook (v0/tspAddendum.ipynb) reads, so that the notebook only loads it.

For each map: the night when the map is highest over La Palma (cached), tilepy's own plan and ranking for the slew-limited telescope (tools/runTilepySmallFov.py,
run in the tilepy environment .venv), and tileX's genetic algorithm from random plans and seeded with tilepy's tiles (cached, in parallel).
Run in the main environment from the repository root:
    python tools/runAddendum.py
"""
import json
import subprocess
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
import addendumUtils
import ctaUtils

events = ("S191216ap", "S240422ed", "S200115j")      # 300, 404 and 908 deg² (90% area of the bayestar maps)
populationSize, generations = 20, 30                    # tileX GA: minutes per run on one core (Placeholder effort)
casesFile = root / "output" / "addendum" / "cases.json"


@addendumUtils.cacheUtils.cached
def nightOf(event):
    """The start time (ISO string) on a 2026 new-moon night when the event's map is highest over La Palma, and the probability above 40 deg then."""
    probability = addendumUtils.readRingMap(root / "references" / "data" / "gwMaps" / f"{event}_bayestar.fits.gz")
    start, visible = addendumUtils.darkStartWithMapHigh(probability, ctaUtils.newMoonDates2026)
    return start.isoformat(), visible


def tilepyRun(event):
    """The saved output of tools/runTilepySmallFov.py for one event."""
    return np.load(root / "output" / "addendum" / event / "tilepy.npz")


def tileXArguments(event, seeded):
    """The exact arguments of addendumUtils.tileXPlan for one event, shared with the notebook so that both hit the same cache entry."""
    probability = addendumUtils.readRingMap(root / "references" / "data" / "gwMaps" / f"{event}_bayestar.fits.gz")
    startIso, _ = nightOf(event)
    run = tilepyRun(event)
    fitting = int(run["fitting"])
    seedPlan = (run["ra"][:fitting], run["dec"][:fitting]) if seeded else None
    return (probability, fitting, startIso, populationSize, generations), dict(seedPlan=seedPlan)


def job(arguments):
    """One tileX run: (event, seeded). Returns the event, the variant and the wall time in s."""
    event, seeded = arguments
    positional, keywords = tileXArguments(event, seeded)
    start = time.perf_counter()
    addendumUtils.tileXPlan(*positional, **keywords)
    return event, "seeded" if seeded else "random", time.perf_counter() - start


def main():
    """Find the nights, run tilepy in its environment, then the six tileX jobs on three processes."""
    cases = []
    for event in events:
        startIso, visible = nightOf(event)
        print(event, startIso, f"{visible:.2f} above 40 deg", flush=True)
        cases.append(dict(event=event, map=f"references/data/gwMaps/{event}_bayestar.fits.gz", startIso=startIso))
    casesFile.parent.mkdir(parents=True, exist_ok=True)
    casesFile.write_text(json.dumps(cases, indent=1))
    run = subprocess.run([str(root / ".venv" / "bin" / "python"), str(root / "tools" / "runTilepySmallFov.py"), str(casesFile)], cwd=root, capture_output=True, text=True)
    print(run.stdout, flush=True)
    assert run.returncode == 0, run.stderr[-3000:]
    with Pool(3) as pool:
        for event, variant, seconds in pool.imap_unordered(job, [(event, seeded) for event in events for seeded in (False, True)]):
            print(f"{event} tileX {variant}: {seconds:.0f} s", flush=True)


if __name__ == "__main__":
    main()
