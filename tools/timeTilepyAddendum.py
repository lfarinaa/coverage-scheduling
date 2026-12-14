"""Times tilepy's 2D scheduler (PGWinFoV, tilepy 3.2.0) end to end for the addendum cases (v0/tspAddendum.ipynb), from the map file to the plan.

The addendum's tilepy run (tools/runTilepySmallFov.py) schedules 90 slots, more than fit in the 1 h budget once slews are paid, and does not time the map
reading. Here each case is timed with the map reading included, for the first pointing alone (maxRuns = 1) and for the plan that is used, with maxRuns equal
to the number of tilepy's tiles that fit in the budget. Each timing is repeated and the median is kept. The pointings are checked against the saved run.
Needs the tilepy environment (.venv, see docs/MANUAL.md). From the repository root, after tools/runAddendum.py:
    .venv/bin/python tools/timeTilepyAddendum.py
Output: output/addendum/timing/tilepy.json (git-ignored).
"""
import datetime
import json
import logging
import statistics
import sys
import time
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(root / "tools"), str(root / "v0")]
logging.disable(logging.CRITICAL)                       # tilepy logs every slot; the timing should not include the console
import runTilepySmallFov
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.TilingDetermination import PGWinFoV

repeats = 3                                             # median of 3 runs per timing (Placeholder: enough to damp other load on the machine)


def timedRun(case, maxRuns, outDir):
    """Wall time in s of reading the map and running PGWinFoV with maxRuns runs, and tilepy's pointings (RA, Dec in degrees)."""
    obspar = runTilepySmallFov.smallFieldParameters(root / case["map"], datetime.datetime.fromisoformat(case["startIso"]), outDir, case["event"])
    obspar.maxRuns = maxRuns
    start = time.perf_counter()
    skymap = SkyMap(obspar, create_map_reader(obspar))
    pointings, _ = PGWinFoV(skymap, case["event"], obspar, outDir)
    seconds = time.perf_counter() - start
    return seconds, np.array(pointings["RA[deg]"], dtype=float), np.array(pointings["DEC[deg]"], dtype=float)


def main():
    """Time every addendum case and write the medians, the number of runs and whether the pointings match the saved run."""
    cases = json.loads((root / "output" / "addendum" / "cases.json").read_text())
    results = {}
    for case in cases:
        saved = np.load(root / "output" / "addendum" / case["event"] / "tilepy.npz")
        fitting = int(saved["fitting"])
        outDir = root / "output" / "addendum" / "timing" / case["event"]
        outDir.mkdir(parents=True, exist_ok=True)
        first = [timedRun(case, 1, outDir)[0] for _ in range(repeats)]
        full = [timedRun(case, fitting, outDir) for _ in range(repeats)]
        samePointings = bool(np.allclose(full[0][1], saved["ra"][:fitting]) and np.allclose(full[0][2], saved["dec"][:fitting]))
        results[case["event"]] = dict(runs=fitting, firstSeconds=statistics.median(first), planSeconds=statistics.median(run[0] for run in full),
                                      samePointings=samePointings, tilepyVersion=str(saved["tilepyVersion"]))
        print(case["event"], results[case["event"]], flush=True)
    (root / "output" / "addendum" / "timing" / "tilepy.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
