"""Times v0's slew-aware plan end to end for the addendum cases (v0/tspAddendum.ipynb), from the map file to the plan, stage by stage.

The stages are reading the map file (healpy), regridding it, the altitude cut at the start (astropy, over every pixel), building the candidate discs and their
gains, and the plan itself (selection, shortest path and minimum-latency orders). The first pointing is known once the candidate gains exist. Two sets of
grids are timed: v0's own (map nside 256, candidate centres nside 128, as in the notebook) and tilepy's (map nside 512, candidate centres nside 256). numba
is compiled before timing, each timing is repeated and the median is kept. Run in the main environment from the repository root:
    python tools/timeSlewAwareAddendum.py
Output: output/addendum/timing/v0.json (git-ignored).
"""
import json
import statistics
import sys
import time
from datetime import datetime
from pathlib import Path

import healpy as hp

root = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(root / "tools"), str(root / "v0")]
import addendumUtils
import runAddendum
import tilingUtils

repeats = 3                                             # median of 3 runs per timing (Placeholder: enough to damp other load on the machine)
gridSets = {"v0 grids": (256, 128), "tilepy grids": (512, 256)}   # (map nside, candidate nside); tilepy's are its HRnside and reducedNside


def timedStages(path, start, mapNside, candidateNside):
    """Wall time in s of each stage of v0's slew-aware plan for one map file, start time (UTC datetime) and pair of grids, and the number of candidates."""
    stages = {}
    clock = time.perf_counter()
    raw = hp.read_map(str(path), field=0)
    stages["read"] = time.perf_counter() - clock
    clock = time.perf_counter()
    probability = hp.ud_grade(raw, mapNside, power=-2)
    probability = probability / probability.sum()
    stages["regrid"] = time.perf_counter() - clock
    clock = time.perf_counter()
    visible = addendumUtils.visiblePart(probability, start)
    stages["altitudeCut"] = time.perf_counter() - clock
    clock = time.perf_counter()
    problem = tilingUtils.TileProblem(visible, addendumUtils.slewLimited.fieldOfViewRadius, candidateNside)
    stages["candidates"] = time.perf_counter() - clock
    clock = time.perf_counter()
    tilingUtils.slewAwarePlan(visible, addendumUtils.slewLimited, addendumUtils.budget, candidateNside)
    stages["plan"] = time.perf_counter() - clock - stages["candidates"]      # slewAwarePlan builds its own candidates, timed once above
    return stages, len(problem.gains)


def main():
    """Time every addendum case on both sets of grids and write the median of each stage."""
    firstMap = root / "references" / "data" / "gwMaps" / f"{runAddendum.events[0]}_bayestar.fits.gz"
    firstStart = datetime.fromisoformat(runAddendum.nightOf(runAddendum.events[0])[0])
    timedStages(firstMap, firstStart, 256, 128)          # compiles numba
    results = {}
    for event in runAddendum.events:
        path = root / "references" / "data" / "gwMaps" / f"{event}_bayestar.fits.gz"
        start = datetime.fromisoformat(runAddendum.nightOf(event)[0])
        for label, (mapNside, candidateNside) in gridSets.items():
            runs = [timedStages(path, start, mapNside, candidateNside) for _ in range(repeats)]
            stages = {name: statistics.median(run[0][name] for run in runs) for name in runs[0][0]}
            stages["candidateCount"] = runs[0][1]
            results[f"{event}|{label}"] = stages
            print(event, label, {name: round(value, 3) for name, value in stages.items()}, flush=True)
    (root / "output" / "addendum" / "timing" / "v0.json").write_text(json.dumps(results, indent=1))


if __name__ == "__main__":
    main()
