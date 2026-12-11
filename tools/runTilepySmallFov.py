"""Runs tilepy itself for the addendum (v0/tspAddendum.ipynb): its 2D greedy scheduler for a slew-limited telescope, and its own reordering (Ranking_Space).

For each case of a JSON list {"event", "map", "startIso"} (written by tools/runAddendum.py), tilepy 3.2.0 plans with the LST site and visibility of
FollowupParameters_LST.ini, changed only where the addendum's telescope differs: a field of view of 0.5 deg, slots of 1 min, up to 90 runs, and no minimum
probability per tile (minProbcut = 0). Its tiles, in its order, are then timed with the addendum's slew model (addendumUtils.slewLimited) and cut at the 1 h
budget; tilepy's Ranking_Space reorders that set with the weights of its Swift configuration (alphaR = 0.9, betaR = 0.2). Saved in
output/addendum/<event>/tilepy.npz (git-ignored), with tilepy's wall time for the whole plan and for its first pointing alone (maxRuns = 1). Needs the tilepy environment (.venv, see docs/MANUAL.md). From the repository root:
    .venv/bin/python tools/runTilepySmallFov.py output/addendum/cases.json
"""
import datetime
import json
import logging
import sys
import time
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
logging.disable(logging.INFO)

import tilepy
from tilepy.include.CampaignDefinition import ObservationParameters
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.RankingObservationTimes import Ranking_Space
from tilepy.include.TilingDetermination import PGWinFoV

import tilingUtils
from addendumUtils import budget, rankingWeights, slewLimited


def smallFieldParameters(mapPath, startTime, outDir, name):
    """tilepy's ObservationParameters: the LST configuration with the addendum's telescope (0.5 deg, 1 min slots, 90 runs, minProbcut 0), 2D, no plots."""
    obspar = ObservationParameters()
    obspar.add_parsed_args(str(mapPath), startTime, str(root / "output"), "Gladeplus.h5", str(outDir), None, eventName=name)
    obspar.from_configfile(str(root / "references" / "tilepy" / "FollowupParameters_LST.ini"))   # fetched by tools/fetchTilepyConfigs.sh
    obspar.algorithm, obspar.doPlot, obspar.doRank = "2D", False, False
    obspar.FOV = slewLimited.fieldOfViewRadius          # deg, the addendum's disc radius
    obspar.duration = obspar.minDuration = 1            # min per slot: one 60 s pointing (addendumUtils.slewLimited.exposure)
    obspar.maxRuns = 90                                 # more slots than fit in the 1 h budget once slews are paid
    obspar.minProbcut = 0.0                             # a 0.5 deg tile holds far less than tilepy's LST cut of 0.02
    return obspar


def runCase(case):
    """Run tilepy for one case and save its tiles, how many fit in the budget, and tilepy's ranking of those. Skips a case already done."""
    outDir = root / "output" / "addendum" / case["event"]
    target = outDir / "tilepy.npz"
    if target.exists():
        return "already done"
    outDir.mkdir(parents=True, exist_ok=True)
    startTime = datetime.datetime.fromisoformat(case["startIso"])
    obspar = smallFieldParameters(root / case["map"], startTime, outDir, case["event"])
    skymap = SkyMap(obspar, create_map_reader(obspar))
    start = time.perf_counter()
    pointings, _ = PGWinFoV(skymap, case["event"], obspar, outDir)
    wallTime = time.perf_counter() - start
    firstOnly = smallFieldParameters(root / case["map"], startTime, outDir / "firstOnly", case["event"])
    firstOnly.maxRuns = 1                               # tilepy's time to its first pointing alone
    (outDir / "firstOnly").mkdir(exist_ok=True)
    start = time.perf_counter()
    PGWinFoV(skymap, case["event"], firstOnly, outDir / "firstOnly")
    firstWallTime = time.perf_counter() - start
    ra, dec, probability = np.array(pointings["RA[deg]"], dtype=float), np.array(pointings["DEC[deg]"], dtype=float), np.array(pointings["PGW"], dtype=float)
    vectors = np.stack([np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))], axis=1)
    times = tilingUtils.timeline(slewLimited.slew(tilingUtils.separationMatrix(vectors)), np.arange(len(ra)), slewLimited.exposure)
    fitting = int((times <= budget).sum())
    pointingFile = outDir / "PointingsInBudget.txt"
    pd.DataFrame({"ObsName": "X", "RA[deg]": ra[:fitting], "DEC[deg]": dec[:fitting], "PGW": probability[:fitting]}).to_csv(pointingFile, sep=" ", index=False)
    Ranking_Space(str(outDir), str(pointingFile), SimpleNamespace(doPlot=False, HRnside=512), *rankingWeights, None)
    ranked = pd.read_csv(outDir / "RankingObservations_Space.txt", sep="\t")
    rankedOrder = np.array([int(np.argmin(np.hypot(ra[:fitting] - r, dec[:fitting] - d))) for r, d in zip(ranked["RA[deg]"], ranked["DEC[deg]"])])
    np.savez_compressed(target, ra=ra, dec=dec, probability=probability, fitting=fitting, rankedOrder=rankedOrder, tilepyVersion=tilepy.__version__,
                        wallTime=wallTime, firstWallTime=firstWallTime,
                        slotTimes=np.array([str(value) for value in pointings["Time[UTC]"]]))
    return f"{len(ra)} tiles, {fitting} fit in the budget"


def main():
    """Run every case of the JSON list given on the command line."""
    for case in json.loads(Path(sys.argv[1]).read_text()):
        print(f"{case['event']}: {runCase(case)}", flush=True)


if __name__ == "__main__":
    main()
