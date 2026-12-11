"""Runs tilepy's own 2D scheduler (PGWinFoV, tilepy 3.0.8) on a list of (sky map, start time) cases and saves everything the comparison needs.

For each case it saves, in output/benchmark/<case>/ (git-ignored):
- tilepy.npz: the tilepy version, tilepy's zenith-cut test of every slot (ZenithAngleCut), the probability maps exactly as tilepy uses them (reducedNside and HRnside grids, tilepy's pixel ordering), the start times of every dark
  observation slot tilepy considers (NightDarkObservation, rounded to the second and exact), the centres of the 90% region it tiles (GetRegionPixReduced), its chosen pointings
  (time, RA, Dec, probability), the wall time of PGWinFoV and the wall time to its first pointing alone (maxRuns = 1);
- the files tilepy itself writes.
A case already done is skipped, so the script can be rerun to add cases. Needs the separate environment with tilepy (.venv, see docs/MANUAL.md).
From the repository root:
    .venv/bin/python tools/runTilepyBenchmark.py output/benchmark/cases.json
The case list is a JSON list of {"name", "map", "startTime"} (map path relative to the repository root, start time in UTC, ISO format); the notebook
v0/ctaComparison.ipynb writes it.
"""
import datetime
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent.parent
logging.disable(logging.INFO)          # tilepy logs every slot at INFO level

import tilepy
from tilepy.include.CampaignDefinition import ObservationParameters
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap
from tilepy.include.MaskingTools import ZenithAngleCut
from tilepy.include.PointingTools import GetRegionPixReduced, NightDarkObservation
from tilepy.include.TilingDetermination import PGWinFoV


def observationParameters(mapPath, startTime, outDir, name):
    """tilepy's ObservationParameters for the LST configuration (references/tilepy/FollowupParameters_LST.ini), 2D algorithm, no plots, no ranking."""
    obspar = ObservationParameters()
    obspar.add_parsed_args(str(mapPath), startTime, str(root / "output"), "Gladeplus.h5", str(outDir), None, eventName=name)
    obspar.from_configfile(str(root / "references" / "tilepy" / "FollowupParameters_LST.ini"))   # fetched by tools/fetchTilepyConfigs.sh
    obspar.algorithm = "2D"
    obspar.doPlot = False
    obspar.doRank = False
    return obspar


def addExactSlotTimes(target, case):
    """Add the slot start times with their fractions of a second (slotsExact, ISO format) to a case saved before they were recorded. tilepy's slots start at
    fractional seconds, and the zenith cut of a candidate at the edge of visibility can depend on that fraction. Does nothing when they are already there."""
    with np.load(target) as saved:
        if "slotsExact" in saved.files:
            return
        arrays = {key: saved[key] for key in saved.files}
    obspar = observationParameters(root / case["map"], datetime.datetime.fromisoformat(case["startTime"]), target.parent, case["name"])
    slots = NightDarkObservation(datetime.datetime.fromisoformat(case["startTime"]), obspar)
    assert [slot.strftime("%Y-%m-%d %H:%M:%S") for slot in slots] == [str(value) for value in arrays["slots"]]
    np.savez_compressed(target, slotsExact=np.array([slot.isoformat() for slot in slots]), **arrays)


def runCase(case):
    """Run one case and write output/benchmark/<name>/tilepy.npz. Returns the wall time of PGWinFoV in s, or None when the case was already done."""
    outDir = root / "output" / "benchmark" / case["name"]
    target = outDir / "tilepy.npz"
    if target.exists():
        addExactSlotTimes(target, case)
        return None
    outDir.mkdir(parents=True, exist_ok=True)
    startTime = datetime.datetime.fromisoformat(case["startTime"])
    obspar = observationParameters(root / case["map"], startTime, outDir, case["name"])
    skymap = SkyMap(obspar, create_map_reader(obspar))
    reduced = skymap.getMap("prob", obspar.reducedNside)
    highResolution = skymap.getMap("prob", obspar.HRnside)
    regionRa, regionDec, regionArea = GetRegionPixReduced(reduced, obspar.percentageMOC, obspar.reducedNside, skymap.scheme)
    slots = NightDarkObservation(startTime, obspar)
    # tilepy's own test of each slot: the probability above the zenith cut must reach minProbcut (ZenithAngleCut), saved so the comparison uses tilepy's answer.
    slotOpen = np.array([bool(ZenithAngleCut(reduced, skymap.is_nested, slot, obspar)[0]) for slot in slots], dtype=bool)
    start = time.perf_counter()
    pointings, _ = PGWinFoV(skymap, case["name"], obspar, outDir)
    seconds = time.perf_counter() - start
    # Time to tilepy's first pointing alone: the same call with maxRuns = 1 (PGWinFoV stops after the first accepted slot).
    (outDir / "firstOnly").mkdir(exist_ok=True)
    obsparFirst = observationParameters(root / case["map"], startTime, outDir / "firstOnly", case["name"])
    obsparFirst.maxRuns = 1
    start = time.perf_counter()
    PGWinFoV(skymap, case["name"], obsparFirst, outDir / "firstOnly")
    firstSeconds = time.perf_counter() - start
    np.savez_compressed(
        target, reduced=np.asarray(reduced, dtype=float), highResolution=np.asarray(highResolution, dtype=float), isNested=skymap.is_nested,
        regionRa=regionRa, regionDec=regionDec, regionArea=regionArea,
        slots=np.array([slot.strftime("%Y-%m-%d %H:%M:%S") for slot in slots]), slotsExact=np.array([slot.isoformat() for slot in slots]),
        pointingTimes=np.array([str(value) for value in pointings["Time[UTC]"]]) if len(pointings) else np.array([], dtype=str),
        pointingRa=np.array(pointings["RA[deg]"], dtype=float) if len(pointings) else np.array([]),
        pointingDec=np.array(pointings["DEC[deg]"], dtype=float) if len(pointings) else np.array([]),
        pointingProbability=np.array(pointings["PGW"], dtype=float) if len(pointings) else np.array([]),
        slotOpen=slotOpen, tilepyVersion=tilepy.__version__, wallTime=seconds, firstWallTime=firstSeconds, fieldOfViewRadius=obspar.FOV, maxZenith=obspar.maxZenith, minProbcut=obspar.minProbcut, maxRuns=obspar.maxRuns,
        reducedNside=obspar.reducedNside, highResolutionNside=obspar.HRnside, latitude=obspar.lat.to_value("deg"), longitude=obspar.lon.to_value("deg"),
        height=obspar.height.to_value("m"))
    return seconds


def main():
    """Run every case of the JSON list given on the command line, reporting each one."""
    cases = json.loads(Path(sys.argv[1]).read_text())
    for index, case in enumerate(cases):
        seconds = runCase(case)
        status = "already done" if seconds is None else f"PGWinFoV {seconds:.1f} s"
        print(f"[{index + 1}/{len(cases)}] {case['name']}: {status}", flush=True)


if __name__ == "__main__":
    main()
