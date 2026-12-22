"""Measures where tilepy's scheduling time goes, and what is left of it without repeated work (read by v0/schedulingTime.ipynb).

Three parts, each written to output/profiling/ (git-ignored):
- addendum.json: the three addendum cases (tools/runTilepySmallFov.py, one run per tile that fits in the 1 h budget). For tilepy as released and for the
  variant of tools/tilepyWithoutRepeats.py: the time of each stage and of each slot, and the pointings. Counts of pixels transformed to horizontal
  coordinates and of discs summed come from a separate run, so that counting does not slow the timed one.
- lstTimes.json: the same two timings with tilepy's LST configuration on one night of the CTAO benchmark, for every map tiled then.
- lstPointings.json: the variant on every case of the CTAO benchmark, compared with the pointings tilepy gave there.
Needs the tilepy environment (.venv) and the outputs of tools/runAddendum.py and tools/runTilepyBenchmark.py. From the repository root:
    .venv/bin/python tools/profileTilepy.py                       # all three parts, about 20 min
    .venv/bin/python tools/profileTilepy.py lstTimes lstPointings # only the parts named
"""
import datetime
import json
import logging
import sys
import time
from contextlib import contextmanager
from multiprocessing import Pool
from pathlib import Path

import numpy as np

root = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(root / "tools"), str(root / "v0")]
import runTilepyBenchmark
import runTilepySmallFov
import tilepyWithoutRepeats
logging.disable(logging.CRITICAL)                       # tilepy logs every slot; the timing should not include the console
import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import tilepy
from tilepy.include import TilingDetermination
from tilepy.include.MapManagement.MapReader import create_map_reader
from tilepy.include.MapManagement.SkyMap import SkyMap

outFolder = root / "output" / "profiling"
repeats = 3                                             # the run with the median total is kept (Placeholder: enough to damp other load)
lstNight = "2026-03-19"                                 # the new-moon night of the two examples of v0/ctaComparison.ipynb
stageFunctions = {"GetRegionPixReduced": "region", "NightDarkObservation": "darkSlots", "ZenithAngleCut": "zenithCut", "ComputeProbability2D": "discSums"}


@contextmanager
def stageTimers(record):
    """While active, the functions PGWinFoV calls are timed: record[stage] receives one wall time in s per call."""
    originals = {name: getattr(TilingDetermination, name) for name in stageFunctions}

    def timed(function, stage):
        """The function, with the wall time of each call appended to record[stage]."""
        def wrapper(*positional, **keywords):
            """Call the function and record its wall time."""
            start = time.perf_counter()
            answer = function(*positional, **keywords)
            record.setdefault(stage, []).append(time.perf_counter() - start)
            return answer
        return wrapper

    for name, stage in stageFunctions.items():
        setattr(TilingDetermination, name, timed(originals[name], stage))
    try:
        yield
    finally:
        for name, function in originals.items():
            setattr(TilingDetermination, name, function)


@contextmanager
def workCounters(counts):
    """While active, counts["coordinates"] and counts["discs"] add up the coordinates transformed by astropy and the discs summed by tilepy or the variant."""
    transform, disc = co.SkyCoord.transform_to, hp.query_disc
    counts.update(coordinates=0, discs=0)

    def countedTransform(self, *positional, **keywords):
        """astropy's SkyCoord.transform_to, counting the coordinates."""
        counts["coordinates"] += self.size
        return transform(self, *positional, **keywords)

    def countedDisc(*positional, **keywords):
        """healpy's query_disc, counting the calls."""
        counts["discs"] += 1
        return disc(*positional, **keywords)

    co.SkyCoord.transform_to, hp.query_disc = countedTransform, countedDisc
    try:
        yield
    finally:
        co.SkyCoord.transform_to, hp.query_disc = transform, disc


def schedule(obspar, name, outDir, reuse, record=None, counts=None):
    """Read the map and run PGWinFoV once, as released (reuse False) or without repeated work (reuse True).

    Output: dictionary with the pointings (ra, dec in degrees, probability, time), the total wall time in s from the map file, and, with a record, the time of
    each stage. The time inside PGWinFoV that no stage function accounts for is the regridding of the map plus small bookkeeping ("regrid").
    """
    outDir.mkdir(parents=True, exist_ok=True)
    record = {} if record is None else record
    start = time.perf_counter()
    skymap = SkyMap(obspar, create_map_reader(obspar))
    record["read"] = [time.perf_counter() - start]
    inner = tilepyWithoutRepeats.withoutRepeats() if reuse else None
    work = inner.__enter__() if reuse else None
    try:
        with stageTimers(record):
            if counts is None:
                pointings, _ = TilingDetermination.PGWinFoV(skymap, name, obspar, outDir)
            else:
                with workCounters(counts):
                    pointings, _ = TilingDetermination.PGWinFoV(skymap, name, obspar, outDir)
    finally:
        if reuse:
            inner.__exit__(None, None, None)
    total = time.perf_counter() - start
    record["regrid"] = [total - sum(sum(values) for values in record.values())]
    columns = {"ra": "RA[deg]", "dec": "DEC[deg]", "probability": "PGW"}
    result = {key: np.array(pointings[column], dtype=float).tolist() if len(pointings) else [] for key, column in columns.items()}
    result["time"] = [str(value) for value in pointings["Time[UTC]"]] if len(pointings) else []
    return dict(result, totalSeconds=total, stages=record, wholeSkyTests=None if work is None else work.wholeSkyTests,
                tilepyTests=None if work is None else work.tilepyTests)


def samePointings(first, second):
    """True when two schedules hold the same tiles, with the same printed probabilities, at the same times."""
    return all(first[key] == second[key] for key in ("ra", "dec", "probability", "time"))


def compare(makeParameters, name, outDir, repetitions, count):
    """Time tilepy as released and without repeated work on one case (median of the repetitions), with the work counts of one more run when count is True."""
    answer = {}
    for label, reuse in (("tilepy", False), ("withoutRepeats", True)):
        runs = [schedule(makeParameters(), name, outDir, reuse) for _ in range(repetitions)]
        answer[label] = sorted(runs, key=lambda run: run["totalSeconds"])[len(runs) // 2]
        if count:
            counts = {}
            schedule(makeParameters(), name, outDir, reuse, counts=counts)
            answer[label]["counts"] = counts
    answer["samePointings"] = samePointings(answer["tilepy"], answer["withoutRepeats"])
    return answer


def lstParameters(case, outDir):
    """tilepy's LST configuration for one case of the CTAO benchmark."""
    return runTilepyBenchmark.observationParameters(root / case["map"], datetime.datetime.fromisoformat(case["startTime"]), outDir, case["name"])


def checkLstCase(case):
    """Run the variant on one benchmark case and compare with tilepy's saved pointings. Output: (name, number of pointings, same or not, slots tested by rotation and by tilepy)."""
    outDir = outFolder / "runs" / case["name"]
    ours = schedule(lstParameters(case, outDir), case["name"], outDir, True)
    saved = np.load(root / "output" / "benchmark" / case["name"] / "tilepy.npz")
    reference = dict(ra=saved["pointingRa"].tolist(), dec=saved["pointingDec"].tolist(), probability=saved["pointingProbability"].tolist(),
                     time=[str(value) for value in saved["pointingTimes"]])
    return dict(name=case["name"], pointings=len(reference["ra"]), same=samePointings(ours, reference), wholeSkyTests=ours["wholeSkyTests"],
                tilepyTests=ours["tilepyTests"], slots=len(saved["slots"]))


def profileAddendum():
    """Part addendum.json: time and count the work of both schedulers on the three addendum cases."""
    # astropy reads its Earth-orientation table at the first transformation of a process; it is timed here once and kept out of the stages.
    addendum = dict(tilepyVersion=tilepy.__version__, earthOrientationSeconds=warmUp(), cases={})
    for case in json.loads((root / "output" / "addendum" / "cases.json").read_text()):
        outDir = outFolder / "runs" / f"addendum-{case['event']}"
        fitting = int(np.load(root / "output" / "addendum" / case["event"] / "tilepy.npz")["fitting"])

        def smallFieldParameters():
            """The addendum's telescope, with one run per tile that fits in the budget."""
            obspar = runTilepySmallFov.smallFieldParameters(root / case["map"], datetime.datetime.fromisoformat(case["startIso"]), outDir, case["event"])
            obspar.maxRuns = fitting
            return obspar

        addendum["cases"][case["event"]] = compare(smallFieldParameters, case["event"], outDir, repeats, True)
        report(case["event"], addendum["cases"][case["event"]])
    return addendum


def timeLstNight():
    """Part lstTimes.json: time both schedulers on every map of one night of the CTAO benchmark."""
    warmUp()
    lstTimes = {}
    for case in benchmarkCases():
        if case["name"].endswith(lstNight):
            outDir = outFolder / "runs" / case["name"]
            lstTimes[case["name"]] = compare(lambda: lstParameters(case, outDir), case["name"], outDir, 1, False)
            report(case["name"], lstTimes[case["name"]])
    return lstTimes


def checkLstPointings():
    """Part lstPointings.json: compare the variant with tilepy's saved pointings on every case of the CTAO benchmark."""
    with Pool(3) as pool:                               # three processes fit in the memory of the machine (9 GB)
        checks = pool.map(checkLstCase, benchmarkCases(), chunksize=1)
    print(f"LST benchmark: {sum(check['same'] for check in checks)} of {len(checks)} cases with the same pointings", flush=True)
    return checks


def warmUp():
    """Make astropy read its Earth-orientation table, and return the wall time in s."""
    start = time.perf_counter()
    co.SkyCoord(0 * u.deg, 0 * u.deg).transform_to(co.AltAz(obstime=datetime.datetime(2026, 3, 19), location=co.EarthLocation.from_geodetic(-17.89, 28.76)))
    return time.perf_counter() - start


def benchmarkCases():
    """The list of cases of the CTAO benchmark."""
    return json.loads((root / "output" / "benchmark" / "cases.json").read_text())


def report(name, comparison):
    """Print the two times of a case and whether the pointings agree."""
    print(name, *(f"{label} {comparison[label]['totalSeconds']:.2f} s" for label in ("tilepy", "withoutRepeats")),
          "same pointings:", comparison["samePointings"], flush=True)


def main():
    """Run the parts named on the command line (default: all) and write their JSON files."""
    parts = {"addendum": profileAddendum, "lstTimes": timeLstNight, "lstPointings": checkLstPointings}
    outFolder.mkdir(parents=True, exist_ok=True)
    for name in sys.argv[1:] or parts:
        (outFolder / f"{name}.json").write_text(json.dumps(parts[name](), indent=1))


if __name__ == "__main__":
    main()
