"""Tile choice for a ground telescope with fixed observation slots (the CTAO LST case of tilepy): joint choices of the tiles, and of the slots and tiles,
compared with tilepy's own schedule.

tilepy's 2D scheduler (PGWinFoV in tilepy 3.2.0, [seglararroyo2024tilepy]) is run by tools/runTilepyBenchmark.py, which saves its pointings, the maps as tilepy
regrids them, the night's slots and tilepy's own zenith-cut test of each slot. tilepy works slot by slot through the dark time and, in each slot, takes the
candidate centre (a pixel of its 90% region on the nside 256 grid, above the zenith cut) whose disc covers the most probability not yet covered: greedy maximum
coverage, one slot at a time. This module does not re-implement that rule; it takes tilepy's output as the reference and adds:
- the joint choice of one tile per slot on tilepy's slots (jointPlan), and of the slots too (freeSlotPlan), both maximising the probability of the union;
- the scoring of any set of tiles on tilepy's high-resolution grid, checked against the probabilities tilepy prints for its own tiles.

Every candidate disc is stored as a row of a sparse matrix over the high-resolution pixels, so the gains of all candidates are one sparse matrix-vector product.
Visibility of a candidate at a slot (centre above 90 - maxZenith degrees of altitude, tilepy's constraint) is computed with astropy.
Units: angles in degrees, times as UTC strings or astropy Time, probabilities per pixel summing to 1. Naming: camelCase, no unit suffixes.
"""
import itertools
import json
import time
from pathlib import Path

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
from astropy.time import Time
from scipy import sparse


class SlotProblem:
    """One tilepy case: the maps as tilepy uses them, the candidate tiles, their discs, and their visibility at every dark slot.

    Built from the tilepy.npz written by tools/runTilepyBenchmark.py. Attributes:
    - reduced, highResolution: probability per pixel on the reduced (nside 256) and high-resolution (nside 512) grids, in tilepy's ordering (isNested);
    - slots: start times (UTC strings) of all dark slots of the night; tilepySlots, tilepyRa, tilepyDec, tilepyProbability: tilepy's own pointings;
    - candidateRa, candidateDec (deg), candidatePixel (index on the reduced grid): the centres of the 90% region, in tilepy's order;
    - discs: sparse matrix (candidates x high-resolution pixels), 1 where the pixel is inside the candidate's disc of radius fieldOfViewRadius;
    - visible(slot): the candidates above the zenith cut at a slot, computed on demand; slotOpen(slot): tilepy's own zenith-cut test of the slot (saved by the runner);
    - tilepyTiles, tilepySlotIndices: tilepy's pointings as candidate indices and slot indices;
    - setupSeconds: wall time to load the case and build the discs.
    """

    def __init__(self, path):
        """Load a case from its tilepy.npz path and build the candidates, discs and visibility."""
        start = time.perf_counter()
        data = np.load(path)
        self.reduced, self.highResolution = data["reduced"], data["highResolution"]
        self.isNested = bool(data["isNested"])
        self.reducedNside, self.highResolutionNside = int(data["reducedNside"]), int(data["highResolutionNside"])
        self.fieldOfViewRadius, self.maxZenith = float(data["fieldOfViewRadius"]), float(data["maxZenith"])
        self.minProbcut, self.maxRuns = float(data["minProbcut"]), int(data["maxRuns"])
        self.location = co.EarthLocation(lat=float(data["latitude"]) * u.deg, lon=float(data["longitude"]) * u.deg, height=float(data["height"]) * u.m)
        self.slots = [str(slot) for slot in data["slots"]]
        # Exact start times (fractions of a second): visibility at the edge of the zenith cut can depend on them. Older cases lack them.
        self.slotTimes = [str(slot) for slot in data["slotsExact"]] if "slotsExact" in data.files else self.slots
        self.tilepySlots = [str(slot) for slot in data["pointingTimes"]]
        self.tilepyRa, self.tilepyDec, self.tilepyProbability = data["pointingRa"], data["pointingDec"], data["pointingProbability"]
        self.tilepyWallTime = float(data["wallTime"])
        self.regionArea = float(data["regionArea"])
        self.candidateRa, self.candidateDec = data["regionRa"], data["regionDec"]
        theta, phi = np.radians(90.0 - self.candidateDec), np.radians(self.candidateRa)
        self.candidatePixel = hp.ang2pix(self.reducedNside, theta, phi, nest=self.isNested)
        self.candidateVectors = hp.ang2vec(theta, phi)
        self.discs = discMatrix(self.candidateVectors, self.highResolutionNside, self.fieldOfViewRadius, self.isNested)
        self._visible = {}
        self.tilepySlotOpen = data["slotOpen"]
        self.tilepyVersion = str(data["tilepyVersion"])
        # tilepy's pointings as candidate indices: each pointing is a candidate centre, a pixel of the reduced grid in tilepy's ordering.
        pointingPixels = hp.ang2pix(self.reducedNside, self.tilepyRa, self.tilepyDec, nest=self.isNested, lonlat=True)
        self.tilepyTiles = [int(np.where(self.candidatePixel == pixel)[0][0]) for pixel in pointingPixels]
        self.tilepySlotIndices = [self.slots.index(slot) for slot in self.tilepySlots]
        self.setupSeconds = time.perf_counter() - start

    def visible(self, slotIndex):
        """Indices of the candidates above the zenith cut at the start of slot slotIndex (computed once per slot, then kept)."""
        if slotIndex not in self._visible:
            mask = aboveZenithCut(self.candidateRa, self.candidateDec, [self.slotTimes[slotIndex]], self.location, self.maxZenith)[0]
            self._visible[slotIndex] = np.where(mask)[0]
        return self._visible[slotIndex]

    def isVisible(self, slotIndex, candidate):
        """True when the candidate is above the zenith cut at the start of slot slotIndex."""
        visibleSet = self.visible(slotIndex)
        position = np.searchsorted(visibleSet, candidate)
        return bool(position < visibleSet.size and visibleSet[position] == candidate)

    def slotOpen(self, slotIndex):
        """tilepy's ZenithAngleCut test for slot slotIndex, as tilepy computed it: the probability above the zenith cut, on the reduced map, reaches minProbcut."""
        return bool(self.tilepySlotOpen[slotIndex])

    def discPixels(self, candidate):
        """High-resolution pixel indices inside the disc of one candidate."""
        return self.discs.indices[self.discs.indptr[candidate]:self.discs.indptr[candidate + 1]]

    def coverage(self, choice):
        """Probability of the union of the discs of the chosen candidates (indices), on the high-resolution grid: Σ_i p_i [pixel i in at least one disc]."""
        if len(choice) == 0:
            return 0.0
        covered = np.asarray(self.discs[list(choice)].sum(axis=0)).ravel() > 0
        return float(self.highResolution[covered].sum())

    def addedInOrder(self, choice):
        """Probability each chosen candidate adds, in the given order, not counting what earlier ones covered."""
        free = self.highResolution.copy()
        added = []
        for index in choice:
            pixels = self.discPixels(index)
            added.append(float(free[pixels].sum()))
            free[pixels] = 0.0
        return np.array(added)


def discMatrix(vectors, nside, radius, isNested):
    """Sparse CSR matrix (len(vectors) x 12 nside²) with a 1 for every pixel inside the disc of angular radius `radius` (deg) around each unit vector."""
    rows = [hp.query_disc(nside, vector, np.radians(radius), nest=isNested) for vector in vectors]
    indptr = np.concatenate(([0], np.cumsum([len(row) for row in rows])))
    indices = np.concatenate(rows).astype(np.int32) if rows else np.array([], dtype=np.int32)
    return sparse.csr_matrix((np.ones(indices.size, dtype=np.float32), indices, indptr), shape=(len(vectors), hp.nside2npix(nside)))


def slotTime(slot):
    """astropy Time (UTC) of a slot start given as an ISO string, with or without a fraction of a second and a time zone."""
    from datetime import datetime
    return Time(datetime.fromisoformat(str(slot)), scale="utc")


def aboveZenithCut(ra, dec, slots, location, maxZenith):
    """Boolean array (slots x points): True when the point (RA, Dec in degrees) is above an altitude of 90 - maxZenith degrees at the slot's start time."""
    coordinates = co.SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")
    return np.array([coordinates.transform_to(co.AltAz(obstime=slotTime(slot), location=location)).alt.deg > 90.0 - maxZenith for slot in slots])


def jointPlan(problem, slotIndices, startChoice, fixedFirst=False, restarts=20, seed=0, timeBudget=None):
    """Joint choice of one tile per slot (the given slots) that maximises the probability of the union of their discs, each tile visible at its slot.

    Coordinate ascent: for each slot in turn, replace its tile by the visible candidate that adds most to the union of the other slots' tiles,
        j_s = arg max_{j visible at s} Σ_i p_i [i in disc j] [i not in any disc of the other slots],
    where p_i is the probability of high-resolution pixel i, [·] the indicator function and arg max the candidate that maximises the sum; repeat until no slot
    changes. Every step can only raise the union, so it ends at a local optimum. It runs from startChoice (tilepy's tiles), then from perturbations of the best
    plan found (one or two slots moved to a random visible candidate whose disc holds probability), `restarts` times in all, and keeps the best (iterated local
    search). With fixedFirst=True the first slot keeps its start tile (a first pointing already committed). timeBudget (s), if given, stops the restarts once
    it is spent. Returns (candidate indices, one per slot, in slot order; their union probability; seconds).
    """
    start = time.perf_counter()
    rng = np.random.default_rng(seed)
    visibleSets = [problem.visible(slot) for slot in slotIndices]
    allDiscMass = problem.discs @ problem.highResolution
    discMass = [allDiscMass[visibleSet] for visibleSet in visibleSets]                 # probability inside each visible disc, for drawing perturbations
    firstFree = 1 if fixedFirst else 0

    def ascend(choice):
        """Coordinate ascent from one start, keeping the number of chosen discs over every pixel; returns the local optimum and its union."""
        choice = list(choice)
        counts = np.zeros(problem.highResolution.size, dtype=np.int16)
        for index in choice:
            counts[problem.discPixels(index)] += 1
        improved = True
        while improved:
            improved = False
            for position in range(firstFree, len(choice)):
                counts[problem.discPixels(choice[position])] -= 1
                free = np.where(counts > 0, 0.0, problem.highResolution)
                gains = (problem.discs @ free)[visibleSets[position]]   # all candidates, then the visible ones: no copy of the disc matrix
                bestLocal = int(np.argmax(gains))
                currentGain = float(free[problem.discPixels(choice[position])].sum())
                if gains[bestLocal] > currentGain + 1e-12:
                    choice[position], improved = int(visibleSets[position][bestLocal]), True
                counts[problem.discPixels(choice[position])] += 1
        return choice, float(problem.highResolution[counts > 0].sum())

    best, bestValue = ascend(startChoice)
    for _ in range(restarts):
        if timeBudget is not None and time.perf_counter() - start > timeBudget:
            break
        trial = list(best)
        for position in rng.choice(np.arange(firstFree, len(trial)), size=min(2, len(trial) - firstFree), replace=False):
            weights = discMass[position] / discMass[position].sum()
            trial[position] = int(visibleSets[position][rng.choice(weights.size, p=weights)])
        candidate, value = ascend(trial)
        if value > bestValue + 1e-12:
            best, bestValue = candidate, value
    return best, bestValue, time.perf_counter() - start


def frontLoaded(problem, slotIndices, choice, fixedFirst=False):
    """The same tiles, reassigned to the same slots so that probability arrives as early as possible: among the assignments that keep every tile visible
    at its slot, the one with the largest cumulative probability after the first slot, then after the second, and so on (lexicographic order).
    With fixedFirst=True the first tile stays in the first slot. Returns the reassigned candidate indices, one per slot. Tries all n! assignments (n ≤ 6)."""
    firstFree = 1 if fixedFirst else 0
    bestKey, bestOrder = None, list(choice)
    for permutation in itertools.permutations(choice[firstFree:]):
        order = list(choice[:firstFree]) + list(permutation)
        if not all(problem.isVisible(slot, tile) for slot, tile in zip(slotIndices, order)):
            continue
        key = tuple(np.round(np.cumsum(problem.addedInOrder(order)), 12))
        if bestKey is None or key > bestKey:
            bestKey, bestOrder = key, order
    return bestOrder


# New moons of 2026 (UTC dates), so that every start date has a dark night at La Palma. Computed with astropy (minima of the Moon-Sun separation,
# get_body and get_sun, hourly over 2026); the US Naval Observatory tables [usnoMoonPhases] list the same dates. Only the date is used.
newMoonDates2026 = ("2026-01-18", "2026-02-17", "2026-03-19", "2026-04-17", "2026-05-16", "2026-06-15",
                    "2026-07-14", "2026-08-12", "2026-09-11", "2026-10-10", "2026-11-09", "2026-12-09")


def benchmarkCases(mapFolder, startHour="19:00:00", largeArea=5000.0):
    """The list of benchmark cases: every public sky map of mapFolder (files <event>_bayestar.fits.gz) at its real trigger time and on the evening of each
    2026 new moon at startHour UTC (tilepy then takes the dark slots of the first night after it). The sky map is the same at every date; only which part of
    the sky is up at night changes, so the dates sample the visibility. Maps whose 90% area exceeds largeArea (deg²) are run at their trigger time only: no
    tile of the LST reaches tilepy's minProbcut on them, and tilepy takes many minutes per case there (it evaluates about 10^5 candidate discs per slot).
    Output: list of dictionaries {"name", "map", "startTime", "event", "kind"} (kind is "trigger" or "newMoon"), with map paths as given."""
    from astropy.io import fits
    cases = []
    for mapPath in sorted(Path(mapFolder).glob("*_bayestar.fits.gz")):
        event = mapPath.name.split("_")[0]
        triggerTime = fits.getheader(mapPath, 1)["DATE-OBS"].replace("T", " ")[:19]
        cases.append(dict(name=f"{event}_trigger", map=str(mapPath), startTime=triggerTime, event=event, kind="trigger"))
        if credibleAreaOfFile(mapPath) > largeArea:
            continue
        for date in newMoonDates2026:
            cases.append(dict(name=f"{event}_{date}", map=str(mapPath), startTime=f"{date} {startHour}", event=event, kind="newMoon"))
    return cases


def credibleAreaOfFile(mapPath, credibility=0.9):
    """90% credible area in deg² of a HEALPix sky map file (first column, any ordering): the smallest number of pixels holding that probability, times the pixel area."""
    probability = hp.read_map(str(mapPath), field=0)
    cumulative = np.cumsum(np.sort(probability)[::-1])
    return float((np.searchsorted(cumulative, credibility * cumulative[-1]) + 1) * hp.nside2pixarea(hp.npix2nside(probability.size), degrees=True))


def writeCases(cases, path):
    """Write the cases as the JSON list that tools/runTilepyBenchmark.py reads."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(cases, indent=1))


def analyseCase(path, restarts=5):
    """Every number the CTAO comparison needs for one case (a tilepy.npz written by tools/runTilepyBenchmark.py).

    Output: a dictionary with
    - tilepy: its version, slots, pointings and probabilities, its wall time for the whole plan and for the first pointing alone (s);
    - scoringCheck: the largest difference between the probability v0's scoring gives each of tilepy's tiles (in tilepy's order, overlaps charged to the later
      tile) and the probability tilepy prints for it (4 decimals): a check that both count the same pixels;
    - tilepyUnion: probability of the union of tilepy's tiles on the high-resolution grid, and tilepyAdded per tile;
    - joint: the joint choice on tilepy's slots after one ascent from tilepy's tiles and after `restarts` perturbations, reassigned to the slots so that
      probability arrives early (frontLoaded), the probability each adds per slot, and the compute times;
    - jointFirstFixed: the joint choice with tilepy's first tile committed (the first pointing issued at once, the rest optimised afterwards);
    - freeSlot: the joint choice of the slots and the tiles (freeSlotPlan), with its slots, the probability each tile adds, and how many minutes later its first
      slot and its slots on average come than tilepy's; freeSlotFirstFixed: the same with tilepy's first slot and tile committed;
    - setupSeconds: v0's time to load the case and build the candidate discs.
    Cases where tilepy accepts no tile return the tilepy part only (no tile reached minProbcut).
    """
    data = np.load(path)
    result = dict(path=str(path), tilepyVersion=str(data["tilepyVersion"]), slotsTotal=int(len(data["slots"])), regionArea=float(data["regionArea"]),
                  tilepySlots=[str(slot) for slot in data["pointingTimes"]], tilepyProbability=data["pointingProbability"].tolist(),
                  tilepyWallTime=float(data["wallTime"]), tilepyFirstWallTime=float(data["firstWallTime"]))
    if len(data["pointingTimes"]) == 0:
        return result
    problem = SlotProblem(path)
    slots, tilepyTiles = problem.tilepySlotIndices, problem.tilepyTiles
    tilepyAdded = problem.addedInOrder(tilepyTiles)
    result.update(scoringCheck=float(np.max(np.abs(np.round(tilepyAdded, 4) - problem.tilepyProbability))), tilepyUnion=problem.coverage(tilepyTiles),
                  tilepyAdded=tilepyAdded.tolist(), setupSeconds=problem.setupSeconds,
                  tilepyTiles=[(float(problem.candidateRa[t]), float(problem.candidateDec[t])) for t in tilepyTiles],
                  slotTimes=[problem.slots[slot] for slot in slots])
    ascent, ascentValue, ascentSeconds = jointPlan(problem, slots, tilepyTiles, restarts=0)
    joint, jointValue, jointSeconds = jointPlan(problem, slots, tilepyTiles, restarts=restarts)
    joint = frontLoaded(problem, slots, joint)
    fixed, fixedValue, fixedSeconds = jointPlan(problem, slots, tilepyTiles, fixedFirst=True, restarts=restarts)
    fixed = frontLoaded(problem, slots, fixed, fixedFirst=True)
    result.update(ascentUnion=ascentValue, ascentSeconds=ascentSeconds, jointUnion=jointValue, jointSeconds=jointSeconds,
                  jointAdded=problem.addedInOrder(joint).tolist(), jointFirstFixedUnion=fixedValue, jointFirstFixedSeconds=fixedSeconds,
                  jointFirstFixedAdded=problem.addedInOrder(fixed).tolist(),
                  jointTiles=[(float(problem.candidateRa[t]), float(problem.candidateDec[t])) for t in joint],
                  jointFirstFixedTiles=[(float(problem.candidateRa[t]), float(problem.candidateDec[t])) for t in fixed])
    freeSlots, freeTiles, freeValue, freeSeconds = freeSlotPlan(problem, len(tilepyTiles), slots, tilepyTiles, restarts=restarts)
    slotDelay = [(slotTime(problem.slotTimes[free]) - slotTime(problem.slotTimes[taken])).to_value("min") for free, taken in zip(freeSlots, slots)]
    result.update(freeSlotUnion=freeValue, freeSlotSeconds=freeSeconds, freeSlotTimes=[problem.slots[slot] for slot in freeSlots],
                  freeSlotAdded=problem.addedInOrder(freeTiles).tolist(),
                  freeSlotTiles=[(float(problem.candidateRa[t]), float(problem.candidateDec[t])) for t in freeTiles],
                  freeSlotFirstDelay=slotDelay[0], freeSlotMeanDelay=float(np.mean(slotDelay)))
    firstSlots, firstTiles, firstValue, firstSeconds = freeSlotPlan(problem, len(tilepyTiles), slots, tilepyTiles, restarts=restarts, fixedFirst=True)
    result.update(freeSlotFirstFixedUnion=firstValue, freeSlotFirstFixedSeconds=firstSeconds,
                  freeSlotFirstFixedTimes=[problem.slots[slot] for slot in firstSlots], freeSlotFirstFixedAdded=problem.addedInOrder(firstTiles).tolist())
    return result


def fileHash(path):
    """SHA-256 of a file's bytes, so that a cached analysis is redone when its input file changes."""
    import hashlib
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def analyseCaseCached(path, restarts=5):
    """analyseCase, cached in cache/ by the content of the case file, the number of restarts and the code of v0 (cacheUtils)."""
    repositoryRoot = Path(__file__).resolve().parent.parent
    relativePath = Path(path).resolve().relative_to(repositoryRoot)          # relative: the key survives a move or rename of the repository
    return _analyseCaseByContent(str(relativePath), fileHash(path), restarts)


def _cachedAnalysis(relativePath, contentHash, restarts):
    """The cached call behind analyseCaseCached: relativePath is relative to the repository root; contentHash only enters the cache key."""
    return analyseCase(Path(__file__).resolve().parent.parent / relativePath, restarts)


import cacheUtils as _cacheUtils                                   # imported here: cacheUtils imports nothing from this module
_analyseCaseByContent = _cacheUtils.cached(_cachedAnalysis)


def freeSlotPlan(problem, slotCount, startSlots, startChoice, restarts=5, seed=0, fixedFirst=False):
    """Joint choice of both the slots and the tiles: slotCount distinct slots among all the night's open slots (tilepy's zenith-cut test passes), one visible
    tile in each, maximising the probability of the union of the tiles.

    Coordinate ascent over (slot, tile) pairs: for each position in turn, replace its pair by the best pair over every open slot not used by the other positions,
        (s, j) = arg max_{s open and unused, j visible at s} Σ_i p_i [i in disc j] [i not in any disc of the other positions],
    with the notation of jointPlan; repeat until no position changes, from tilepy's slots and tiles and from `restarts` perturbations of the best plan (one
    position moved to a random open slot and a random visible tile weighted by its disc probability). The plan may use later slots than tilepy's, which delays
    the observations: the covered probability does not count that cost. With fixedFirst=True the first slot and its tile stay as given (tilepy's first pointing
    issued at once) and only the other positions move, among the slots after it. Returns (slot indices sorted in time, their tiles, union probability, seconds).
    """
    start = time.perf_counter()
    rng = np.random.default_rng(seed)
    openSlots = [slot for slot in range(len(problem.slots)) if problem.slotOpen(slot) and (not fixedFirst or slot > startSlots[0])]
    firstFree = 1 if fixedFirst else 0
    allDiscMass = problem.discs @ problem.highResolution

    def ascend(slots, choice):
        """Coordinate ascent over (slot, tile) pairs from one start; returns the local optimum and its union."""
        slots, choice = list(slots), list(choice)
        counts = np.zeros(problem.highResolution.size, dtype=np.int16)
        for index in choice:
            counts[problem.discPixels(index)] += 1
        improved = True
        while improved:
            improved = False
            for position in range(firstFree, len(choice)):
                counts[problem.discPixels(choice[position])] -= 1
                free = np.where(counts > 0, 0.0, problem.highResolution)
                gains = problem.discs @ free
                currentGain = float(free[problem.discPixels(choice[position])].sum())
                bestSlot, bestTile, bestGain = slots[position], choice[position], currentGain
                for slot in openSlots:
                    if slot in slots and slot != slots[position]:
                        continue
                    visible = problem.visible(slot)
                    if visible.size == 0:
                        continue
                    local = int(np.argmax(gains[visible]))
                    if gains[visible][local] > bestGain + 1e-12:
                        bestSlot, bestTile, bestGain = slot, int(visible[local]), float(gains[visible][local])
                if (bestSlot, bestTile) != (slots[position], choice[position]):
                    slots[position], choice[position], improved = bestSlot, bestTile, True
                counts[problem.discPixels(choice[position])] += 1
        return slots, choice, float(problem.highResolution[counts > 0].sum())

    bestSlots, best, bestValue = ascend(startSlots, startChoice)
    for _ in range(restarts):
        trialSlots, trial = list(bestSlots), list(best)
        position = int(rng.integers(firstFree, len(trial))) if len(trial) > firstFree else None
        if position is None:
            break
        unused = [slot for slot in openSlots if slot not in trialSlots]
        if not unused:
            break
        slot = int(rng.choice(unused))
        visible = problem.visible(slot)
        if visible.size == 0:
            continue
        weights = allDiscMass[visible] / allDiscMass[visible].sum()
        trialSlots[position], trial[position] = slot, int(visible[rng.choice(visible.size, p=weights)])
        candidateSlots, candidate, value = ascend(trialSlots, trial)
        if value > bestValue + 1e-12:
            bestSlots, best, bestValue = candidateSlots, candidate, value
    order = np.argsort(bestSlots)
    return [bestSlots[k] for k in order], [best[k] for k in order], bestValue, time.perf_counter() - start

