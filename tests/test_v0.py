"""Regression tests for v0. Run with: python -m pytest tests  (or python tests/test_v0.py)."""
import pathlib
import sys

import healpy as hp
import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "v0"))
import skymapUtils as su
import tilingUtils as tl
import tspUtils as tsp

caseOfTilepy = pathlib.Path(__file__).resolve().parent.parent / "output" / "benchmark" / "S200115j_2026-03-19" / "tilepy.npz"   # written by tools/runTilepyBenchmark.py


def test_skymapAreaAndNormalisation():
    """Each example map sums to 1 and its 90% credible area is within 2% of the requested one."""
    for kind, area in (("compact", 50.0), ("banana", 1000.0), ("ring", 5000.0)):
        probability = su.exampleSkymap(kind, nside=128)
        assert abs(probability.sum() - 1.0) < 1e-12
        assert abs(su.credibleArea(probability) / area - 1.0) < 0.02


def test_tspHeuristicAgainstExact():
    """On 20 random sets of 10 points, the local search path is within 5% of the exact Held-Karp path."""
    rng = np.random.default_rng(1)
    for _ in range(20):
        points = rng.random((10, 2))
        distance = np.linalg.norm(points[:, None] - points[None], axis=2)
        assert tsp.pathLength(distance, tsp.solve(distance)) <= 1.05 * tsp.pathLength(distance, tsp.exact(distance))


def test_tspKeepsStartAndVisitsAll():
    """The solver starts at point 0 and visits each of 30 points exactly once."""
    distance = np.linalg.norm(np.random.default_rng(2).random((30, 2))[:, None] - np.random.default_rng(2).random((30, 2))[None], axis=2)
    order = tsp.solve(distance)
    assert order[0] == 0 and sorted(order) == list(range(30))


def test_orderingsCoverTheSameProbability():
    """All orderings of one tile set cover the same probability, and the TSP order is not longer than the selection order."""
    probability = su.exampleSkymap("banana", nside=64)
    telescope = tl.Telescope(3.0, 60.0, 1.0, 0.1)
    centers, _ = tl.greedyTiles(probability, 3.0, 10, candidateNside=16)
    result = tl.orderingsOfASet(probability, centers, telescope)
    totals = [added.sum() for _, _, added in result.values()]
    assert np.allclose(totals, totals[0])
    assert result["TSP"][1][-1] <= result["greedy order (tilepy)"][1][-1] + 1e-9


def test_slewTimeIsZeroWithoutMoveAndMonotonic():
    """The slew time is 0 for no move and grows with the separation."""
    separations = np.array([0.0, 0.1, 1.0, 10.0])
    times = tl.slewTime(separations, 1.0, 0.1)
    assert times[0] == 0.0 and np.all(np.diff(times) > 0)


def test_budgetPlansRespectTheBudgetAndAwareIsNotWorse():
    """Both budgeted plans end inside the budget, and the slew-aware plan covers at least as much as the greedy one."""
    probability = su.exampleSkymap("banana", nside=64)
    telescope = tl.Telescope(1.0, 60.0, 1.0, 0.1)
    budget = 1800.0
    tilepy = tl.tilepyPlan(probability, telescope, budget, candidateNside=32)
    aware = tl.slewAwarePlan(probability, telescope, budget, candidateNside=32)
    assert tilepy[1][-1] <= budget and aware[1][-1] <= budget
    assert aware[2].sum() >= tilepy[2].sum()


def test_figureOfMeritBudgetAndWeight():
    """The figure of merit counts only the tiles inside the budget and applies the time weight."""
    times, added = np.array([10.0, 20.0, 30.0]), np.array([0.1, 0.2, 0.3])
    assert abs(tl.figureOfMerit(times, added, 25.0) - 0.3) < 1e-12
    assert abs(tl.figureOfMerit(times, added, 25.0, lambda t: 0.5 + 0 * t) - 0.15) < 1e-12


def test_iteratedSearchNearExact():
    """On 10 random sets of 13 points, the iterated search (100 iterations) is within 2% of the exact path."""
    rng = np.random.default_rng(3)
    for _ in range(10):
        points = rng.random((13, 2))
        distance = np.linalg.norm(points[:, None] - points[None], axis=2)
        assert tsp.pathLength(distance, tsp.solve(distance, 100)) <= 1.02 * tsp.pathLength(distance, tsp.exact(distance))


def test_latencyOrdering():
    """The latency search keeps the start, does not worsen the latency, is within 5% of brute force on 8 tiles, and with equal slews returns decreasing weight."""
    rng = np.random.default_rng(5)
    points = rng.random((8, 2))
    slew = np.linalg.norm(points[:, None] - points[None], axis=2)
    weights = rng.random(8)
    import itertools
    brute = min(tsp.latency(slew, weights, np.array((0,) + p), 1.0) for p in itertools.permutations(range(1, 8)))
    start = np.arange(8)
    found = tsp.latencySearch(slew, weights, start, 1.0)
    assert found[0] == 0 and tsp.latency(slew, weights, found, 1.0) <= tsp.latency(slew, weights, start, 1.0)
    assert tsp.latency(slew, weights, found, 1.0) <= 1.05 * brute
    # With equal moves the optimum is the order of decreasing weight (after the fixed first tile).
    flat = np.ones((8, 8)) - np.eye(8)
    assert list(tsp.latencySearch(flat, weights, np.arange(8), 1.0)[1:]) == list(1 + np.argsort(-weights[1:]))


def test_ctaScoringMatchesTilepyAndJointIsNotWorse():
    """On a saved tilepy run (skipped when absent), v0's disc sums on tilepy's own tiles give the probabilities tilepy prints (4 decimals), and the joint
    choice on tilepy's slots, with or without the first tile fixed, covers at least as much as tilepy's tiles."""
    if not caseOfTilepy.exists():
        print("skipped: no saved tilepy run")
        return
    import ctaUtils
    problem = ctaUtils.SlotProblem(caseOfTilepy)
    slots, tiles = problem.tilepySlotIndices, problem.tilepyTiles
    assert np.allclose(np.round(problem.addedInOrder(tiles), 4), problem.tilepyProbability)
    tilepyUnion = problem.coverage(tiles)
    _, jointValue, _ = ctaUtils.jointPlan(problem, slots, tiles, restarts=0)
    fixed, fixedValue, _ = ctaUtils.jointPlan(problem, slots, tiles, fixedFirst=True, restarts=0)
    assert jointValue >= tilepyUnion - 1e-12 and fixedValue >= tilepyUnion - 1e-12 and fixed[0] == tiles[0]


def test_frontLoadedKeepsTilesAndVisibility():
    """frontLoaded only reassigns the same tiles to the slots, each visible at its new slot, and never lowers the probability gathered in the first slot."""
    if not caseOfTilepy.exists():
        print("skipped: no saved tilepy run")
        return
    import ctaUtils
    problem = ctaUtils.SlotProblem(caseOfTilepy)
    slots, tiles = problem.tilepySlotIndices, problem.tilepyTiles
    reordered = ctaUtils.frontLoaded(problem, slots, tiles)
    assert sorted(reordered) == sorted(tiles)
    assert all(problem.isVisible(slot, tile) for slot, tile in zip(slots, reordered))
    assert problem.addedInOrder(reordered)[0] >= problem.addedInOrder(tiles)[0] - 1e-12


def test_scorePlanCountsUnionInsideBudgetAboveCut():
    """The common score counts overlapping discs once, ignores pointings that end after the budget, and drops pointings below the altitude cut."""
    import datetime
    import tileXUtils
    from addendumUtils import laPalma
    probability = su.exampleSkymap("compact", nside=64)
    peak = int(np.argmax(probability))
    ra, dec = hp.pix2ang(64, peak, lonlat=True)
    start = datetime.datetime(2026, 3, 19, 0, 0, tzinfo=datetime.timezone.utc)
    twice = tileXUtils.scorePlan(probability, 1.0, [ra, ra], [dec, dec], [0.0, 70.0], 60.0, laPalma, start, 1e6, minimumAltitude=-90.0)
    once = tileXUtils.scorePlan(probability, 1.0, [ra], [dec], [0.0], 60.0, laPalma, start, 1e6, minimumAltitude=-90.0)
    assert abs(twice["coverage"] - once["coverage"]) < 1e-12
    assert tileXUtils.scorePlan(probability, 1.0, [ra], [dec], [0.0], 60.0, laPalma, start, 30.0, minimumAltitude=-90.0)["coverage"] == 0.0
    blocked = tileXUtils.scorePlan(probability, 1.0, [ra], [dec], [0.0], 60.0, laPalma, start, 1e6, minimumAltitude=90.0)
    assert blocked["coverage"] == 0.0 and blocked["belowCut"] == 1


def test_altitudesByRotationMatchAstropy():
    """The altitude from one rotation per moment is within 0.4 arcmin of astropy's over the whole sky, on two dates half a year apart, and the zenith is at 90 deg."""
    import datetime
    import astropy.coordinates as co
    import astropy.units as u
    import timingUtils
    from addendumUtils import laPalma
    ra, dec = hp.pix2ang(16, np.arange(hp.nside2npix(16)), lonlat=True)
    vectors = hp.ang2vec(ra, dec, lonlat=True)
    for month in (3, 9):
        moment = datetime.datetime(2026, month, 19, 23, 0, tzinfo=datetime.timezone.utc)
        exact = co.SkyCoord(ra * u.deg, dec * u.deg).transform_to(co.AltAz(obstime=moment, location=laPalma)).alt.deg
        assert np.abs(timingUtils.altitudesByRotation(vectors, moment, laPalma) - exact).max() < 0.4 / 60.0
        zenith = timingUtils.zenithDirection(moment, laPalma)
        assert abs(timingUtils.altitudesByRotation(zenith[None, :], moment, laPalma)[0] - 90.0) < 1e-4


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_"):
            function()
            print("ok", name)
