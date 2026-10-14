"""Regression tests for v0. Run with: python -m pytest tests  (or python tests/test_v0.py)."""
import pathlib
import sys

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "v0"))
import skymapUtils as su
import tilingUtils as tl
import tspUtils as tsp


def test_skymapAreaAndNormalisation():
    for kind, area in (("compact", 50.0), ("banana", 1000.0), ("ring", 5000.0)):
        probability = su.exampleSkymap(kind, nside=128)
        assert abs(probability.sum() - 1.0) < 1e-12
        assert abs(su.credibleArea(probability) / area - 1.0) < 0.02


def test_tspHeuristicAgainstExact():
    rng = np.random.default_rng(1)
    for _ in range(20):
        points = rng.random((10, 2))
        distance = np.linalg.norm(points[:, None] - points[None], axis=2)
        assert tsp.pathLength(distance, tsp.solve(distance)) <= 1.05 * tsp.pathLength(distance, tsp.exact(distance))


def test_tspKeepsStartAndVisitsAll():
    distance = np.linalg.norm(np.random.default_rng(2).random((30, 2))[:, None] - np.random.default_rng(2).random((30, 2))[None], axis=2)
    order = tsp.solve(distance)
    assert order[0] == 0 and sorted(order) == list(range(30))


def test_orderingsCoverTheSameProbability():
    probability = su.exampleSkymap("banana", nside=64)
    telescope = tl.Telescope(3.0, 60.0, 1.0, 0.1)
    centers, _ = tl.greedyTiles(probability, 3.0, 10, candidateNside=16)
    result = tl.orderingsOfASet(probability, centers, telescope)
    totals = [added.sum() for _, _, added in result.values()]
    assert np.allclose(totals, totals[0])
    assert result["TSP"][1][-1] <= result["greedy order (tilepy)"][1][-1] + 1e-9


def test_slewTimeIsZeroWithoutMoveAndMonotonic():
    separations = np.array([0.0, 0.1, 1.0, 10.0])
    times = tl.slewTime(separations, 1.0, 0.1)
    assert times[0] == 0.0 and np.all(np.diff(times) > 0)


def test_budgetPlansRespectTheBudgetAndAwareIsNotWorse():
    probability = su.exampleSkymap("banana", nside=64)
    telescope = tl.Telescope(1.0, 60.0, 1.0, 0.1)
    budget = 1800.0
    tilepy = tl.tilepyPlan(probability, telescope, budget, candidateNside=32)
    aware = tl.slewAwarePlan(probability, telescope, budget, candidateNside=32)
    assert tilepy[1][-1] <= budget and aware[1][-1] <= budget
    assert aware[2].sum() >= tilepy[2].sum()


def test_figureOfMeritBudgetAndWeight():
    times, added = np.array([10.0, 20.0, 30.0]), np.array([0.1, 0.2, 0.3])
    assert abs(tl.figureOfMerit(times, added, 25.0) - 0.3) < 1e-12
    assert abs(tl.figureOfMerit(times, added, 25.0, lambda t: 0.5 + 0 * t) - 0.15) < 1e-12


def test_iteratedSearchNearExact():
    rng = np.random.default_rng(3)
    for _ in range(10):
        points = rng.random((13, 2))
        distance = np.linalg.norm(points[:, None] - points[None], axis=2)
        assert tsp.pathLength(distance, tsp.solve(distance, 100)) <= 1.02 * tsp.pathLength(distance, tsp.exact(distance))


def test_tilepyRankingOrders():
    probability = su.exampleSkymap("banana", nside=64)
    centers, added = tl.greedyTiles(probability, 2.0, 12, candidateNside=16)
    assert list(tl.tilepyRankingOrder(centers, added, 0.0, 0.0)) == list(np.argsort(-added, kind="stable"))
    for order in (tl.tilepyRankingOrder(centers, added, 1.0, 0.5), tl.tilepyClusterOrder(centers, added)):
        assert sorted(order) == list(range(len(centers)))


def test_latencyOrdering():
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


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_"):
            function()
            print("ok", name)
