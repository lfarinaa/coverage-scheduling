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
    _, _, result = tl.compareOrderings(probability, 3.0, 10, slewRate=1.0, settleTime=5.0, exposure=60.0, candidateNside=16)
    totals = [cumulative[-1] for _, _, cumulative in result.values()]
    assert np.allclose(totals, totals[0])
    assert result["TSP (2-opt + Or-opt)"][1][-1] <= result["greedy (tilepy)"][1][-1] + 1e-9


if __name__ == "__main__":
    for name, function in list(globals().items()):
        if name.startswith("test_"):
            function()
            print("ok", name)
