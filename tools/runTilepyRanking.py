"""Runs tilepy's own ordering functions (Ranking_Space and Ranking_Space_AI, tilepy/include/RankingObservationTimes.py) on a pointing file and compares
the result with v0's re-implementations (tilingUtils.tilepyRankingOrder and tilepyClusterOrder), tile by tile.

The pointing file is made from v0's greedy tiles in tilepy's format (RA[deg] DEC[deg] PGW). tilepy only calls these functions for space observatories whose
orbit it can propagate (Swift, HST...), and that path needs a live orbit and Earth-occultation visibility; calling the two functions directly runs the
same tilepy code on the same input without that machinery. Needs the separate environment (.venv). From the repository root:
    .venv/bin/python tools/runTilepyRanking.py banana 0.5 40 0.9 0.2
Arguments: map kind, tile radius (deg), number of tiles, alphaR, betaR.
"""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
import skymapUtils as su
import tilingUtils as tl
import tspUtils as tsp
import plotUtils as pu

from tilepy.include.RankingObservationTimes import Ranking_Space, Ranking_Space_AI

kind, radius, count, alphaR, betaR = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
probability = su.exampleSkymap(kind, nside=128)
centers, added = tl.greedyTiles(probability, radius, count, candidateNside=64)
longitude, latitude = pu.toLonLat(centers)
outDir = root / "output" / f"tilepyRanking_{kind}_{radius}_{count}_{alphaR}_{betaR}"
outDir.mkdir(parents=True, exist_ok=True)
pointingFile = outDir / "SuggestedPointings.txt"
pd.DataFrame({"ObsName": "X", "RA[deg]": longitude, "DEC[deg]": latitude, "PGW": added}).to_csv(pointingFile, sep=" ", index=False)

obspar = SimpleNamespace(doPlot=False, HRnside=512)
Ranking_Space(str(outDir), str(pointingFile), obspar, alphaR, betaR, None)
Ranking_Space_AI(str(outDir), str(pointingFile), obspar, None)
theirRanking = pd.read_csv(outDir / "RankingObservations_Space.txt", sep="\t")
theirClusters = pd.read_csv(outDir / "RankingObservations_AI_Space.txt", sep="\t")


def indicesOf(table):
    """Position of each ranked tile in v0's list, found from its coordinates."""
    return np.array([int(np.argmin(np.hypot(longitude - ra, latitude - dec))) for ra, dec in zip(table["RA[deg]"], table["DEC[deg]"])])


ours = tl.tilepyRankingOrder(centers, added, alphaR, betaR)
fromFile = pd.read_csv(pointingFile, sep=" ")   # tilepy reads the coordinates back from the text file; v0 does the same so that rounding cannot change the clusters
oursClusters = tl.tilepyClusterOrderFromCoordinates(fromFile["RA[deg]"].values, fromFile["DEC[deg]"].values, fromFile["PGW"].values)
print(f"Ranking_Space    identical order: {np.array_equal(indicesOf(theirRanking), ours)}")
print(f"Ranking_Space_AI identical order: {np.array_equal(indicesOf(theirClusters), oursClusters)}")
slew = tl.Telescope(radius, 60.0, 1.0, 0.1).slew(tl.separationMatrix(centers))
for name, order in (("probability order", np.arange(len(centers))), ("tilepy Ranking_Space", indicesOf(theirRanking)), ("tilepy Ranking_Space_AI", indicesOf(theirClusters)),
                    ("v0 TSP", tsp.solve(slew, 100))):
    print(f"{name:26s} slew time {tsp.pathLength(slew, order):8.1f} s")
