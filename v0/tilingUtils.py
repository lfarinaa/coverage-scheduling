"""Tile selection, slew model and tour ordering for a pointed telescope with a circular field of view.

Baseline (tilepy, 2D mode, no galaxy catalogue; see tilepy/include/TilingDetermination.py PGWinFoV and PointingTools.py
ComputeProbability2D): for every observation slot, centre a disc of the field of view on each candidate pixel, sum the probability
not yet covered, take the best pixel, mark its disc as covered. That is a greedy maximum-coverage selection, and the observation
order is the selection order. It ignores how far the telescope has to move between two tiles, because for a ground telescope the
slots are set by the night and the slew is small against them. For a space telescope with a small field of view the slews matter.

Here the same greedy selection gives the tile set (so the comparison is fair), and the orderings of that set are compared:
selection order (tilepy), nearest neighbour, the 2-opt + Or-opt tour of tspUtils, and a snake (boustrophedon) raster scan.

Units: angles in degrees, times in s, probabilities per pixel summing to 1. Naming: camelCase everywhere, no unit suffixes.
"""
from dataclasses import dataclass

import healpy as hp
import numpy as np

import tspUtils


def candidateCenters(nside):
    """Unit vectors of all pixel centres of a HEALPix grid: the candidate tile centres."""
    return np.stack(hp.pix2vec(nside, np.arange(hp.nside2npix(nside))), axis=1)


def discPixels(nside, vector, radius):
    return hp.query_disc(nside, vector, np.radians(radius))


class TileProblem:
    """Candidate tiles of one sky map: the unit vectors of the centres, the map pixels each disc covers, and the probability still uncovered.

    The candidates are the pixels of candidateNside whose disc holds at least minimumProbability. Gains are kept up to date only for the
    candidates whose disc overlaps the one just taken, so a selection step costs a few discs, not the whole grid.
    """

    def __init__(self, probability, fieldOfViewRadius, candidateNside=32, minimumProbability=0.0):
        self.nside = hp.npix2nside(probability.size)
        self.fieldOfViewRadius = fieldOfViewRadius
        self.remaining = probability.copy()
        centers = candidateCenters(candidateNside)
        discs = [discPixels(self.nside, vector, fieldOfViewRadius) for vector in centers]
        gains = np.array([probability[d].sum() for d in discs])
        alive = np.where(gains > minimumProbability)[0]
        self.centers = centers[alive]
        self.discs = [discs[i] for i in alive]
        self.gains = gains[alive]
        self.overlapCosine = np.cos(np.radians(min(2.0 * fieldOfViewRadius, 180.0)))

    def take(self, index):
        """Mark tile index as observed. Returns the probability it added."""
        added = float(self.remaining[self.discs[index]].sum())
        self.remaining[self.discs[index]] = 0.0
        touched = np.where(self.centers @ self.centers[index] > self.overlapCosine)[0]
        for other in touched:
            self.gains[other] = self.remaining[self.discs[other]].sum()
        return added


def greedyTiles(probability, fieldOfViewRadius, count, candidateNside=32, minimumProbability=0.0):
    """tilepy-like greedy selection. Returns the centres (unit vectors) in selection order and the probability each one added.

    probability lives on its own HEALPix grid. The candidates are the pixels of candidateNside whose disc holds probability.
    """
    problem = TileProblem(probability, fieldOfViewRadius, candidateNside, minimumProbability)
    chosen, added = [], []
    for _ in range(count):
        if problem.gains.size == 0 or problem.gains.max() <= minimumProbability:
            break
        best = int(np.argmax(problem.gains))
        chosen.append(problem.centers[best])
        added.append(problem.take(best))
    return np.array(chosen), np.array(added)


def separationMatrix(centers):
    """Great-circle separations in degrees between all pairs of unit vectors."""
    return np.degrees(np.arccos(np.clip(centers @ centers.T, -1.0, 1.0)))


def slewTime(separation, maxRate, acceleration):
    """Time to move by a given separation in degrees: zero for no move, else a trapezoid in speed (accelerate at acceleration, cruise at
    maxRate, brake). Both values are mission-dependent placeholders (deg/s, deg/s^2); see PARAMETERS.md."""
    separation = np.asarray(separation, dtype=float)
    rampDistance = maxRate**2 / acceleration
    moving = np.where(separation >= rampDistance, separation / maxRate + maxRate / acceleration,
                      2.0 * np.sqrt(separation / acceleration))
    return np.where(separation > 0.0, moving, 0.0)


def snakeOrder(centers, bandHeight):
    """Boustrophedon raster: bands of constant declination (bandHeight in degrees), alternating direction in right ascension.
    Starts at the band with the highest declination, like a plain raster."""
    declination = np.degrees(np.arcsin(centers[:, 2]))
    rightAscension = np.degrees(np.arctan2(centers[:, 1], centers[:, 0])) % 360.0
    band = np.floor((declination.max() - declination) / bandHeight).astype(int)
    order = []
    for index in np.unique(band):
        members = np.where(band == index)[0]
        members = members[np.argsort(rightAscension[members])]
        order.extend(members if index % 2 == 0 else members[::-1])
    return np.array(order)


@dataclass
class Telescope:
    """Pointing model of one instrument. All values are placeholders until the mission papers are read (PARAMETERS.md)."""
    fieldOfViewRadius: float      # deg. Radius of the circular tile (tilepy's FOV).
    exposure: float               # s per tile.
    maxRate: float                # deg/s, cruise speed of a slew.
    acceleration: float           # deg/s^2.

    def slew(self, separation):
        return slewTime(separation, self.maxRate, self.acceleration)


def coverageInOrder(probability, centers, fieldOfViewRadius, order):
    """Probability each tile adds when visited in the given order (exact, overlaps charged to the later tile)."""
    nside = hp.npix2nside(probability.size)
    remaining = probability.copy()
    added = []
    for index in order:
        pixels = discPixels(nside, centers[index], fieldOfViewRadius)
        added.append(float(remaining[pixels].sum()))
        remaining[pixels] = 0.0
    return np.array(added)


def timeline(slewMatrix, order, exposure):
    """Time at the end of each exposure when the tiles are visited in the given order, starting at the first tile at time 0 + exposure."""
    return np.cumsum([exposure + (slewMatrix[order[i - 1], order[i]] if i else 0.0) for i in range(len(order))])


def figureOfMerit(times, added, budget, timeWeight=None):
    """Probability covered by the end of the time budget. The default is the plain covered probability.

    timeWeight, if given, is a function of the time at the end of each exposure that returns a weight between 0 and 1, so that
    probability gathered later counts less (for example the fading of a transient: lambda t: np.exp(-t / decayTime)).
    This is the hook for other figures of merit: they all start from the same (times, added) pair.
    """
    keep = times <= budget
    weights = np.ones(keep.sum()) if timeWeight is None else timeWeight(times[keep])
    return float(np.sum(added[keep] * weights))


def tilepyRankingOrder(centers, probabilities, alpha, beta):
    """tilepy's own reordering for space observatories (Ranking_Space in tilepy/include/RankingObservationTimes.py, 3.0.8, used when doRank is set).

    Start at the tile with the highest probability, then repeatedly take the remaining tile with the lowest score alpha * d / max(d) - beta * p / max(p), where d is the
    distance to the last ranked tile, flat in (RA, Dec) degrees with RA wrapped and without the cos(dec) factor, and the maxima are taken over the remaining tiles.
    alpha = beta = 0 (the configuration default) keeps the probability order. Only the order changes: the tiles stay those of the greedy selection.
    """
    longitude = np.degrees(np.arctan2(centers[:, 1], centers[:, 0])) % 360.0
    latitude = np.degrees(np.arcsin(np.clip(centers[:, 2], -1.0, 1.0)))
    remaining = list(np.argsort(-probabilities, kind="stable"))
    ranked = [remaining.pop(0)]
    while remaining:
        last = ranked[-1]
        deltaLongitude = np.abs(longitude[remaining] - longitude[last])
        distance = np.hypot(np.minimum(deltaLongitude, 360.0 - deltaLongitude), np.abs(latitude[remaining] - latitude[last]))
        score = alpha * distance / max(distance.max(), 1e-300) - beta * probabilities[remaining] / max(probabilities[remaining].max(), 1e-300)
        ranked.append(remaining.pop(int(np.argmin(score))))
    return np.array(ranked)


def tilepyClusterOrderFromCoordinates(longitude, latitude, probabilities, distanceThreshold=1.0):
    """tilepy's clustering order (Ranking_Space_AI): agglomerative clustering (scikit-learn defaults, Ward linkage) of the (RA, Dec) in degrees with a distance
    threshold of 1.0, then the clusters in the order of their labels and, inside each cluster, the tiles by decreasing probability.
    The labels have no meaning in space, so the order of the clusters is arbitrary, and the start is not the most probable tile.
    Pointings on a regular grid have equal distances, so the merge order depends on rounding at the 1e-15 level: the same tiles read back from a text file can be
    labelled differently from the same tiles in memory."""
    from sklearn.cluster import AgglomerativeClustering
    labels = AgglomerativeClustering(n_clusters=None, distance_threshold=distanceThreshold).fit_predict(np.stack([longitude, latitude], axis=1))
    order = []
    for label in sorted(set(labels)):
        members = np.where(labels == label)[0]
        order.extend(members[np.argsort(-probabilities[members], kind="stable")])
    return np.array(order)


def tilepyClusterOrder(centers, probabilities, distanceThreshold=1.0):
    """tilepyClusterOrderFromCoordinates for unit vectors."""
    longitude = np.degrees(np.arctan2(centers[:, 1], centers[:, 0])) % 360.0
    latitude = np.degrees(np.arcsin(np.clip(centers[:, 2], -1.0, 1.0)))
    return tilepyClusterOrderFromCoordinates(longitude, latitude, probabilities, distanceThreshold)


def orderingsOfASet(probability, centers, telescope, solverIterations=100):
    """Same tile set (the first one is the start), four visiting orders. Returns name -> (order, times, added)."""
    slew = telescope.slew(separationMatrix(centers))
    orders = {"greedy order (tilepy)": np.arange(len(centers)),
              "nearest neighbour": tspUtils.nearestNeighbour(slew),
              "TSP": tspUtils.solve(slew, solverIterations),
              "snake raster": snakeOrder(centers, 1.5 * telescope.fieldOfViewRadius)}
    result = {}
    for name, order in orders.items():
        result[name] = (order, timeline(slew, order, telescope.exposure),
                        coverageInOrder(probability, centers, telescope.fieldOfViewRadius, order))
    return result


def tilepyPlan(probability, telescope, budget, candidateNside=32):
    """tilepy's selection run for as long as the time budget allows: greedy order, each tile paid with its slew from the previous one."""
    problem = TileProblem(probability, telescope.fieldOfViewRadius, candidateNside)
    chosen, elapsed = [], 0.0
    while problem.gains.size and problem.gains.max() > 0.0:
        best = int(np.argmax(problem.gains))
        cost = telescope.exposure
        if chosen:
            cost += telescope.slew(np.degrees(np.arccos(np.clip(problem.centers[best] @ chosen[-1], -1.0, 1.0))))
        if elapsed + cost > budget:
            break
        elapsed += cost
        chosen.append(problem.centers[best])
        problem.take(best)
    centers = np.array(chosen)
    order = np.arange(len(centers))
    slew = telescope.slew(separationMatrix(centers))
    return centers, timeline(slew, order, telescope.exposure), coverageInOrder(probability, centers, telescope.fieldOfViewRadius, order)


def slewAwarePlan(probability, telescope, budget, candidateNside=32, solverIterations=100, passes=4):
    """Selection that pays for the slews: take the tile with the best gain per second from where the telescope stands, until the budget
    is spent, then reorder the set as a TSP path (which frees time) and keep filling. Starts at the most probable tile."""
    problem = TileProblem(probability, telescope.fieldOfViewRadius, candidateNside)
    first = int(np.argmax(problem.gains))
    chosen = [problem.centers[first]]
    problem.take(first)
    elapsed = telescope.exposure
    for _ in range(passes):
        current = chosen[-1]
        while True:
            costs = telescope.exposure + telescope.slew(np.degrees(np.arccos(np.clip(problem.centers @ current, -1.0, 1.0))))
            ratio = np.where((elapsed + costs <= budget) & (problem.gains > 0.0), problem.gains / costs, 0.0)
            best = int(np.argmax(ratio))
            if ratio[best] <= 0.0:
                break
            elapsed += costs[best]
            chosen.append(problem.centers[best])
            current = problem.centers[best]
            problem.take(best)
        centers = np.array(chosen)
        slew = telescope.slew(separationMatrix(centers))
        order = tspUtils.solve(slew, solverIterations)
        newElapsed = timeline(slew, order, telescope.exposure)[-1]
        chosen = [centers[i] for i in order]
        if newElapsed >= elapsed - 1e-9:
            break
        elapsed = newElapsed
    centers = np.array(chosen)
    slew = telescope.slew(separationMatrix(centers))
    order = np.arange(len(centers))
    return centers, timeline(slew, order, telescope.exposure), coverageInOrder(probability, centers, telescope.fieldOfViewRadius, order)
