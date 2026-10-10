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
import healpy as hp
import numpy as np

import tspUtils


def candidateCenters(nside):
    """Unit vectors of all pixel centres of a HEALPix grid: the candidate tile centres."""
    return np.stack(hp.pix2vec(nside, np.arange(hp.nside2npix(nside))), axis=1)


def discPixels(nside, vector, radius):
    return hp.query_disc(nside, vector, np.radians(radius))


def greedyTiles(probability, fieldOfViewRadius, count, candidateNside=32, minimumProbability=0.0):
    """tilepy-like greedy selection. Returns the centres (unit vectors) in selection order and the probability each one added.

    probability lives on its own HEALPix grid. The candidates are the pixels of candidateNside whose disc holds probability.
    """
    nside = hp.npix2nside(probability.size)
    remaining = probability.copy()
    centers = candidateCenters(candidateNside)
    discs = [discPixels(nside, vector, fieldOfViewRadius) for vector in centers]
    # Restrict to candidates that can matter: those whose disc holds at least some probability at the start.
    value = np.array([remaining[d].sum() for d in discs])
    alive = np.where(value > minimumProbability)[0]
    chosen, added = [], []
    for _ in range(count):
        gains = np.array([remaining[discs[i]].sum() for i in alive])
        if gains.size == 0 or gains.max() <= minimumProbability:
            break
        best = alive[int(np.argmax(gains))]
        chosen.append(centers[best])
        added.append(float(remaining[discs[best]].sum()))
        remaining[discs[best]] = 0.0
    return np.array(chosen), np.array(added)


def separationMatrix(centers):
    """Great-circle separations in degrees between all pairs of unit vectors."""
    return np.degrees(np.arccos(np.clip(centers @ centers.T, -1.0, 1.0)))


def slewTime(separation, slewRate, settleTime):
    """Time to move by a given separation: settle time plus constant rate (no acceleration phase). Zero for no move.

    Placeholders to be replaced per mission: slewRate in deg/s and settleTime in s.
    """
    return np.where(separation > 0.0, settleTime + separation / slewRate, 0.0)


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


def cumulativeCoverage(added, order, slewMatrix, exposure):
    """Time at the end of each exposure and the probability covered so far, for tiles visited in the given order.

    added[i] is the probability tile i adds when the tiles are taken in the greedy order, so it is only exact for that selection
    (overlaps are handled by the greedy order). For another order of the same set the overlap is attributed by the new order, see coverageInOrder.
    """
    times = np.cumsum([exposure + (slewMatrix[order[i - 1], order[i]] if i else 0.0) for i in range(len(order))])
    return times, np.cumsum(added[order])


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


def compareOrderings(probability, fieldOfViewRadius, count, slewRate, settleTime, exposure, candidateNside=32):
    """Same tile set, four visiting orders. Returns a dictionary of name -> (order, times, cumulative probability)."""
    centers, _ = greedyTiles(probability, fieldOfViewRadius, count, candidateNside)
    separation = separationMatrix(centers)
    slew = slewTime(separation, slewRate, settleTime)
    # The telescope starts at the most probable tile (the first greedy one, index 0), as the goal statement suggests.
    orders = {"greedy (tilepy)": np.arange(len(centers)),
              "nearest neighbour": tspUtils.nearestNeighbour(slew),
              "TSP (2-opt + Or-opt)": tspUtils.solve(slew)}
    snake = snakeOrder(centers, 1.5 * fieldOfViewRadius)
    orders["snake raster"] = snake
    result = {}
    for name, order in orders.items():
        added = coverageInOrder(probability, centers, fieldOfViewRadius, order)
        times = np.cumsum([exposure + (slew[order[i - 1], order[i]] if i else 0.0) for i in range(len(order))])
        result[name] = (order, times, np.cumsum(added))
    return centers, slew, result
