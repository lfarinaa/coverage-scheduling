"""Tile selection, slew model, visiting orders and time-budgeted plans for a pointed telescope with a circular or square field of view.

Baseline (tilepy 3.0.8, 2D mode, no galaxy catalogue; tilepy/include/TilingDetermination.py PGWinFoV and PointingTools.py ComputeProbability2D
[seglararroyo2024tilepy]): for every observation slot, centre a disc of the field of view on each candidate pixel, sum the probability not yet covered,
take the best pixel and mark its disc as covered. That is a greedy maximum-coverage selection, and the observation order is the selection order. It ignores
how far the telescope moves between two tiles: for a ground telescope the slots are set by the night and the slew is small against them. For a space
telescope with a small field of view the slews matter.

This module has:
- the greedy selection (greedyTiles, and tilepyPlan with the slews paid inside a time budget);
- the slew model (slewTime, Telescope) and the visiting orders of a fixed tile set (nearest neighbour, the tour of tspUtils, a snake raster, tilepy's own
  reorderings for space observatories);
- the plans that know about slews (slewAwarePlan) and the raster scan of the Athena papers (rasterPlan);
- the figure of merit, covered probability inside a time budget.

Units: angles in degrees, times in s, probabilities per pixel summing to 1. Naming: camelCase everywhere, no unit suffixes.
"""
from dataclasses import dataclass

import healpy as hp
import numpy as np

import tspUtils


def candidateCenters(nside):
    """Unit vectors, shape (12 nside², 3), of all pixel centres of a HEALPix grid of resolution nside: the candidate tile centres."""
    return np.stack(hp.pix2vec(nside, np.arange(hp.nside2npix(nside))), axis=1)


def discPixels(nside, vector, radius, square=False):
    """Pixels of the map grid (resolution nside) covered by one tile centred on the unit vector `vector`.

    With square=False the tile is a disc of angular radius `radius` (deg). With square=True it is a square of half side `radius` (deg) with its sides along
    right ascension and declination: a pixel at unit vector u is kept when |u · ê| ≤ sin(radius) and |u · n̂| ≤ sin(radius), where ê and n̂ are the east and
    north unit vectors of the tangent plane at the centre. That flat approximation is good for tiles of a degree or less.
    Output: array of pixel indices (RING ordering).
    """
    if not square:
        return hp.query_disc(nside, vector, np.radians(radius))
    pixels = hp.query_disc(nside, vector, np.radians(radius) * np.sqrt(2.0) * 1.0001)   # the circumscribed disc, 0.01% wider against rounding
    east = np.cross([0.0, 0.0, 1.0], vector)
    if np.linalg.norm(east) < 1e-12:
        east = np.array([1.0, 0.0, 0.0])
    east /= np.linalg.norm(east)
    north = np.cross(vector, east)
    points = np.stack(hp.pix2vec(nside, pixels), axis=1)
    half = np.sin(np.radians(radius))
    keep = (np.abs(points @ east) <= half) & (np.abs(points @ north) <= half)
    return pixels[keep]


class TileProblem:
    """Candidate tiles of one sky map: the unit vectors of their centres, the map pixels each tile covers, and the probability still uncovered.

    The candidates are the pixels of a coarser grid (candidateNside) that hold probability (more than 1e-9 of the densest one) or touch one that does
    (one ring of neighbours), and whose tile holds more than minimumProbability. The gain of a candidate is the uncovered probability inside its tile.
    After a tile is taken, gains are recomputed only for the candidates whose tile can overlap it (centres closer than twice the tile's circumscribed
    radius), so a selection step costs a few tiles, not the whole grid.

    Attributes: nside (map grid), fieldOfViewRadius (deg), square (tile shape), remaining (uncovered probability per pixel), centers (unit vectors),
    discs (pixel indices per candidate), gains (uncovered probability per candidate), overlapCosine (cosine of the overlap distance).
    """

    def __init__(self, probability, fieldOfViewRadius, candidateNside=32, minimumProbability=0.0, square=False):
        """Build the candidates for a map (probability per pixel), a tile radius or half side in degrees, the candidate grid resolution, the minimum tile
        probability, and the tile shape (see discPixels)."""
        self.nside = hp.npix2nside(probability.size)
        self.fieldOfViewRadius = fieldOfViewRadius
        self.square = square
        self.remaining = probability.copy()
        reduced = hp.ud_grade(probability, candidateNside, power=-2)
        seeds = np.where(reduced > 1e-9 * reduced.max())[0]         # 1e-9 of the peak: below it a tile adds nothing visible (Placeholder threshold)
        neighbours = hp.get_all_neighbours(candidateNside, seeds).ravel()
        indices = np.unique(np.concatenate([seeds, neighbours[neighbours >= 0]]))
        centers = np.stack(hp.pix2vec(candidateNside, indices), axis=1)
        discs = [discPixels(self.nside, vector, fieldOfViewRadius, square) for vector in centers]
        gains = np.array([probability[d].sum() for d in discs])
        alive = np.where(gains > minimumProbability)[0]
        self.centers = centers[alive]
        self.discs = [discs[i] for i in alive]
        self.gains = gains[alive]
        # Two tiles can overlap when their centres are closer than twice the circumscribed radius (sqrt(2) times the half side for a square).
        self.overlapCosine = np.cos(np.radians(min(2.0 * np.sqrt(2.0 if square else 1.0) * fieldOfViewRadius, 180.0)))

    def take(self, index):
        """Mark candidate `index` as observed: its pixels become covered and the gains of the candidates that overlap it are updated.
        Returns the probability it added (a number between 0 and 1)."""
        added = float(self.remaining[self.discs[index]].sum())
        self.remaining[self.discs[index]] = 0.0
        touched = np.where(self.centers @ self.centers[index] > self.overlapCosine)[0]
        for other in touched:
            self.gains[other] = self.remaining[self.discs[other]].sum()
        return added


def greedyTiles(probability, fieldOfViewRadius, count, candidateNside=32, minimumProbability=0.0, square=False):
    """tilepy-like greedy maximum-coverage selection of up to `count` tiles, with no time and no visibility constraint.

    At each step the candidate with the largest uncovered probability is taken: i* = arg max_i g_i, where g_i is the uncovered probability inside
    tile i and arg max returns the index that maximises its argument. The selection stops early when no candidate adds more than minimumProbability.
    Greedy selection is within a factor 1 - 1/e (about 0.63) of the best set of the same size [nemhauser1978].

    Inputs: the map (probability per pixel), the tile radius or half side in degrees, the number of tiles, the candidate grid resolution, the minimum gain
    and the tile shape. Outputs: the centres (unit vectors, shape (n, 3)) in selection order, and the probability each one added.
    """
    problem = TileProblem(probability, fieldOfViewRadius, candidateNside, minimumProbability, square)
    chosen, added = [], []
    for _ in range(count):
        if problem.gains.size == 0 or problem.gains.max() <= minimumProbability:
            break
        best = int(np.argmax(problem.gains))
        chosen.append(problem.centers[best])
        added.append(problem.take(best))
    return np.array(chosen), np.array(added)


def separationMatrix(centers):
    """Great-circle separations in degrees between all pairs of unit vectors, arccos(u_i · u_j), shape (n, n)."""
    return np.degrees(np.arccos(np.clip(centers @ centers.T, -1.0, 1.0)))


def slewTime(separation, maxRate, acceleration):
    """Time in seconds to slew by an angle, for a trapezoidal speed profile (accelerate, cruise, brake).

    The slew time is modelled as
        t(d) = d / ω + ω / a            when d ≥ ω² / a (the telescope reaches its cruise speed),
        t(d) = 2 √(d / a)               when d < ω² / a (it accelerates half way and brakes the other half),
        t(0) = 0,
    where
    - d is the separation in degrees;
    - ω is maxRate, the cruise angular speed in deg/s;
    - a is acceleration, the angular acceleration and deceleration in deg/s².
    No settling time is added after the move: no source gives one for a raster step (PARAMETERS.md). Both values are mission-dependent placeholders.
    """
    separation = np.asarray(separation, dtype=float)
    rampDistance = maxRate**2 / acceleration
    moving = np.where(separation >= rampDistance, separation / maxRate + maxRate / acceleration,
                      2.0 * np.sqrt(separation / acceleration))
    return np.where(separation > 0.0, moving, 0.0)


def snakeOrder(centers, bandHeight):
    """Boustrophedon (snake) raster order of a set of tile centres (unit vectors).

    The tiles are grouped in bands of declination of height bandHeight (deg), counted down from the highest declination; inside each band they are sorted by
    right ascension, the direction alternating from one band to the next. Starts at the band with the highest declination, like a plain raster.
    Output: array of tile indices in visiting order.
    """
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
    """Pointing model of one instrument: tile size and shape, exposure per tile and the slew profile. Values come from PARAMETERS.md or are placeholders.

    Attributes: fieldOfViewRadius (deg, radius of a circular tile as tilepy's FOV, or half side of a square one), exposure (s per tile), maxRate (deg/s, cruise
    speed of a slew), acceleration (deg/s²), square (True: square tile with sides along RA and Dec, as the Athena Wide Field Imager).
    """
    fieldOfViewRadius: float      # deg. Radius of the circular tile (tilepy's FOV), or the half side of a square tile.
    exposure: float               # s per tile.
    maxRate: float                # deg/s, cruise speed of a slew.
    acceleration: float           # deg/s^2.
    square: bool = False          # True: square tile with sides along RA and Dec (the Athena WFI), half side fieldOfViewRadius.

    def slew(self, separation):
        """Slew time in seconds for a separation (deg, scalar or array): slewTime with this telescope's maxRate and acceleration."""
        return slewTime(separation, self.maxRate, self.acceleration)


def coverageInOrder(probability, centers, fieldOfViewRadius, order, square=False):
    """Probability each tile adds when the tiles are visited in the given order: the probability inside the tile not covered by an earlier tile,
    so overlaps are charged to the later tile and the sum is the probability of the union. Output: one number per visited tile, in visiting order."""
    nside = hp.npix2nside(probability.size)
    remaining = probability.copy()
    added = []
    for index in order:
        pixels = discPixels(nside, centers[index], fieldOfViewRadius, square)
        added.append(float(remaining[pixels].sum()))
        remaining[pixels] = 0.0
    return np.array(added)


def timeline(slewMatrix, order, exposure):
    """Time in seconds at the end of each exposure, for tiles visited in the given order starting on the first tile at time 0.

    The end of the k-th exposure is modelled as T_k = Σ_{m ≤ k} (τ + s_{m-1, m}), where
    - τ is the exposure per tile in s;
    - s_{m-1, m} is the slew time in s from the (m-1)-th to the m-th visited tile, from slewMatrix (s_{-1, 0} is 0: the plan starts on its first tile).
    """
    return np.cumsum([exposure + (slewMatrix[order[i - 1], order[i]] if i else 0.0) for i in range(len(order))])


def figureOfMerit(times, added, budget, timeWeight=None):
    """Figure of merit of a plan: the probability covered by the end of a time budget, optionally weighted by when it is covered.

    The figure of merit is modelled as F = Σ_k [T_k ≤ B] · w(T_k) · ΔP_k, where
    - T_k is the time at the end of the k-th exposure in s (from timeline);
    - B is the time budget in s;
    - [T_k ≤ B] is the indicator function, 1 when the condition holds and 0 otherwise;
    - ΔP_k is the probability the k-th tile adds (from coverageInOrder);
    - w(t) is timeWeight, a dimensionless weight between 0 and 1 of the time t in s (for example the fading of a transient, w(t) = exp(-t / t_decay));
      without it w is 1 and F is the plain covered probability.
    Other figures of merit start from the same (times, added) pair.
    """
    keep = times <= budget
    weights = np.ones(keep.sum()) if timeWeight is None else timeWeight(times[keep])
    return float(np.sum(added[keep] * weights))


def tilepyRankingOrder(centers, probabilities, alpha, beta):
    """tilepy's own reordering for space observatories (Ranking_Space in tilepy/include/RankingObservationTimes.py, 3.0.8, used when doRank is set).

    Start at the tile with the highest probability, then repeatedly take the remaining tile j that minimises the score
        S_j = α d_j / max_r d_r - β p_j / max_r p_r,
    where
    - d_j is the distance in degrees from the last ranked tile to tile j, flat in (RA, Dec) with RA wrapped and without the cos(Dec) factor, as in tilepy;
    - p_j is the probability of tile j;
    - the maxima run over the remaining tiles r at that step;
    - α and β are tilepy's dimensionless weights alphaR and betaR. α = β = 0 (the configuration default) keeps the probability order.
    Only the order changes: the tiles stay those of the greedy selection. Output: array of tile indices in visiting order.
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
    """tilepy's clustering order (Ranking_Space_AI in tilepy 3.0.8), from coordinates in degrees.

    Agglomerative clustering (scikit-learn defaults, Ward linkage) of the (RA, Dec) points with a distance threshold of 1.0 (tilepy's hard-coded value), then the
    clusters in the order of their labels and, inside each cluster, the tiles by decreasing probability. The labels have no meaning on the sky, so the order of
    the clusters is arbitrary and the start is not always the most probable tile. Pointings on a regular grid have equal distances, so the merge order depends on
    rounding at the 1e-15 level: the same tiles read back from a text file can be labelled differently from the same tiles in memory.
    Output: array of tile indices in visiting order.
    """
    from sklearn.cluster import AgglomerativeClustering
    labels = AgglomerativeClustering(n_clusters=None, distance_threshold=distanceThreshold).fit_predict(np.stack([longitude, latitude], axis=1))
    order = []
    for label in sorted(set(labels)):
        members = np.where(labels == label)[0]
        order.extend(members[np.argsort(-probabilities[members], kind="stable")])
    return np.array(order)


def tilepyClusterOrder(centers, probabilities, distanceThreshold=1.0):
    """tilepyClusterOrderFromCoordinates for tile centres given as unit vectors."""
    longitude = np.degrees(np.arctan2(centers[:, 1], centers[:, 0])) % 360.0
    latitude = np.degrees(np.arcsin(np.clip(centers[:, 2], -1.0, 1.0)))
    return tilepyClusterOrderFromCoordinates(longitude, latitude, probabilities, distanceThreshold)


def orderingsOfASet(probability, centers, telescope, solverIterations=100):
    """Four visiting orders of the same tile set, all starting on the first tile: selection order (tilepy), nearest neighbour, the shortest open path
    (tspUtils.solve with solverIterations iterations) and a snake raster with bands 1.5 tile radii high.

    Output: dictionary name -> (order, time at the end of each exposure in s, probability added by each tile).
    """
    slew = telescope.slew(separationMatrix(centers))
    orders = {"greedy order (tilepy)": np.arange(len(centers)),
              "nearest neighbour": tspUtils.nearestNeighbour(slew),
              "TSP": tspUtils.solve(slew, solverIterations),
              "snake raster": snakeOrder(centers, 1.5 * telescope.fieldOfViewRadius)}   # 1.5 radii: one band per row of touching discs (Placeholder)
    result = {}
    for name, order in orders.items():
        result[name] = (order, timeline(slew, order, telescope.exposure),
                        coverageInOrder(probability, centers, telescope.fieldOfViewRadius, order, telescope.square))
    return result


def tilepyPlan(probability, telescope, budget, candidateNside=32):
    """tilepy's greedy selection run for as long as a time budget allows, each tile paid with its exposure and its slew from the previous one.

    Tiles are taken in greedy order (largest uncovered probability first) until the next one would end after the budget B (s). This models tilepy's rule
    with the slews on the clock; real tilepy picks one tile per observation slot with visibility cuts.
    Outputs: centres (unit vectors) in visiting order, time at the end of each exposure (s), probability added by each tile.
    """
    problem = TileProblem(probability, telescope.fieldOfViewRadius, candidateNside, 0.0, telescope.square)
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
    return centers, timeline(slew, order, telescope.exposure), coverageInOrder(probability, centers, telescope.fieldOfViewRadius, order, telescope.square)


def slewAwarePlan(probability, telescope, budget, candidateNside=32, solverIterations=100, passes=4):
    """Selection that pays for the slews (a heuristic for the orienteering problem: collect the most probability within a time budget).

    Starting on the most probable tile, repeatedly take the candidate with the best gain per second from where the telescope stands,
        j* = arg max_j g_j / (τ + s(c, j)),
    where
    - g_j is the uncovered probability inside candidate tile j;
    - τ is the exposure per tile in s;
    - s(c, j) is the slew time in s from the current tile c to tile j;
    - arg max returns the candidate that maximises the ratio, among those that still fit in the budget B (s).
    When nothing fits, the set is reordered as the shortest open path (tspUtils.solve), which frees time, and filling resumes; at most `passes` rounds.

    The final set is then ordered three ways: the shortest path, and the minimum-latency order (tspUtils.latencySearch, heavy tiles early) started from the
    probability order and from the shortest path. Each order is cut at the budget; the one that covers most inside it wins, ties going to the lower mean latency.
    The shortest path alone covers a given total sooner only when the slews matter: with long exposures and short slews it can put the heavy tiles last.
    Outputs: centres (unit vectors) in visiting order, time at the end of each exposure (s), probability added by each tile.
    """
    problem = TileProblem(probability, telescope.fieldOfViewRadius, candidateNside, 0.0, telescope.square)
    first = int(np.argmax(problem.gains))
    chosen = [problem.centers[first]]
    gainsAtTake = [problem.take(first)]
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
            gainsAtTake.append(problem.take(best))
        centers = np.array(chosen)
        slew = telescope.slew(separationMatrix(centers))
        order = tspUtils.solve(slew, solverIterations)
        newElapsed = timeline(slew, order, telescope.exposure)[-1]
        chosen = [centers[i] for i in order]
        gainsAtTake = [gainsAtTake[i] for i in order]
        if newElapsed >= elapsed - 1e-9:
            break
        elapsed = newElapsed
    centers = np.array(chosen)
    slew = telescope.slew(separationMatrix(centers))
    weights = np.array(gainsAtTake)
    candidates = [np.arange(len(centers))]
    if len(centers) > 3:
        byProbability = np.concatenate(([0], 1 + np.argsort(-weights[1:], kind="stable")))
        candidates += [tspUtils.latencySearch(slew, weights, byProbability, telescope.exposure),
                       tspUtils.latencySearch(slew, weights, np.arange(len(centers)), telescope.exposure)]
    scored = []
    for order in candidates:
        times = timeline(slew, order, telescope.exposure)
        keep = order[:int((times <= budget).sum())]
        added = coverageInOrder(probability, centers, telescope.fieldOfViewRadius, keep, telescope.square)
        scored.append((-added.sum(), tspUtils.latency(slew, weights, keep, telescope.exposure) / max(len(keep), 1), keep, added))
    scored.sort(key=lambda row: (round(row[0], 12), row[1]))
    keep, added = scored[0][2], scored[0][3]
    return centers[keep], timeline(slew, keep, telescope.exposure), added


def rasterPlan(probability, telescope, regionCredibility=0.9):
    """The naive raster scan of the Athena papers [ronchini2022perspectives, carrera2021athenaMM]: a lattice of square tiles side by side (no overlap) over the
    region that holds regionCredibility of the probability, visited row by row in declination with the direction alternating (a snake).

    Every tile of the lattice that touches the region is observed, whatever its probability, and the plan starts at the top row. The lattice is flat: rows of
    constant declination one tile side apart, and steps of side / cos δ in right ascension inside a row (δ the row's declination, cos δ floored at 0.05).
    Needs square tiles for a gapless lattice.
    Outputs: centres (unit vectors) in visiting order, time at the end of each exposure (s, slews paid), probability added by each tile.
    """
    nside = hp.npix2nside(probability.size)
    side = 2.0 * telescope.fieldOfViewRadius
    order = np.argsort(probability)[::-1]
    region = order[:np.searchsorted(np.cumsum(probability[order]), regionCredibility) + 1]
    longitude, latitude = hp.pix2ang(nside, region, lonlat=True)
    longitude = (longitude - longitude.mean() + 180.0) % 360.0 - 180.0 + longitude.mean()   # keep the region contiguous across RA = 0
    inRegion = np.zeros(probability.size, dtype=bool)
    inRegion[region] = True
    centers = []
    row = 0
    top = latitude.max()
    while top - (row + 0.5) * side > latitude.min() - 0.5 * side:
        dec = top - (row + 0.5) * side
        band = np.abs(latitude - dec) <= 0.5 * side
        if band.any():
            step = side / max(np.cos(np.radians(dec)), 0.05)
            first, last = longitude[band].min(), longitude[band].max()
            centersRa = np.arange(first, last + step, step)
            centersRa = centersRa if row % 2 == 0 else centersRa[::-1]
            for ra in centersRa:
                vector = hp.ang2vec(ra, dec, lonlat=True)
                pixels = discPixels(nside, vector, telescope.fieldOfViewRadius, telescope.square)
                if inRegion[pixels].any():
                    centers.append(vector)
        row += 1
    centers = np.array(centers)
    slew = telescope.slew(separationMatrix(centers))
    order = np.arange(len(centers))
    return centers, timeline(slew, order, telescope.exposure), coverageInOrder(probability, centers, telescope.fieldOfViewRadius, order, telescope.square)
