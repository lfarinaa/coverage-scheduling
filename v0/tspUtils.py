"""Small travelling-salesman solvers for open paths with a fixed start: the order in which a telescope visits its tiles.

About 30 points are typical, so these are the simple methods that are easy to explain and fast on one core: nearest neighbour,
2-opt and Or-opt local search [croes1958, or1976], iterated local search on top of them [lourenco2003], and exact Held-Karp dynamic programming
[heldkarp1962] up to 15 points as a reference. The path starts at point 0 and ends anywhere (an open path, not a cycle: the telescope does not need to come back).

The travelling-salesman (TSP) objective of an open path is its length, L(π) = Σ_{k=1}^{n-1} D_{π(k-1), π(k)}, where
- π is the visiting order, a permutation of the points 0 ... n-1 with π(0) = 0;
- D_{i, j} is the cost of going from point i to point j, here a slew time in s (any symmetric matrix works).
The minimum-latency (travelling repairman) objective, used when heavy tiles should come early, is in `latency`.

Everything takes a symmetric distance (slew time) matrix. Numba compiles the loops, so a call costs microseconds to milliseconds.

Naming: camelCase everywhere, no unit suffixes.
"""
import numpy as np
from numba import njit


@njit(cache=True)
def pathLength(distance, order):
    """Length of the open path that visits the points in the given order, L = Σ_k D[order[k-1], order[k]], in the units of the distance matrix D."""
    total = 0.0
    for i in range(len(order) - 1):
        total += distance[order[i], order[i + 1]]
    return total


@njit(cache=True)
def nearestNeighbour(distance):
    """Nearest-neighbour path from point 0: always go to the closest unvisited point. Input: distance matrix, shape (n, n). Output: visiting order (n indices)."""
    count = distance.shape[0]
    order = np.empty(count, dtype=np.int64)
    visited = np.zeros(count, dtype=np.bool_)
    order[0] = 0
    visited[0] = True
    for step in range(1, count):
        best, bestDistance = -1, np.inf
        for candidate in range(count):
            if not visited[candidate] and distance[order[step - 1], candidate] < bestDistance:
                best, bestDistance = candidate, distance[order[step - 1], candidate]
        order[step] = best
        visited[best] = True
    return order


@njit(cache=True)
def twoOpt(distance, order):
    """2-opt local search [croes1958]: reverse a segment of the path whenever that shortens it, until no reversal helps. The first point stays fixed.

    Reversing the segment from position i to j replaces the edges (π(i-1), π(i)) and (π(j), π(j+1)) by (π(i-1), π(j)) and (π(i), π(j+1)), with π the order;
    for an open path the second pair is absent when j is the last position. Returns a new order; the input is not modified.
    """
    order = order.copy()
    count = len(order)
    improved = True
    while improved:
        improved = False
        for i in range(1, count - 1):
            for j in range(i + 1, count):
                # Reversing order[i..j] replaces the edge (i-1, i) by (i-1, j) and, if j is not last, (j, j+1) by (i, j+1).
                change = distance[order[i - 1], order[j]] - distance[order[i - 1], order[i]]
                if j < count - 1:
                    change += distance[order[i], order[j + 1]] - distance[order[j], order[j + 1]]
                if change < -1e-12:
                    order[i:j + 1] = order[i:j + 1][::-1].copy()
                    improved = True
    return order


@njit(cache=True)
def orOpt(distance, order):
    """Or-opt local search [or1976]: move a segment of 1 to 3 consecutive points (either way round) elsewhere in the path whenever that shortens it.
    The first point stays fixed.

    Each move is judged by the change of the few edges it touches, so a pass costs O(n²) per segment length. Returns a new order.
    """
    order = order.copy()
    count = len(order)
    improved = True
    while improved:
        improved = False
        for segment in range(1, 4):
            for i in range(1, count - segment + 1):
                first, last = order[i], order[i + segment - 1]
                before = order[i - 1]
                hasNext = i + segment < count
                removal = distance[before, first]
                if hasNext:
                    removal += distance[last, order[i + segment]] - distance[before, order[i + segment]]
                bestChange, bestPosition, bestFlip = -1e-12, -1, 0
                # Candidate insertion after rest[position - 1], where rest is the path without the segment.
                restLength = count - segment
                for position in range(1, restLength + 1):
                    left = order[position - 1] if position <= i else order[position - 1 + segment]
                    if left == before and position == i:
                        continue   # the original place
                    hasRight = position < restLength
                    right = -1
                    if hasRight:
                        right = order[position] if position < i else order[position + segment]
                    for flip in range(2):
                        x, y = (last, first) if flip else (first, last)
                        insertion = distance[left, x]
                        if hasRight:
                            insertion += distance[y, right] - distance[left, right]
                        change = insertion - removal
                        if change < bestChange:
                            bestChange, bestPosition, bestFlip = change, position, flip
                if bestPosition >= 0:
                    moving = order[i:i + segment].copy()
                    if bestFlip:
                        moving = moving[::-1].copy()
                    rest = np.concatenate((order[:i], order[i + segment:]))
                    order = np.concatenate((rest[:bestPosition], moving, rest[bestPosition:]))
                    improved = True
    return order


@njit(cache=True)
def localSearch(distance, order):
    """2-opt then Or-opt, repeated until neither shortens the path (a local optimum for both moves). Returns a new order."""
    while True:
        before = pathLength(distance, order)
        order = orOpt(distance, twoOpt(distance, order))
        if pathLength(distance, order) > before - 1e-12:
            return order


@njit(cache=True)
def _iterate(distance, order, iterations, seed):
    """Iterated local search [lourenco2003]: perturb the current path, reoptimise it with localSearch, keep the result when it is shorter.

    The perturbation is a random segment exchange (the double bridge on an open path): the path is cut at three random positions into A B C D and rebuilt as
    A C B D, A holding the start. Inputs: distance matrix, starting order, number of perturbations, random seed. Output: the shortest order found.
    """
    np.random.seed(seed)
    best = order
    bestLength = pathLength(distance, best)
    current, currentLength = best, bestLength
    count = len(order)
    for _ in range(iterations):
        cuts = np.sort(np.random.choice(np.arange(1, count), 3, replace=False))
        trial = np.concatenate((current[:cuts[0]], current[cuts[1]:cuts[2]], current[cuts[0]:cuts[1]], current[cuts[2]:]))
        trial = localSearch(distance, trial)
        trialLength = pathLength(distance, trial)
        if trialLength < currentLength - 1e-12:
            current, currentLength = trial, trialLength
            if trialLength < bestLength - 1e-12:
                best, bestLength = trial, trialLength
    return best


def solve(distance, iterations=0, seed=0):
    """Shortest open path from point 0, heuristic: nearest neighbour, then 2-opt and Or-opt (iterations = 0), then, when iterations > 0, iterated local search
    with that many perturbations of the middle of the path (only improvements are accepted). For about 30 points a few hundred iterations are enough and cost a
    few ms. Inputs: distance matrix (n, n), number of iterations, random seed. Output: visiting order (n indices, starting with 0)."""
    order = localSearch(distance, nearestNeighbour(distance))
    if iterations > 0 and len(order) > 4:
        order = _iterate(distance, order, iterations, seed)
    return order


def exact(distance):
    """Exact shortest open path from point 0 by Held-Karp dynamic programming [heldkarp1962], for at most 15 points (a reference to check the heuristics).

    The recursion is C(S, j) = min_{i ∈ S \\ {j}} [C(S \\ {j}, i) + D_{i, j}], where
    - S is a set of points other than 0 that the path has visited;
    - j ∈ S is the last point of the path;
    - C(S, j) is the length of the shortest path that starts at 0, visits exactly the points of S and ends at j, with C({j}, j) = D_{0, j};
    - D_{i, j} is the distance from i to j.
    The answer is min_j C(all, j). Cost: O(2ⁿ n²) time and O(2ⁿ n) memory. Output: visiting order (n indices, starting with 0).
    """
    count = distance.shape[0]
    if count > 15:
        raise ValueError("exact solver is for at most 15 points")
    if count == 1:
        return np.zeros(1, dtype=np.int64)
    others = count - 1
    best = np.full((1 << others, others), np.inf)
    parent = np.full((1 << others, others), -1, dtype=np.int64)
    for k in range(others):
        best[1 << k, k] = distance[0, k + 1]
    for subset in range(1, 1 << others):
        for last in range(others):
            if not subset & (1 << last) or not np.isfinite(best[subset, last]):
                continue
            for nxt in range(others):
                if subset & (1 << nxt):
                    continue
                newSubset = subset | (1 << nxt)
                value = best[subset, last] + distance[last + 1, nxt + 1]
                if value < best[newSubset, nxt]:
                    best[newSubset, nxt] = value
                    parent[newSubset, nxt] = last
    subset, last = (1 << others) - 1, int(np.argmin(best[(1 << others) - 1]))
    order = []
    while last >= 0:
        order.append(last + 1)
        previous = parent[subset, last]
        subset ^= 1 << last
        last = int(previous)
    return np.array([0] + order[::-1], dtype=np.int64)


@njit(cache=True)
def latency(slew, weights, order, exposure):
    """Probability-weighted latency of a visiting order, the objective of the minimum-latency (travelling repairman) problem.

    The latency is modelled as Λ(π) = Σ_k w_{π(k)} T_k, where
    - π is the visiting order;
    - w_i is the weight of tile i, here the probability it adds (dimensionless);
    - T_k is the time in s at the end of the k-th exposure, T_k = Σ_{m ≤ k} (τ + s_{π(m-1), π(m)}), with τ the exposure per tile in s and s the slew-time matrix
      in s (no slew before the first tile).
    Minimising it puts the heavy tiles early. It differs from the shortest path of the travelling salesman even with equal weights: a short tour can visit a heavy
    tile last. Output: Λ in s (probability times seconds).
    """
    total, clock = 0.0, 0.0
    for k in range(len(order)):
        if k > 0:
            clock += slew[order[k - 1], order[k]]
        clock += exposure
        total += weights[order[k]] * clock
    return total


@njit(cache=True)
def latencySearch(slew, weights, order, exposure):
    """Local search for the minimum-latency order: 2-opt reversals and Or-opt moves (segments of 1 to 3, either way round) applied while they lower the latency Λ
    of `latency`. The first tile stays fixed. Each move is judged by recomputing Λ, which is O(n), fine for tens to a few hundred tiles.
    Inputs: slew-time matrix (s), weights, starting order, exposure per tile (s). Output: the improved order."""
    order = order.copy()
    count = len(order)
    best = latency(slew, weights, order, exposure)
    improved = True
    while improved:
        improved = False
        for i in range(1, count - 1):
            for j in range(i + 1, count):
                trial = order.copy()
                trial[i:j + 1] = order[i:j + 1][::-1]
                value = latency(slew, weights, trial, exposure)
                if value < best - 1e-9 * abs(best):
                    order, best, improved = trial, value, True
        for segment in range(1, 4):
            for i in range(1, count - segment + 1):
                moving = order[i:i + segment].copy()
                rest = np.concatenate((order[:i], order[i + segment:]))
                for position in range(1, len(rest) + 1):
                    for flip in range(2):
                        piece = moving[::-1] if flip else moving
                        trial = np.concatenate((rest[:position], piece, rest[position:]))
                        value = latency(slew, weights, trial, exposure)
                        if value < best - 1e-9 * abs(best):
                            order, best, improved = trial, value, True
                            break
                    if improved:
                        break
                if improved:
                    break
            if improved:
                break
    return order
