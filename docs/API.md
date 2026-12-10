# UberTilepy: API reference

Generated from the docstrings by `buildApiReference.py`; do not edit by hand. The user guide is [MANUAL.md](MANUAL.md).

## `v0/cacheUtils.py`

A disk cache for the plans the notebooks compute, so that rerunning a notebook or restyling a figure does not recompute what is already known.

Results are stored in cache/ at the repository root (git-ignored), one file per call. The key is a hash of the cached function's name, the code of
the physics modules (skymapUtils, tilingUtils, tspUtils and the module of the function, each without docstrings and comments) and the arguments
(arrays by content, anything else by its pickle). A change to any of that code or to any argument gives a new key; delete the folder to clear the cache.

### `fingerprint(value)`

Bytes that identify an argument: arrays by dtype, shape and contents, lists, tuples and dictionaries item by item, anything else by its pickle.

### `codeFingerprint(path)`

Bytes that identify the code of a Python file but not its documentation: the dump of its syntax tree with every docstring removed
(comments are not in the tree), so editing a docstring or a comment keeps the cached results.

### `cached(function)`

Decorator that stores function(*arguments, **keywords) on disk and reads it back when the same call is made again with the same code.

The key covers the function's name, the code of its own file and of the physics modules (codeFingerprint), and the arguments (fingerprint).
It does not cover data read from disk inside the function or global state such as random seeds set outside it.

### `timedPlan(plannerName, probability, telescope, *arguments)`

One plan of tilingUtils (plannerName is "tilepyPlan", "slewAwarePlan" or "rasterPlan"), cached, with the wall time it took to compute.

Inputs: the map (probability per pixel), the Telescope, and the planner's remaining positional arguments (budget in s, candidate grid resolution).
Output: (centres, time at the end of each exposure in s, probability added by each tile, compute time in s). A result read from the cache carries the
compute time of the run that made it.

## `v0/plotStyle.py`

Plot conventions of the project: one colour and line style per plan or ordering method, one colormap per quantity, used by every notebook and script.

A reader can then identify a method across figures by its look alone. Line styles mark where a method comes from:
- solid: tilepy's own rules (greedy order, its ranking and clustering reorderings), the baseline to beat;
- dashed: the methods of this project (shortest path, slew-aware plan, joint choice);
- dotted: naive references (raster scan, nearest neighbour).
The table is repeated in docs/MANUAL.md, section "Plot conventions"; a change here is applied to every figure.

### `styleOf(methodName)`

Keyword arguments (color, linestyle) of matplotlib's plot and step for a method, looked up by its name or one of its older aliases.

A name that starts with a known method (for example "tilepy ranking (alpha 1, beta 0.5)") takes that method's style. Raises KeyError for an unknown method,
so a new method cannot be drawn without being given a style here first.

### `applyDefaults()`

Figure defaults shared by the notebooks: resolution and font size.

## `v0/plotUtils.py`

Plot helpers for the notebooks: a flat longitude-latitude view of a HEALPix map with tiles and tours. Naming: camelCase, angles in degrees.

### `toLonLat(vectors)`

Right ascension and declination in degrees of unit vectors.

Input: array of shape (n, 3) (or one vector). Output: a pair of arrays (α, δ), with α = atan2(y, x) wrapped to [0, 360) and δ = arcsin(z).

### `drawMap(axis, probability, extent=None, resolution=400, cmap=plotStyle.quantityColormaps['probability density'])`

Draw the probability density of a HEALPix map, in probability per deg², as a longitude-latitude image on a matplotlib axis.

Inputs: the probability per pixel (summing to 1), extent = (lonMin, lonMax, latMin, latMax) in degrees (default: the full sky), the number of image
samples per side, and the colormap. Returns the image, for a colorbar. The density is p_i · N / 41253 deg², where p_i is the probability of the pixel under each sample and N the number of pixels.

### `drawTour(axis, centers, fieldOfViewRadius, color=plotStyle.tourOnMapColor, label=None, circles=True)`

Draw a visiting path through tile centres (unit vectors, in visiting order) as a line, with the first tile marked by a dot (colours from plotStyle).

With circles=True, each tile is drawn as a circle of fieldOfViewRadius (deg), stretched by 1 / cos δ in right ascension (flat approximation,
the stretch capped at 1 / 0.05 near the poles).

### `extentOf(probability, margin=5.0, credibility=0.99)`

Longitude-latitude box (lonMin, lonMax, latMin, latMax), in degrees, around the pixels that hold the given fraction of the probability,
widened by margin degrees on every side. Only for maps that do not cross RA = 0.

## `v0/skymapUtils.py`

Synthetic gravitational-wave (GW) localisation maps on a HEALPix grid (Hierarchical Equal Area isoLatitude Pixelisation, healpy).

A real LIGO-Virgo-KAGRA (LVK) map is a banana: the arrival-time difference between two detectors fixes the angle to the baseline (a ring on
the sky), the timing error sets the ring width, and the amplitude ratio puts more probability on one part of the ring. A third detector
crosses the ring with a second one and breaks it into one or two blobs. The model here is exactly that: the probability density at a
sky direction x is modelled as a product of rings,

    p(x) ∝ Π_k exp(-(θ_k(x) - θ0_k)² / (2 σ_k²)) · exp(κ_k [cos(φ_k(x) - φ0_k) - 1]),

where
- p(x) is the probability per pixel at direction x, normalised to sum to 1 over the sky;
- k runs over the rings (one per detector baseline);
- θ_k(x) is the angle in degrees between x and the axis of baseline k;
- θ0_k is the ring opening angle in degrees, set by the arrival-time difference;
- σ_k is the ring width in degrees, set by the timing error;
- φ_k(x) is the azimuth of x around the axis of baseline k, in radians;
- φ0_k is the azimuth in radians where the ring is brightest;
- κ_k is the dimensionless von Mises concentration: 0 is a uniform ring, larger values make a shorter arc.

The model has the right topology and size for testing a tiling algorithm, not the right physics (no antenna patterns, no distance posterior).
Real maps are read with healpy in the same format.

Units: angles in degrees at the interface, radians inside, areas in square degrees. Naming: camelCase everywhere, no unit suffixes.

### `unitVector(longitude, latitude)`

Cartesian unit vector of a sky direction.

Inputs: longitude (right ascension) and latitude (declination) in degrees, scalars or arrays of equal shape.
Output: array of shape (3, ...) holding (cos δ cos α, cos δ sin α, sin δ), where α is the longitude and δ the latitude.

### `ringGeometry(nside, axisLongitude, axisLatitude)`

Angle from a ring axis and azimuth around it for every pixel of a HEALPix grid.

Inputs: the HEALPix resolution nside (12 nside² pixels, RING ordering) and the axis direction in degrees.
Output: a pair (θ, φ) of arrays over the pixels, where θ is the angle from the axis in degrees and φ the azimuth around the axis in radians,
measured from the direction of the celestial pole projected onto the plane perpendicular to the axis (from the x axis when the axis is within 8 deg of a pole).
The pair depends only on the axis, so it is computed once per ring and reused while the widths are scaled.

### `ringDensityFromGeometry(geometry, ringAngle, ringWidth, azimuthCenter=0.0, azimuthConcentration=0.0)`

Unnormalised density of one ring, from the precomputed (θ, φ) of ringGeometry.

The density is modelled as exp(-(θ - θ0)² / (2 σ²)) · exp(κ [cos(φ - φ0) - 1]), where
- θ and φ are the angle from the axis (deg) and the azimuth around it (rad) of each pixel;
- θ0 is ringAngle, the opening angle of the ring in degrees;
- σ is ringWidth, the Gaussian width of the ring in degrees;
- φ0 is azimuthCenter, the azimuth of the brightest part in degrees;
- κ is azimuthConcentration, the dimensionless von Mises concentration (0 is a uniform ring).
The -1 inside the second exponential only keeps the numbers from overflowing; it cancels in the normalisation.
Output: array over the pixels, maximum 1.

### `ringDensity(nside, axisLongitude, axisLatitude, ringAngle, ringWidth, azimuthCenter=0.0, azimuthConcentration=0.0)`

Unnormalised density of one ring on a HEALPix grid of resolution nside: ringDensityFromGeometry applied to ringGeometry.

All angles in degrees; see ringDensityFromGeometry for the formula and the meaning of each parameter.

### `normalise(density)`

Probability per pixel, p_i = d_i / Σ_j d_j, where d_i is the unnormalised density of pixel i. The output sums to 1.

### `credibleArea(probability, credibility=0.9)`

Area in deg² of the smallest set of pixels that holds the given fraction of the probability (the 90% credible area by default).

The pixels are sorted by decreasing probability and counted until their cumulative sum reaches credibility times the total;
the area is that count times the area of one pixel, 41253 deg² / (number of pixels).

### `ringProduct(nside, rings)`

Normalised map (probability per pixel, summing to 1) on a grid of resolution nside, from a list of ring dictionaries
(keyword arguments of ringDensity, without nside). The model is the product of rings of the module docstring.

### `scaleToArea(nside, rings, targetArea, credibility=0.9, searchNside=256)`

Map whose credible area equals targetArea (deg²), made by scaling every ring width by one common factor.

The factor is found by bisection in its logarithm between 0.005 and 50 (30 steps), on a grid of at most searchNside, so the area is right to about one
pixel of that grid (0.05 deg² at nside 256); the factor is then applied at nside. A width that underflows to an empty map counts as too small.
Output: probability per pixel on the nside grid, summing to 1.

### `exampleSkymap(kind, nside=128, area=None, azimuthConcentration=None)`

One of three example maps, as probability per pixel (RING ordering) summing to 1.

Inputs:
- kind is "compact" (one blob from three crossing rings, default 50 deg²), "banana" (one uneven arc, 1000 deg²) or "ring" (an almost uniform ring, 5000 deg²);
- nside is the HEALPix resolution;
- area, if given, replaces the default 90% credible area in deg²;
- azimuthConcentration, if given, replaces the dimensionless von Mises concentration of the banana or ring (larger means a shorter arc:
  4 gives an arc about 100 deg long, 30 about 20 deg).

Placeholder shapes: the sizes follow typical LVK 90% areas (tens of deg² for good three-detector events, hundreds to thousands for
two-detector ones [singer2014lvk], https://arxiv.org/abs/1304.0670); the axes and angles are arbitrary.

### Helpers

#### `_product(geometries, rings, widthScale=1.0)`

Unnormalised product of ring densities, Π_k ringDensityFromGeometry, with every ring width multiplied by the dimensionless widthScale.

Inputs: one (θ, φ) geometry per ring and the ring dictionaries (keyword arguments of ringDensity). Output: array over the pixels.

## `v0/tilingUtils.py`

Tile selection, slew model, visiting orders and time-budgeted plans for a pointed telescope with a circular or square field of view.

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

### `candidateCenters(nside)`

Unit vectors, shape (12 nside², 3), of all pixel centres of a HEALPix grid of resolution nside: the candidate tile centres.

### `discPixels(nside, vector, radius, square=False)`

Pixels of the map grid (resolution nside) covered by one tile centred on the unit vector `vector`.

With square=False the tile is a disc of angular radius `radius` (deg). With square=True it is a square of half side `radius` (deg) with its sides along
right ascension and declination: a pixel at unit vector u is kept when |u · ê| ≤ sin(radius) and |u · n̂| ≤ sin(radius), where ê and n̂ are the east and
north unit vectors of the tangent plane at the centre. That flat approximation is good for tiles of a degree or less.
Output: array of pixel indices (RING ordering).

### class `TileProblem()`

Candidate tiles of one sky map: the unit vectors of their centres, the map pixels each tile covers, and the probability still uncovered.

The candidates are the pixels of a coarser grid (candidateNside) that hold probability (more than 1e-9 of the densest one) or touch one that does
(one ring of neighbours), and whose tile holds more than minimumProbability. The gain of a candidate is the uncovered probability inside its tile.
After a tile is taken, gains are recomputed only for the candidates whose tile can overlap it (centres closer than twice the tile's circumscribed
radius), so a selection step costs a few tiles, not the whole grid.

Attributes: nside (map grid), fieldOfViewRadius (deg), square (tile shape), remaining (uncovered probability per pixel), centers (unit vectors),
discs (pixel indices per candidate), gains (uncovered probability per candidate), overlapCosine (cosine of the overlap distance).

#### `TileProblem.__init__(self, probability, fieldOfViewRadius, candidateNside=32, minimumProbability=0.0, square=False)`

Build the candidates for a map (probability per pixel), a tile radius or half side in degrees, the candidate grid resolution, the minimum tile
probability, and the tile shape (see discPixels).

#### `TileProblem.take(self, index)`

Mark candidate `index` as observed: its pixels become covered and the gains of the candidates that overlap it are updated.
Returns the probability it added (a number between 0 and 1).

### `greedyTiles(probability, fieldOfViewRadius, count, candidateNside=32, minimumProbability=0.0, square=False)`

tilepy-like greedy maximum-coverage selection of up to `count` tiles, with no time and no visibility constraint.

At each step the candidate with the largest uncovered probability is taken: i* = arg max_i g_i, where g_i is the uncovered probability inside
tile i and arg max returns the index that maximises its argument. The selection stops early when no candidate adds more than minimumProbability.
Greedy selection is within a factor 1 - 1/e (about 0.63) of the best set of the same size [nemhauser1978].

Inputs: the map (probability per pixel), the tile radius or half side in degrees, the number of tiles, the candidate grid resolution, the minimum gain
and the tile shape. Outputs: the centres (unit vectors, shape (n, 3)) in selection order, and the probability each one added.

### `separationMatrix(centers)`

Great-circle separations in degrees between all pairs of unit vectors, arccos(u_i · u_j), shape (n, n).

### `slewTime(separation, maxRate, acceleration)`

Time in seconds to slew by an angle, for a trapezoidal speed profile (accelerate, cruise, brake).

The slew time is modelled as
    t(d) = d / ω + ω / a            when d ≥ ω² / a (the telescope reaches its cruise speed),
    t(d) = 2 √(d / a)               when d < ω² / a (it accelerates half way and brakes the other half),
    t(0) = 0,
where
- d is the separation in degrees;
- ω is maxRate, the cruise angular speed in deg/s;
- a is acceleration, the angular acceleration and deceleration in deg/s².
No settling time is added after the move: no source gives one for a raster step (PARAMETERS.md). Both values are mission-dependent placeholders.

### `snakeOrder(centers, bandHeight)`

Boustrophedon (snake) raster order of a set of tile centres (unit vectors).

The tiles are grouped in bands of declination of height bandHeight (deg), counted down from the highest declination; inside each band they are sorted by
right ascension, the direction alternating from one band to the next. Starts at the band with the highest declination, like a plain raster.
Output: array of tile indices in visiting order.

### class `Telescope()`

Pointing model of one instrument: tile size and shape, exposure per tile and the slew profile. Values come from PARAMETERS.md or are placeholders.

Attributes: fieldOfViewRadius (deg, radius of a circular tile as tilepy's FOV, or half side of a square one), exposure (s per tile), maxRate (deg/s, cruise
speed of a slew), acceleration (deg/s²), square (True: square tile with sides along RA and Dec, as the Athena Wide Field Imager).

#### `Telescope.slew(self, separation)`

Slew time in seconds for a separation (deg, scalar or array): slewTime with this telescope's maxRate and acceleration.

### `coverageInOrder(probability, centers, fieldOfViewRadius, order, square=False)`

Probability each tile adds when the tiles are visited in the given order: the probability inside the tile not covered by an earlier tile,
so overlaps are charged to the later tile and the sum is the probability of the union. Output: one number per visited tile, in visiting order.

### `timeline(slewMatrix, order, exposure)`

Time in seconds at the end of each exposure, for tiles visited in the given order starting on the first tile at time 0.

The end of the k-th exposure is modelled as T_k = Σ_{m ≤ k} (τ + s_{m-1, m}), where
- τ is the exposure per tile in s;
- s_{m-1, m} is the slew time in s from the (m-1)-th to the m-th visited tile, from slewMatrix (s_{-1, 0} is 0: the plan starts on its first tile).

### `figureOfMerit(times, added, budget, timeWeight=None)`

Figure of merit of a plan: the probability covered by the end of a time budget, optionally weighted by when it is covered.

The figure of merit is modelled as F = Σ_k [T_k ≤ B] · w(T_k) · ΔP_k, where
- T_k is the time at the end of the k-th exposure in s (from timeline);
- B is the time budget in s;
- [T_k ≤ B] is the indicator function, 1 when the condition holds and 0 otherwise;
- ΔP_k is the probability the k-th tile adds (from coverageInOrder);
- w(t) is timeWeight, a dimensionless weight between 0 and 1 of the time t in s (for example the fading of a transient, w(t) = exp(-t / t_decay));
  without it w is 1 and F is the plain covered probability.
Other figures of merit start from the same (times, added) pair.

### `tilepyRankingOrder(centers, probabilities, alpha, beta)`

tilepy's own reordering for space observatories (Ranking_Space in tilepy/include/RankingObservationTimes.py, 3.0.8, used when doRank is set).

Start at the tile with the highest probability, then repeatedly take the remaining tile j that minimises the score
    S_j = α d_j / max_r d_r - β p_j / max_r p_r,
where
- d_j is the distance in degrees from the last ranked tile to tile j, flat in (RA, Dec) with RA wrapped and without the cos(Dec) factor, as in tilepy;
- p_j is the probability of tile j;
- the maxima run over the remaining tiles r at that step;
- α and β are tilepy's dimensionless weights alphaR and betaR. α = β = 0 (the configuration default) keeps the probability order.
Only the order changes: the tiles stay those of the greedy selection. Output: array of tile indices in visiting order.

### `tilepyClusterOrderFromCoordinates(longitude, latitude, probabilities, distanceThreshold=1.0)`

tilepy's clustering order (Ranking_Space_AI in tilepy 3.0.8), from coordinates in degrees.

Agglomerative clustering (scikit-learn defaults, Ward linkage) of the (RA, Dec) points with a distance threshold of 1.0 (tilepy's hard-coded value), then the
clusters in the order of their labels and, inside each cluster, the tiles by decreasing probability. The labels have no meaning on the sky, so the order of
the clusters is arbitrary and the start is not always the most probable tile. Pointings on a regular grid have equal distances, so the merge order depends on
rounding at the 1e-15 level: the same tiles read back from a text file can be labelled differently from the same tiles in memory.
Output: array of tile indices in visiting order.

### `tilepyClusterOrder(centers, probabilities, distanceThreshold=1.0)`

tilepyClusterOrderFromCoordinates for tile centres given as unit vectors.

### `orderingsOfASet(probability, centers, telescope, solverIterations=100)`

Four visiting orders of the same tile set, all starting on the first tile: selection order (tilepy), nearest neighbour, the shortest open path
(tspUtils.solve with solverIterations iterations) and a snake raster with bands 1.5 tile radii high.

Output: dictionary name -> (order, time at the end of each exposure in s, probability added by each tile).

### `tilepyPlan(probability, telescope, budget, candidateNside=32)`

tilepy's greedy selection run for as long as a time budget allows, each tile paid with its exposure and its slew from the previous one.

Tiles are taken in greedy order (largest uncovered probability first) until the next one would end after the budget B (s). This models tilepy's rule
with the slews on the clock; real tilepy picks one tile per observation slot with visibility cuts.
Outputs: centres (unit vectors) in visiting order, time at the end of each exposure (s), probability added by each tile.

### `slewAwarePlan(probability, telescope, budget, candidateNside=32, solverIterations=100, passes=4)`

Selection that pays for the slews (a heuristic for the orienteering problem: collect the most probability within a time budget).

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

### `rasterPlan(probability, telescope, regionCredibility=0.9)`

The naive raster scan of the Athena papers [ronchini2022perspectives, carrera2021athenaMM]: a lattice of square tiles side by side (no overlap) over the
region that holds regionCredibility of the probability, visited row by row in declination with the direction alternating (a snake).

Every tile of the lattice that touches the region is observed, whatever its probability, and the plan starts at the top row. The lattice is flat: rows of
constant declination one tile side apart, and steps of side / cos δ in right ascension inside a row (δ the row's declination, cos δ floored at 0.05).
Needs square tiles for a gapless lattice.
Outputs: centres (unit vectors) in visiting order, time at the end of each exposure (s, slews paid), probability added by each tile.

## `v0/tspUtils.py`

Small travelling-salesman solvers for open paths with a fixed start: the order in which a telescope visits its tiles.

About 30 points are typical, so these are the simple methods that are easy to explain and fast on one core: nearest neighbour,
2-opt and Or-opt local search [croes1958, or1976], iterated local search on top of them [lourenco2003], and exact Held-Karp dynamic programming
[heldkarp1962] up to 15 points as a reference. The path starts at point 0 and ends anywhere (an open path, not a cycle: the telescope does not need to come back).

The travelling-salesman (TSP) objective of an open path is its length, L(π) = Σ_{k=1}^{n-1} D_{π(k-1), π(k)}, where
- π is the visiting order, a permutation of the points 0 ... n-1 with π(0) = 0;
- D_{i, j} is the cost of going from point i to point j, here a slew time in s (any symmetric matrix works).
The minimum-latency (travelling repairman) objective, used when heavy tiles should come early, is in `latency`.

Everything takes a symmetric distance (slew time) matrix. Numba compiles the loops, so a call costs microseconds to milliseconds.

Naming: camelCase everywhere, no unit suffixes.

### `pathLength(distance, order)`

Length of the open path that visits the points in the given order, L = Σ_k D[order[k-1], order[k]], in the units of the distance matrix D.

### `nearestNeighbour(distance)`

Nearest-neighbour path from point 0: always go to the closest unvisited point. Input: distance matrix, shape (n, n). Output: visiting order (n indices).

### `twoOpt(distance, order)`

2-opt local search [croes1958]: reverse a segment of the path whenever that shortens it, until no reversal helps. The first point stays fixed.

Reversing the segment from position i to j replaces the edges (π(i-1), π(i)) and (π(j), π(j+1)) by (π(i-1), π(j)) and (π(i), π(j+1)), with π the order;
for an open path the second pair is absent when j is the last position. Returns a new order; the input is not modified.

### `orOpt(distance, order)`

Or-opt local search [or1976]: move a segment of 1 to 3 consecutive points (either way round) elsewhere in the path whenever that shortens it.
The first point stays fixed.

Each move is judged by the change of the few edges it touches, so a pass costs O(n²) per segment length. Returns a new order.

### `localSearch(distance, order)`

2-opt then Or-opt, repeated until neither shortens the path (a local optimum for both moves). Returns a new order.

### `solve(distance, iterations=0, seed=0)`

Shortest open path from point 0, heuristic: nearest neighbour, then 2-opt and Or-opt (iterations = 0), then, when iterations > 0, iterated local search
with that many perturbations of the middle of the path (only improvements are accepted). For about 30 points a few hundred iterations are enough and cost a
few ms. Inputs: distance matrix (n, n), number of iterations, random seed. Output: visiting order (n indices, starting with 0).

### `exact(distance)`

Exact shortest open path from point 0 by Held-Karp dynamic programming [heldkarp1962], for at most 15 points (a reference to check the heuristics).

The recursion is C(S, j) = min_{i ∈ S \ {j}} [C(S \ {j}, i) + D_{i, j}], where
- S is a set of points other than 0 that the path has visited;
- j ∈ S is the last point of the path;
- C(S, j) is the length of the shortest path that starts at 0, visits exactly the points of S and ends at j, with C({j}, j) = D_{0, j};
- D_{i, j} is the distance from i to j.
The answer is min_j C(all, j). Cost: O(2ⁿ n²) time and O(2ⁿ n) memory. Output: visiting order (n indices, starting with 0).

### `latency(slew, weights, order, exposure)`

Probability-weighted latency of a visiting order, the objective of the minimum-latency (travelling repairman) problem.

The latency is modelled as Λ(π) = Σ_k w_{π(k)} T_k, where
- π is the visiting order;
- w_i is the weight of tile i, here the probability it adds (dimensionless);
- T_k is the time in s at the end of the k-th exposure, T_k = Σ_{m ≤ k} (τ + s_{π(m-1), π(m)}), with τ the exposure per tile in s and s the slew-time matrix
  in s (no slew before the first tile).
Minimising it puts the heavy tiles early. It differs from the shortest path of the travelling salesman even with equal weights: a short tour can visit a heavy
tile last. Output: Λ in s (probability times seconds).

### `latencySearch(slew, weights, order, exposure)`

Local search for the minimum-latency order: 2-opt reversals and Or-opt moves (segments of 1 to 3, either way round) applied while they lower the latency Λ
of `latency`. The first tile stays fixed. Each move is judged by recomputing Λ, which is O(n), fine for tens to a few hundred tiles.
Inputs: slew-time matrix (s), weights, starting order, exposure per tile (s). Output: the improved order.

### Helpers

#### `_iterate(distance, order, iterations, seed)`

Iterated local search [lourenco2003]: perturb the current path, reoptimise it with localSearch, keep the result when it is shorter.

The perturbation is a random segment exchange (the double bridge on an open path): the path is cut at three random positions into A B C D and rebuilt as
A C B D, A holding the start. Inputs: distance matrix, starting order, number of perturbations, random seed. Output: the shortest order found.

## `tools/checkCommitTrailers.py`

Checks commit messages against the rules for crediting AI assistance (the standard of the mplhep package and of the Linux kernel, Documentation/process/coding-assistants.rst):

- an AI is never a co-author: no "Co-authored-by:" trailer naming an AI (it asserts authorship and a copyright interest, and the work stays the human's);
- an AI never signs off: no "Signed-off-by:" naming an AI or a tool (it certifies the Developer Certificate of Origin, which only a human can);
- AI assistance is credited with "Assisted-by: <harness>:<model>", for example "Assisted-by: claude-code:claude-sonnet-5-5".

Use as a commit-msg hook (see CONTRIBUTING.md) or to audit history:

    python tools/checkCommitTrailers.py --message .git/COMMIT_EDITMSG      # one message, exit code 1 if it breaks a rule
    python tools/checkCommitTrailers.py --range origin/main..HEAD          # every commit in a range, listing the offenders

### `findProblems(message)`

The rules a commit message breaks, as a list of sentences (empty if it follows them).

### `main()`

Command line: check one message file (--message) or every commit of a range (--range); exit code 1 when a rule is broken.

## `tools/compareTileX.py`

Compares v0 with the genetic algorithm of tileX (https://github.com/mseglar/tileX, v0.1.0, cloned to references/tileX, not versioned) on the same problem.

Three numbers per method: time to the first pointing, total running time (both wall clock, one core), and the covered probability of the final plan,
evaluated the same way for all (union of the discs, no double counting, at the pointings that are above 20 deg of altitude at their start time: tilepy's zenith cut of 70 deg).
Run in the astro environment from the repository root:
    python tools/compareTileX.py A      # LST configuration of tilepy: 4 tiles of 2.5 deg radius, 20 min each
    python tools/compareTileX.py B      # small field of view: 30 tiles of 0.5 deg radius, 60 s each, slews paid
The GA is tileX's own code (population, mutate, crossover, evolve_population, compute_fitness) with its default operators and fitness weights; the candidate tiles it
chooses from are the pixels of the nside-32 (A) or 64 (B) grid inside the 90% region, written in the tile-file format of tileX (RA, Dec, PGW).

### `visible(longitude, latitude, time_)`

True when the direction (RA, Dec in degrees) is above 20 deg of altitude at La Palma at the given time (tilepy's zenith cut of 70 deg).

### `scoreOfChromosome(chromosome)`

The common metric: union coverage of the visible genes and the slew-paid duration of the plan under v0's slew model.

## `tools/compareTilepy.py`

Compares tilepy's own pointings (from tools/runTilepy.py) with v0's re-implementation of its greedy rule, slot by slot.

For every observation slot: candidates are the pixels of the reduced grid (nside 256) inside the 90% region that are above the horizon cut
(zenith < maxZenith) at the slot time; the best one is the pixel whose disc of radius FOV holds most of the not yet covered probability (taken on the
nside 512 grid); its disc is then marked covered. Run in the astro environment from the repository root:
    python tools/compareTilepy.py banana

### `coverage(choice)`

Probability of the union of the chosen tiles' discs (no double counting): Σ_i p_i [pixel i in at least one disc], with [·] the indicator function.

### `coordinateAscent(choice)`

Joint choice of one tile per slot by coordinate ascent: for each slot in turn, replace its tile by the visible candidate that adds most to the union of the
other slots' tiles, and repeat until no slot changes. Each step can only raise the covered probability, so it ends at a local optimum.
Input and output: list of candidate indices, one per slot.

## `tools/exportFigures.py`

Export the key figures of the executed notebooks to docs/figures, for the README.

Run it from anywhere after executing the notebooks of v0/ (the figures are the notebooks' own outputs):

    python tools/exportFigures.py

The committed notebooks have no outputs (nbstripout), so this reads the working copies that were executed. A figure whose notebook has not been
executed is skipped with a message. Re-export and commit the figures only when the results change in a way worth showing.

### `cellImages(notebookPath, marker)`

The PNG images (bytes) of the first code cell of the notebook whose source contains marker, or an empty list.

### `main()`

Write every selected figure that exists in the executed notebooks, and report the ones that do not.

## `tools/runTilepy.py`

Runs tilepy itself on a synthetic map and prints its pointings, for comparison with v0/tilingUtils.py.

Needs the separate environment with tilepy (.venv, see README). Usage from the repository root:
    .venv/bin/python tools/runTilepy.py banana "2026-03-01 21:00:00" 2D
It writes the map to the scratch folder given by $TMPDIR (or /tmp) and the tilepy output under output/ (git-ignored).

## `tools/runTilepyRanking.py`

Runs tilepy's own ordering functions (Ranking_Space and Ranking_Space_AI, tilepy/include/RankingObservationTimes.py) on a pointing file and compares
the result with v0's re-implementations (tilingUtils.tilepyRankingOrder and tilepyClusterOrder), tile by tile.

The pointing file is made from v0's greedy tiles in tilepy's format (RA[deg] DEC[deg] PGW). tilepy only calls these functions for space observatories whose
orbit it can propagate (Swift, HST...), and that path needs a live orbit and Earth-occultation visibility; calling the two functions directly runs the
same tilepy code on the same input without that machinery. Needs the separate environment (.venv). From the repository root:
    .venv/bin/python tools/runTilepyRanking.py banana 0.5 40 0.9 0.2
Arguments: map kind, tile radius (deg), number of tiles, alphaR, betaR.

### `indicesOf(table)`

Position of each ranked tile in v0's list, found from its coordinates.

## `tests/test_v0.py`

Regression tests for v0. Run with: python -m pytest tests  (or python tests/test_v0.py).

### `test_skymapAreaAndNormalisation()`

Each example map sums to 1 and its 90% credible area is within 2% of the requested one.

### `test_tspHeuristicAgainstExact()`

On 20 random sets of 10 points, the local search path is within 5% of the exact Held-Karp path.

### `test_tspKeepsStartAndVisitsAll()`

The solver starts at point 0 and visits each of 30 points exactly once.

### `test_orderingsCoverTheSameProbability()`

All orderings of one tile set cover the same probability, and the TSP order is not longer than the selection order.

### `test_slewTimeIsZeroWithoutMoveAndMonotonic()`

The slew time is 0 for no move and grows with the separation.

### `test_budgetPlansRespectTheBudgetAndAwareIsNotWorse()`

Both budgeted plans end inside the budget, and the slew-aware plan covers at least as much as the greedy one.

### `test_figureOfMeritBudgetAndWeight()`

The figure of merit counts only the tiles inside the budget and applies the time weight.

### `test_iteratedSearchNearExact()`

On 10 random sets of 13 points, the iterated search (100 iterations) is within 2% of the exact path.

### `test_tilepyRankingOrders()`

tilepy's ranking with zero weights is the probability order, and both tilepy orderings are permutations of the tiles.

### `test_latencyOrdering()`

The latency search keeps the start, does not worsen the latency, is within 5% of brute force on 8 tiles, and with equal slews returns decreasing weight.
