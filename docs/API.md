# coverage-scheduling: API reference

Generated from the docstrings by `buildApiReference.py`; do not edit by hand. The user guide is [MANUAL.md](MANUAL.md).

## `v0/addendumUtils.py`

The comparison of the addendum notebook (v0/tspAddendum.ipynb). For a telescope whose slews take a real share of the time, it compares on public sky maps
tilepy's greedy plan and tilepy's own reordering (both from tilepy itself, tools/runTilepySmallFov.py), a shortest-path reordering of the same tiles, v0's
slew-aware plan and tileX's genetic algorithm.

Every method plans pointings of a slew-limited telescope inside the same time budget, and every plan is timed and scored the same way: the pointings are
visited in the method's order, each starting when the previous exposure has ended and the slew to it is done (tilingUtils.timeline), and the score is the
probability of the union of the discs of the pointings that end inside the budget and are above 20 deg of altitude at La Palma (tileXUtils.scorePlan).
tileX chooses start times itself, with gaps of 10 to 30 s whatever the slew; here its pointings keep its order but get the same timing as the others.
The telescope is a placeholder where the slews matter: discs of 0.5 deg radius, 60 s per pointing, a cruise speed of 1 deg/s and an acceleration of 0.1 deg/s².
Units: angles in degrees, times in s. Naming: camelCase, no unit suffixes.

### `readRingMap(path, nside=256)`

A HEALPix sky map file as probability per pixel in RING ordering at the given resolution (healpy reads any ordering and returns RING), summing to 1.

### `darkStartWithMapHigh(probability, dates, location=laPalma, sunAltitude=-18.0, altitude=40.0, step=900.0)`

Start time (timezone-aware UTC datetime) in the dark time of the given nights when the most probability is above `altitude` degrees.

For each date the night from 18:00 to 08:00 UTC the next morning is scanned in steps of `step` s; a time counts when the Sun is below sunAltitude degrees
(astronomical darkness at -18 deg). Output: (best start, probability above the altitude then).

### `visiblePart(probability, moment, location=laPalma, cut=minimumAltitude)`

The map with the pixels below `cut` degrees of altitude at `moment` set to zero (not renormalised): what a planner without a visibility model should
be given, so that it does not choose tiles below the horizon cut. Over a 1 h plan the sky turns by 15 deg, so tiles near the cut can still set.

### `startOffsets(times, exposure)`

Start of each exposure in s from the plan start, from the ends of the exposures (tilingUtils.timeline).

### `tilepyMethods(tilepyRun, telescope=slewLimited)`

The plans built from tilepy's own output (tools/runTilepySmallFov.py): tilepy's greedy tiles in its order, the same tiles in tilepy's Ranking_Space
order, and the same tiles in the order of the shortest open path (tspUtils.solve). Only the tiles of tilepy's plan that fit in the budget once slews are
paid are kept. Input: the loaded tilepy.npz. Output: dictionary name -> plan (RA, Dec in degrees, start offsets in s, wall times to the first pointing
and in all in s, tilepy's for its plans).

### `slewAwareMethod(probability, telescope=slewLimited, candidateNside=128)`

v0's slew-aware plan (tilingUtils.slewAwarePlan) within the budget, as a plan in the format of tilepyMethods. Its first pointing is the candidate with
the largest probability, known once the candidate gains exist.

### `tileXPlan(probability, geneCount, nightStartIso, populationSize, generations, seedPlan=None, seed=0, telescope=slewLimited, candidateNside=128)`

tileX's GA on the candidates of the 90% region (pixel centres of candidateNside), as a plan in the same format as v0Methods, cached by its inputs.

The GA chooses its own start times (kept as tileXOffsets, s from nightStartIso); offsets are the common timing of its pointings in its order. Its first
pointing is known only when the run ends (the plan is the whole chromosome), so firstSeconds equals the total wall time. Also returns the best fitness
per generation (tileX's own score).

### `scoreAll(probability, plans, nightStart, budget, telescope=slewLimited)`

The common score of every plan (tileXUtils.scorePlan) within the budget, plus its slew time in s (constant speed between consecutive pointings).

## `v0/cacheUtils.py`

A disk cache for the long calculations of the notebooks, built on joblib.Memory, so that rerunning a notebook or restyling a figure does not recompute
what is already known.

joblib stores each call in cache/ at the repository root (git-ignored), keyed by the function, its source code and its arguments (arrays by content). It does
not notice changes in the helpers a function calls, so `cached` adds one argument to the key: a fingerprint of the code of the physics modules (skymapUtils,
tilingUtils, tspUtils, ctaUtils, addendumUtils, tileXUtils, each without docstrings and comments) and of the cached function's own file. Changing any of that
code recomputes; editing a docstring or a comment does not. Delete cache/ to start afresh.

### `codeFingerprint(path)`

SHA-256 of the code of a Python file without its docstrings and comments: the dump of its syntax tree with every docstring removed (comments are not
in the tree), so that editing documentation keeps the cached results.

### `cached(function)`

Decorator: function(*arguments, **keywords) is stored by joblib.Memory and read back when the same call is made again with the same code.

The joblib key covers the function's source and its arguments; the fingerprint of the physics modules and of the function's own file (codeFingerprint) is
passed as an extra argument so that changes in the helpers it calls also recompute. It does not cover data read from disk inside the function.

### `timedPlan(plannerName, probability, telescope, *arguments)`

One plan of tilingUtils (plannerName is "tilepyPlan", "slewAwarePlan" or "rasterPlan"), cached, with the wall time it took to compute.

Inputs: the map (probability per pixel), the Telescope, and the planner's remaining positional arguments (budget in s, candidate grid resolution).
Output: (centres, time at the end of each exposure in s, probability added by each tile, compute time in s). A result read from the cache carries the
compute time of the run that made it.

## `v0/ctaUtils.py`

Tile choice for a ground telescope with fixed observation slots (the CTAO LST case of tilepy): joint choices of the tiles, and of the slots and tiles,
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

### class `SlotProblem()`

One tilepy case: the maps as tilepy uses them, the candidate tiles, their discs, and their visibility at every dark slot.

Built from the tilepy.npz written by tools/runTilepyBenchmark.py. Attributes:
- reduced, highResolution: probability per pixel on the reduced (nside 256) and high-resolution (nside 512) grids, in tilepy's ordering (isNested);
- slots: start times (UTC strings) of all dark slots of the night; tilepySlots, tilepyRa, tilepyDec, tilepyProbability: tilepy's own pointings;
- candidateRa, candidateDec (deg), candidatePixel (index on the reduced grid): the centres of the 90% region, in tilepy's order;
- discs: sparse matrix (candidates x high-resolution pixels), 1 where the pixel is inside the candidate's disc of radius fieldOfViewRadius;
- visible(slot): the candidates above the zenith cut at a slot, computed on demand; slotOpen(slot): tilepy's own zenith-cut test of the slot (saved by the runner);
- tilepyTiles, tilepySlotIndices: tilepy's pointings as candidate indices and slot indices;
- setupSeconds: wall time to load the case and build the discs.

#### `SlotProblem.__init__(self, path)`

Load a case from its tilepy.npz path and build the candidates, discs and visibility.

#### `SlotProblem.visible(self, slotIndex)`

Indices of the candidates above the zenith cut at the start of slot slotIndex (computed once per slot, then kept).

#### `SlotProblem.isVisible(self, slotIndex, candidate)`

True when the candidate is above the zenith cut at the start of slot slotIndex.

#### `SlotProblem.slotOpen(self, slotIndex)`

tilepy's ZenithAngleCut test for slot slotIndex, as tilepy computed it: the probability above the zenith cut, on the reduced map, reaches minProbcut.

#### `SlotProblem.discPixels(self, candidate)`

High-resolution pixel indices inside the disc of one candidate.

#### `SlotProblem.coverage(self, choice)`

Probability of the union of the discs of the chosen candidates (indices), on the high-resolution grid: Σ_i p_i [pixel i in at least one disc].

#### `SlotProblem.addedInOrder(self, choice)`

Probability each chosen candidate adds, in the given order, not counting what earlier ones covered.

### `discMatrix(vectors, nside, radius, isNested)`

Sparse CSR matrix (len(vectors) x 12 nside²) with a 1 for every pixel inside the disc of angular radius `radius` (deg) around each unit vector.

### `slotTime(slot)`

astropy Time (UTC) of a slot start given as an ISO string, with or without a fraction of a second and a time zone.

### `aboveZenithCut(ra, dec, slots, location, maxZenith)`

Boolean array (slots x points): True when the point (RA, Dec in degrees) is above an altitude of 90 - maxZenith degrees at the slot's start time.

### `jointPlan(problem, slotIndices, startChoice, fixedFirst=False, restarts=20, seed=0, timeBudget=None)`

Joint choice of one tile per slot (the given slots) that maximises the probability of the union of their discs, each tile visible at its slot.

Coordinate ascent: for each slot in turn, replace its tile by the visible candidate that adds most to the union of the other slots' tiles,
    j_s = arg max_{j visible at s} Σ_i p_i [i in disc j] [i not in any disc of the other slots],
where p_i is the probability of high-resolution pixel i, [·] the indicator function and arg max the candidate that maximises the sum; repeat until no slot
changes. Every step can only raise the union, so it ends at a local optimum. It runs from startChoice (tilepy's tiles), then from perturbations of the best
plan found (one or two slots moved to a random visible candidate whose disc holds probability), `restarts` times in all, and keeps the best (iterated local
search). With fixedFirst=True the first slot keeps its start tile (a first pointing already committed). timeBudget (s), if given, stops the restarts once
it is spent. Returns (candidate indices, one per slot, in slot order; their union probability; seconds).

### `frontLoaded(problem, slotIndices, choice, fixedFirst=False)`

The same tiles, reassigned to the same slots so that probability arrives as early as possible: among the assignments that keep every tile visible
at its slot, the one with the largest cumulative probability after the first slot, then after the second, and so on (lexicographic order).
With fixedFirst=True the first tile stays in the first slot. Returns the reassigned candidate indices, one per slot. Tries all n! assignments (n ≤ 6).

### `benchmarkCases(mapFolder, startHour='19:00:00', largeArea=5000.0)`

The list of benchmark cases: every public sky map of mapFolder (files <event>_bayestar.fits.gz) at its real trigger time and on the evening of each
2026 new moon at startHour UTC (tilepy then takes the dark slots of the first night after it). The sky map is the same at every date; only which part of
the sky is up at night changes, so the dates sample the visibility. Maps whose 90% area exceeds largeArea (deg²) are run at their trigger time only: no
tile of the LST reaches tilepy's minProbcut on them, and tilepy takes many minutes per case there (it evaluates about 10^5 candidate discs per slot).
Output: list of dictionaries {"name", "map", "startTime", "event", "kind"} (kind is "trigger" or "newMoon"), with map paths as given.

### `credibleAreaOfFile(mapPath, credibility=0.9)`

90% credible area in deg² of a HEALPix sky map file (first column, any ordering): the smallest number of pixels holding that probability, times the pixel area.

### `writeCases(cases, path)`

Write the cases as the JSON list that tools/runTilepyBenchmark.py reads.

### `analyseCase(path, restarts=5)`

Every number the CTAO comparison needs for one case (a tilepy.npz written by tools/runTilepyBenchmark.py).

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

### `fileHash(path)`

SHA-256 of a file's bytes, so that a cached analysis is redone when its input file changes.

### `analyseCaseCached(path, restarts=5)`

analyseCase, cached in cache/ by the content of the case file, the number of restarts and the code of v0 (cacheUtils).

### `freeSlotPlan(problem, slotCount, startSlots, startChoice, restarts=5, seed=0, fixedFirst=False)`

Joint choice of both the slots and the tiles: slotCount distinct slots among all the night's open slots (tilepy's zenith-cut test passes), one visible
tile in each, maximising the probability of the union of the tiles.

Coordinate ascent over (slot, tile) pairs: for each position in turn, replace its pair by the best pair over every open slot not used by the other positions,
    (s, j) = arg max_{s open and unused, j visible at s} Σ_i p_i [i in disc j] [i not in any disc of the other positions],
with the notation of jointPlan; repeat until no position changes, from tilepy's slots and tiles and from `restarts` perturbations of the best plan (one
position moved to a random open slot and a random visible tile weighted by its disc probability). The plan may use later slots than tilepy's, which delays
the observations: the covered probability does not count that cost. With fixedFirst=True the first slot and its tile stay as given (tilepy's first pointing
issued at once) and only the other positions move, among the slots after it. Returns (slot indices sorted in time, their tiles, union probability, seconds).

### Helpers

#### `_cachedAnalysis(relativePath, contentHash, restarts)`

The cached call behind analyseCaseCached: relativePath is relative to the repository root; contentHash only enters the cache key.

## `v0/plotStyle.py`

Plot conventions of the project: one colour and line style per plan or ordering method, one colormap per quantity, used by every notebook and script.

A reader can then identify a method across figures by its look alone. Line styles mark where a method comes from:
- solid: tilepy's own plans (its greedy order and its ranking), the baseline to beat;
- dashed: the methods of this project (shortest path, slew-aware plan, joint choice);
- dotted: naive references (raster scan, nearest neighbour);
- dash-dotted: other published planners (tileX's genetic algorithm).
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

### `drawSlotPlan(axis, probability, extent, tiles, added, altitudeGrid, radius, title, cutAltitude=20.0)`

Draw one plan of the CTAO comparison: the probability map, each tile as a circle of `radius` degrees numbered by its slot, and the zenith-cut line
(altitude cutAltitude degrees) at the start of each slot, dashed, in the colour of that slot's tile. Inputs: the RING map, the extent (deg), the tiles as
(RA, Dec) pairs in slot order, the probability each adds, the output of ctaUtils.altitudeGrids, and a title. RA increases to the left. Returns the image.

### `altitudeGrids(extent, slotTimes, location, shape=(200, 300))`

Altitude in degrees over a longitude-latitude grid at each slot start, for drawing the zenith-cut line of every slot.

Inputs: extent = (lonMin, lonMax, latMin, latMax) in degrees, slot times (ISO strings), the site, the grid shape (rows, columns).
Output: (longitude grid, latitude grid, list of altitude grids, one per slot), all in degrees.

### `ringOrdered(problem)`

The high-resolution map of a SlotProblem in RING ordering, for drawing with plotUtils.

### Helpers

#### `_slotTime(slot)`

astropy Time (UTC) of a slot start given as an ISO string, with or without a fraction of a second and a time zone.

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

## `v0/tileXUtils.py`

Runs the genetic algorithm (GA) of tileX [seglar2025tilex] (https://github.com/mseglar/tileX, v0.1.0, cloned to references/tileX, not versioned) and scores
any plan with one common metric, for the comparison of the addendum notebook (v0/tspAddendum.ipynb).

tileX represents a plan as a chromosome: a list of genes, each a pointing (RA, Dec), a start time and an exposure. Its fitness rewards the probability in a disc
around each pointing, weighted by exp(-t / 2 h) with t the time since the start of the night, and subtracts penalties for slews (1e-3 per second at 2 deg/s),
airmass above 2.5, overlap in time between genes, and pointings below its minimum altitude (50 each). Evolution keeps the best 40% of the plans, two of them
unchanged (elitism), and breeds the rest by one-point crossover and mutations of ±0.2 deg in RA or Dec or ±60 s in start time. All of that is tileX's own code;
this module only builds the initial plans, runs the loop and times it.

The common metric is the one of v0 (tilingUtils.figureOfMerit): the probability of the union of the discs of the pointings that are above the altitude cut at
their start time, with no double counting, inside a time budget measured from the start of the plan.
Units: angles in degrees, times in s or as timezone-aware datetimes. Naming: camelCase, no unit suffixes.

### `tileXModules(minimumAltitude)`

Import tileX and set its minimum altitude (deg) without editing its files: tileX hard-codes 35 deg in is_visible, the comparison uses tilepy's
zenith cut of 70 deg (20 deg of altitude) for every method. Returns (evolve_population, compute_fitness).

### `gene(ra, dec, startTime, exposure, identifier)`

One tileX gene: a pointing in degrees, its start time (timezone-aware datetime) and exposure in s, in tileX's dictionary format.

### `sequentialChromosome(ra, dec, nightStart, exposure, gapRange=(10.0, 30.0), jitter=60.0)`

A chromosome visiting the given pointings in order, as tileX's make_chromosome_from_tiles builds one: each start is the previous end plus a random gap
(gapRange, s), the first start is jittered by up to `jitter` s. Uses Python's random module, as tileX does.

### `runGeneticAlgorithm(probability, radius, candidateRa, candidateDec, geneCount, nightStart, location, exposure, populationSize, generations, seedPlan=None, seed=0, minimumAltitude=20.0)`

Run tileX's GA and return (best chromosome, best fitness per generation, wall time in s).

The initial population is made of plans of geneCount pointings drawn at random from the candidates (tileX's make_population), or, when seedPlan = (ra, dec)
is given, of copies of that plan in its order with tileX's mutation applied to all but the first copy (the use the tileX slides describe: seeding with
tilepy's pointings). probability is a RING-ordered HEALPix map (tileX reads it with nest=False); radius is the disc radius in degrees.

### `altitudes(ra, dec, times, location)`

Altitude in degrees of each pointing (RA, Dec in degrees) at its own time (astropy Time or datetimes).

### `scorePlan(probability, radius, ra, dec, startOffsets, exposure, location, planStart, budget, minimumAltitude=20.0)`

The common metric of a plan: covered probability within the budget, counting only pointings above the altitude cut at their start.

Inputs: the RING map, the disc radius (deg), the pointings (RA, Dec in degrees, in time order), their start times as offsets in s from planStart (a datetime),
the exposure per pointing (s), the site, the budget (s, from planStart) and the altitude cut (deg).
The covered probability is modelled as Σ_i p_i [pixel i in the disc of at least one pointing k with T_k ≤ B and altitude_k > cut], where p_i is the probability
of pixel i, T_k the end of the k-th exposure (offset plus exposure), B the budget and [·] the indicator function.
Output: dictionary with the covered probability, the number of pointings inside the budget, how many of those are below the cut, and the plan duration (s).

## `v0/tilingUtils.py`

Tile selection, slew model, visiting orders and time-budgeted plans for a pointed telescope with a circular or square field of view.

Baseline (tilepy 3.0.8, 2D mode, no galaxy catalogue; tilepy/include/TilingDetermination.py PGWinFoV and PointingTools.py ComputeProbability2D
[seglararroyo2024tilepy]): for every observation slot, centre a disc of the field of view on each candidate pixel, sum the probability not yet covered,
take the best pixel and mark its disc as covered. That is a greedy maximum-coverage selection, and the observation order is the selection order. It ignores
how far the telescope moves between two tiles: for a ground telescope the slots are set by the night and the slew is small against them. For a space
telescope with a small field of view the slews matter.

This module has:
- the greedy selection (greedyTiles, and tilepyPlan with the slews paid inside a time budget);
- the slew model (slewTime, Telescope) and the visiting orders of a fixed tile set (nearest neighbour, the tour of tspUtils, a snake raster);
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

## `v0/timingUtils.py`

Helpers of the notebook on scheduling time (v0/schedulingTime.ipynb): altitudes from one rotation per moment, and the measured stages of each scheduler.

### `zenithDirection(moment, location)`

Unit vector of the zenith of a site at a moment, in the axes of the International Celestial Reference System (ICRS), which RA and Dec refer to.

It is z = Rᵀ n, where
- n is the zenith of the site in Earth-fixed axes, (cos φ cos λ, cos φ sin λ, sin φ), with φ the geodetic latitude and λ the longitude;
- R is the rotation from celestial to Earth-fixed axes at the moment (precession, nutation and the rotation of the Earth), from erfa.c2t06a, the
  International Astronomical Union routine that astropy uses. Polar motion (below 1 arcsec) is set to zero.
Inputs: moment (timezone-aware datetime), location (astropy EarthLocation). Output: array of 3 numbers.

### `altitudesByRotation(vectors, moment, location)`

Altitudes in degrees of directions given as ICRS unit vectors (shape (n, 3)): arcsin(v · z), with z the zenith direction (zenithDirection).
Leaves out aberration and the deflection of light by the Sun, which move a direction by less than 0.4 arcmin.

### `altitudesWithoutPrecession(ra, dec, moment, location)`

Altitudes in degrees from the textbook formula sin h = sin φ sin δ + cos φ cos δ cos(θ + λ - α), with α and δ the catalogue (ICRS) RA and Dec used
as if they referred to the equator of the moment, θ the mean sidereal time at Greenwich, φ and λ the latitude and longitude. For comparison only.

### `tilepyStages(run)`

Seconds per stage (keys of stageLabels) of one tilepy run saved by tools/profileTilepy.py.

### `tilepyFirstPointingSeconds(run)`

Seconds from the map file to the first pointing of a saved tilepy run in which the first slot is used: everything before the slots, plus one slot.

### `v0Stages(run)`

Seconds per stage (keys of stageLabels) of one v0 slew-aware run saved by tools/timeSlewAwareAddendum.py.

### `loadProfiles(root)`

The saved measurements: (addendum profile, LST timings, LST pointing checks, v0 stage timings), from output/ under the repository root (a Path).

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

## `tools/analyseBenchmark.py`

Analyses every tilepy benchmark case (output/benchmark/*/tilepy.npz) with v0/ctaUtils.analyseCaseCached, in parallel, filling cache/ so that the
notebook v0/ctaComparison.ipynb only reads the results. Run in the main environment from the repository root:
    python tools/analyseBenchmark.py [processes]
Three processes by default: a large case holds about 1 GB of disc matrices.

### `analyse(path)`

Analyse one case and return its name, wall time in s, and either 'ok' or the error text.

### `main()`

Analyse all cases found, printing one line per case as it finishes.

## `tools/athenaFeasibility.py`

Feasibility numbers for the Athena plan (docs/ATHENA_PLAN.md): jet afterglow fluxes against Wide Field Imager (WFI) limits, and the value of revisits.

The light curves are those of a jet like the one of GW170817, seen from other angles and distances. Run with the environment that has afterglowpy:
python tools/athenaFeasibility.py (about 40 s on 5 cores). Writes output/athena/feasibility.json.

### `bandFlux(viewingAngle, distance, log10Density=-2.7, band=(0.5, 2.0))`

Energy flux (erg cm^-2 s^-1) in a band (keV) at daysAfterMerger, for a viewing angle (deg) and a luminosity distance (Mpc).

The spectrum is taken as one power law between the two ends of the band. Galactic absorption is not applied.

### `bandFluxOfCase(case)`

bandFlux for one tuple of arguments, for the process pool.

### `limitingFlux(exposure)`

0.5-2 keV flux limit (erg cm^-2 s^-1) after an exposure (ks): power laws between the published points, photon-limited (1/t) below 7 ks.

### `bestVisits(fluxAtVisits, caseWeights, exposurePerTile, visitCount, mustVary)`

Best fixed visit times for a total exposure per tile (ks) shared equally among visitCount visits.

fluxAtVisits has one row per (angle, density) and one column per visitDays. Returns the fraction of mergers that qualify and the days. A merger
qualifies when it exceeds the limit in one visit or, with mustVary, when its flux changes by more than the limit between two visits.

### `main()`

Compute the cross-check with GW170817, the flux grid and the comparison of one, two and three visits.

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

## `tools/profileTilepy.py`

Measures where tilepy's scheduling time goes, and what is left of it without repeated work (read by v0/schedulingTime.ipynb).

Three parts, each written to output/profiling/ (git-ignored):
- addendum.json: the three addendum cases (tools/runTilepySmallFov.py, one run per tile that fits in the 1 h budget). For tilepy as released and for the
  variant of tools/tilepyWithoutRepeats.py: the time of each stage and of each slot, and the pointings. Counts of pixels transformed to horizontal
  coordinates and of discs summed come from a separate run, so that counting does not slow the timed one.
- lstTimes.json: the same two timings with tilepy's LST configuration on one night of the CTAO benchmark, for every map tiled then.
- lstPointings.json: the variant on every case of the CTAO benchmark, compared with the pointings tilepy gave there.
Needs the tilepy environment (.venv) and the outputs of tools/runAddendum.py and tools/runTilepyBenchmark.py. From the repository root:
    .venv/bin/python tools/profileTilepy.py                       # all three parts, about 20 min
    .venv/bin/python tools/profileTilepy.py lstTimes lstPointings # only the parts named

### `stageTimers(record)`

While active, the functions PGWinFoV calls are timed: record[stage] receives one wall time in s per call.

### `workCounters(counts)`

While active, counts["coordinates"] and counts["discs"] add up the coordinates transformed by astropy and the discs summed by tilepy or the variant.

### `schedule(obspar, name, outDir, reuse, record=None, counts=None)`

Read the map and run PGWinFoV once, as released (reuse False) or without repeated work (reuse True).

Output: dictionary with the pointings (ra, dec in degrees, probability, time), the total wall time in s from the map file, and, with a record, the time of
each stage. The time inside PGWinFoV that no stage function accounts for is the regridding of the map plus small bookkeeping ("regrid").

### `samePointings(first, second)`

True when two schedules hold the same tiles, with the same printed probabilities, at the same times.

### `compare(makeParameters, name, outDir, repetitions, count)`

Time tilepy as released and without repeated work on one case (median of the repetitions), with the work counts of one more run when count is True.

### `lstParameters(case, outDir)`

tilepy's LST configuration for one case of the CTAO benchmark.

### `checkLstCase(case)`

Run the variant on one benchmark case and compare with tilepy's saved pointings. Output: (name, number of pointings, same or not, slots tested by rotation and by tilepy).

### `profileAddendum()`

Part addendum.json: time and count the work of both schedulers on the three addendum cases.

### `timeLstNight()`

Part lstTimes.json: time both schedulers on every map of one night of the CTAO benchmark.

### `checkLstPointings()`

Part lstPointings.json: compare the variant with tilepy's saved pointings on every case of the CTAO benchmark.

### `warmUp()`

Make astropy read its Earth-orientation table, and return the wall time in s.

### `benchmarkCases()`

The list of cases of the CTAO benchmark.

### `report(name, comparison)`

Print the two times of a case and whether the pointings agree.

### `main()`

Run the parts named on the command line (default: all) and write their JSON files.

## `tools/runAddendum.py`

Computes everything the addendum notebook (v0/tspAddendum.ipynb) reads, so that the notebook only loads it.

For each map: the night when the map is highest over La Palma (cached), tilepy's own plan and ranking for the slew-limited telescope (tools/runTilepySmallFov.py,
run in the tilepy environment .venv), and tileX's genetic algorithm from random plans and seeded with tilepy's tiles (cached, in parallel).
Run in the main environment from the repository root:
    python tools/runAddendum.py

### `nightOf(event)`

The start time (ISO string) on a 2026 new-moon night when the event's map is highest over La Palma, and the probability above 40 deg then.

### `tilepyRun(event)`

The saved output of tools/runTilepySmallFov.py for one event.

### `tileXArguments(event, seeded)`

The exact arguments of addendumUtils.tileXPlan for one event, shared with the notebook so that both hit the same cache entry.

### `job(arguments)`

One tileX run: (event, seeded). Returns the event, the variant and the wall time in s.

### `main()`

Find the nights, run tilepy in its environment, then the six tileX jobs on three processes.

## `tools/runTilepyBenchmark.py`

Runs tilepy's own 2D scheduler (PGWinFoV, tilepy 3.2.0) on a list of (sky map, start time) cases and saves everything the comparison needs.

For each case it saves, in output/benchmark/<case>/ (git-ignored):
- tilepy.npz: the tilepy version, tilepy's zenith-cut test of every slot (ZenithAngleCut), the probability maps exactly as tilepy uses them (reducedNside and HRnside grids, tilepy's pixel ordering), the start times of every dark
  observation slot tilepy considers (NightDarkObservation, rounded to the second and exact), the centres of the 90% region it tiles (GetRegionPixReduced), its chosen pointings
  (time, RA, Dec, probability), the wall time of PGWinFoV and the wall time to its first pointing alone (maxRuns = 1);
- the files tilepy itself writes.
A case already done is skipped, so the script can be rerun to add cases. Needs the separate environment with tilepy (.venv, see docs/MANUAL.md).
From the repository root:
    .venv/bin/python tools/runTilepyBenchmark.py output/benchmark/cases.json
The case list is a JSON list of {"name", "map", "startTime"} (map path relative to the repository root, start time in UTC, ISO format); the notebook
v0/ctaComparison.ipynb writes it.

### `observationParameters(mapPath, startTime, outDir, name)`

tilepy's ObservationParameters for the LST configuration (references/tilepy/FollowupParameters_LST.ini), 2D algorithm, no plots, no ranking.

### `addExactSlotTimes(target, case)`

Add the slot start times with their fractions of a second (slotsExact, ISO format) to a case saved before they were recorded. tilepy's slots start at
fractional seconds, and the zenith cut of a candidate at the edge of visibility can depend on that fraction. Does nothing when they are already there.

### `runCase(case)`

Run one case and write output/benchmark/<name>/tilepy.npz. Returns the wall time of PGWinFoV in s, or None when the case was already done.

### `main()`

Run every case of the JSON list given on the command line, reporting each one.

## `tools/runTilepySmallFov.py`

Runs tilepy itself for the addendum (v0/tspAddendum.ipynb): its 2D greedy scheduler for a slew-limited telescope, and its own reordering (Ranking_Space).

For each case of a JSON list {"event", "map", "startIso"} (written by tools/runAddendum.py), tilepy 3.2.0 plans with the LST site and visibility of
FollowupParameters_LST.ini, changed only where the addendum's telescope differs: a field of view of 0.5 deg, slots of 1 min, up to 90 runs, and no minimum
probability per tile (minProbcut = 0). Its tiles, in its order, are then timed with the addendum's slew model (addendumUtils.slewLimited) and cut at the 1 h
budget; tilepy's Ranking_Space reorders that set with the weights of its Swift configuration (alphaR = 0.9, betaR = 0.2). Saved in
output/addendum/<event>/tilepy.npz (git-ignored), with tilepy's wall time for the whole plan and for its first pointing alone (maxRuns = 1). Needs the tilepy environment (.venv, see docs/MANUAL.md). From the repository root:
    .venv/bin/python tools/runTilepySmallFov.py output/addendum/cases.json

### `smallFieldParameters(mapPath, startTime, outDir, name)`

tilepy's ObservationParameters: the LST configuration with the addendum's telescope (0.5 deg, 1 min slots, 90 runs, minProbcut 0), 2D, no plots.

### `runCase(case)`

Run tilepy for one case and save its tiles, how many fit in the budget, and tilepy's ranking of those. Skips a case already done.

### `main()`

Run every case of the JSON list given on the command line.

## `tools/tilepyWithoutRepeats.py`

A variant of tilepy's 2D scheduler that skips repeated work, to measure how much of tilepy's time is repetition (v0/schedulingTime.ipynb).

tilepy itself still runs (PGWinFoV, its map reading, its region, its slots). While the context manager withoutRepeats() is active, two of the functions it
calls at every slot are replaced by versions that give the same answer from less work:
- ZenithAngleCut asks whether the probability above the zenith cut reaches minProbcut. The replacement first adds up only the candidate centres (the 90%
  region). When they already reach the threshold the answer is yes, because the rest of the sky can only add probability. Otherwise the altitude of every
  pixel comes from one rotation (timingUtils.altitudesByRotation), which stays within altitudeMargin of astropy's: the probability above the limit plus the
  margin and above the limit minus the margin enclose tilepy's sum. Only when minProbcut falls between the two does tilepy's own function decide.
- ComputeProbability2D sums the uncovered probability in the disc around every visible candidate. The replacement keeps each sum and recomputes it only when
  a newly scheduled disc can overlap it (centres closer than two radii).
Both use the same altitudes of the candidates, computed once per slot with astropy as in tilepy. Dark time only: grey time, user constraints, occultation and
plots are not supported and raise an error. Needs the tilepy environment (.venv).

### class `ReusedWork()`

What is kept between the slots of one PGWinFoV call: the candidate centres, their altitudes at the current slot, and the sum in each disc.

Attributes: ra, dec (deg) and vectors (unit vectors) of the candidates; pixels (their index on the reduced grid); gains (uncovered probability in each
disc, NaN until first needed); covered (True for the high-resolution pixels already observed); discEvaluations (number of discs summed so far);
wholeSkyTests (number of slots decided from the altitude of every pixel by rotation); tilepyTests (number of slots left to tilepy's own function).

#### `ReusedWork.__init__(self)`

Start with no candidates; they are known when tilepy computes its credible region.

#### `ReusedWork.region(self, probability, percentage, nside, scheme)`

tilepy's GetRegionPixReduced, with the centres it returns (RA, Dec in degrees) kept for the later steps.

#### `ReusedWork.candidateAltitudes(self, time, obspar)`

Altitudes in degrees of the candidate centres at a slot start, from astropy, computed once per slot.

#### `ReusedWork.zenithAngleCut(self, probability, isNested, time, obspar)`

Replacement of ZenithAngleCut: (whether the slot is usable, probability per pixel used for the decision). See the module docstring.

#### `ReusedWork.discSum(self, candidate, highResolution, obspar, isNested)`

Uncovered probability inside the disc of one candidate, summed over the pixels in the order tilepy uses, so the result is the same number.

#### `ReusedWork.computeProbability2D(self, obspar, probability, isNested, highResolution, radecs, time, observedPixels, observedPixelsHighResolution, counter, dirName, occultedPixels=None)`

Replacement of ComputeProbability2D: (probability of the best tile, its centre as a SkyCoord or None, the two lists of observed pixels).

### `withoutRepeats()`

While active, one call of tilepy's PGWinFoV uses the replacements above. Yields the ReusedWork of that call; tilepy is restored on exit.

## `tools/timeSlewAwareAddendum.py`

Times v0's slew-aware plan end to end for the addendum cases (v0/tspAddendum.ipynb), from the map file to the plan, stage by stage.

The stages are reading the map file (healpy), regridding it, the altitude cut at the start (astropy, over every pixel), building the candidate discs and their
gains, and the plan itself (selection, shortest path and minimum-latency orders). The first pointing is known once the candidate gains exist. Two sets of
grids are timed: v0's own (map nside 256, candidate centres nside 128, as in the notebook) and tilepy's (map nside 512, candidate centres nside 256). numba
is compiled before timing, each timing is repeated and the median is kept. Run in the main environment from the repository root:
    python tools/timeSlewAwareAddendum.py
Output: output/addendum/timing/v0.json (git-ignored).

### `timedStages(path, start, mapNside, candidateNside)`

Wall time in s of each stage of v0's slew-aware plan for one map file, start time (UTC datetime) and pair of grids, and the number of candidates.

### `main()`

Time every addendum case on both sets of grids and write the median of each stage.

## `tools/timeTilepyAddendum.py`

Times tilepy's 2D scheduler (PGWinFoV, tilepy 3.2.0) end to end for the addendum cases (v0/tspAddendum.ipynb), from the map file to the plan.

The addendum's tilepy run (tools/runTilepySmallFov.py) schedules 90 slots, more than fit in the 1 h budget once slews are paid, and does not time the map
reading. Here each case is timed with the map reading included, for the first pointing alone (maxRuns = 1) and for the plan that is used, with maxRuns equal
to the number of tilepy's tiles that fit in the budget. Each timing is repeated and the median is kept. The pointings are checked against the saved run.
Needs the tilepy environment (.venv, see docs/MANUAL.md). From the repository root, after tools/runAddendum.py:
    .venv/bin/python tools/timeTilepyAddendum.py
Output: output/addendum/timing/tilepy.json (git-ignored).

### `timedRun(case, maxRuns, outDir)`

Wall time in s of reading the map and running PGWinFoV with maxRuns runs, and tilepy's pointings (RA, Dec in degrees).

### `main()`

Time every addendum case and write the medians, the number of runs and whether the pointings match the saved run.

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

### `test_latencyOrdering()`

The latency search keeps the start, does not worsen the latency, is within 5% of brute force on 8 tiles, and with equal slews returns decreasing weight.

### `test_ctaScoringMatchesTilepyAndJointIsNotWorse()`

On a saved tilepy run (skipped when absent), v0's disc sums on tilepy's own tiles give the probabilities tilepy prints (4 decimals), and the joint
choice on tilepy's slots, with or without the first tile fixed, covers at least as much as tilepy's tiles.

### `test_frontLoadedKeepsTilesAndVisibility()`

frontLoaded only reassigns the same tiles to the slots, each visible at its new slot, and never lowers the probability gathered in the first slot.

### `test_scorePlanCountsUnionInsideBudgetAboveCut()`

The common score counts overlapping discs once, ignores pointings that end after the budget, and drops pointings below the altitude cut.

### `test_altitudesByRotationMatchAstropy()`

The altitude from one rotation per moment is within 0.4 arcmin of astropy's over the whole sky, on two dates half a year apart, and the zenith is at 90 deg.
