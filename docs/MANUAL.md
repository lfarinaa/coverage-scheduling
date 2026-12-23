# Manual

Every function, with its formula, inputs, outputs and units, is listed in the [API reference](API.md), generated from the docstrings.
The results so far are in [RESULTS.md](RESULTS.md), the physical inputs and their sources in [PARAMETERS.md](../PARAMETERS.md).

## Setup

The project uses two Python environments. The main environment (Python 3.12, with the packages of [requirements.txt](../requirements.txt)) runs `v0/`,
the notebooks, the tests and tileX. A separate virtual environment, `.venv` (ignored by git), holds tilepy 3.2.0 with `pandas<3`. Installing tilepy in the main
environment would downgrade setuptools and move astropy to version 8, and tilepy 3.2.0's `Ranking_Space` calls a pandas argument that pandas 3 removed. Every
tilepy result in this project comes from tilepy itself, run in this environment, and no part of tilepy is re-implemented.

```bash
python -m venv .venv && .venv/bin/pip install "tilepy==3.2.0" "pandas<3"
sh tools/fetchTilepyConfigs.sh                # tilepy's LST and Swift configurations at the tag v3.2.0, into references/tilepy/ (not versioned)
python tests/test_v0.py                      # about 20 s
git config core.hooksPath .githooks          # once per clone: checks the AI-credit trailers of each commit
```

## Using the planners

```python
import sys; sys.path.insert(0, "v0")
import skymapUtils as su, tilingUtils as tl

probability = su.exampleSkymap("banana", nside=128)               # or a real map: healpy.read_map(path), RING ordering, summing to 1
telescope = tl.Telescope(fieldOfViewRadius=0.5, exposure=60.0, maxRate=1.0, acceleration=0.1)   # deg, s, deg/s, deg/s^2

centers, times, added = tl.slewAwarePlan(probability, telescope, budget=3 * 3600.0, candidateNside=64)
coverage = tl.figureOfMerit(times, added, budget=3 * 3600.0)
```

The map grid is the resolution of the probability array passed in: the planner sums the probability of the pixels inside each tile on that grid. A
0.5 deg disc holds about 14 pixels at nside 256 and 61 at nside 512; `v0/tspAddendum.ipynb` (section 1) compares these grids with tilepy's and shows that the
coarser pair changes the covered probability by at most 1% there.

Every planner returns the tile centres as unit vectors (shape (n, 3), in visiting order), the time at the end of each exposure in s, and the probability each
tile adds. `plotUtils.toLonLat(centers)` gives right ascension and declination in degrees.

| Function | What it does |
|---|---|
| `tl.greedyTiles(probability, radius, count)` | greedy maximum coverage of a fixed number of tiles, no time model (the rule tilepy uses; the comparisons with tilepy use tilepy itself) |
| `tl.tilepyPlan(probability, telescope, budget)` | greedy maximum coverage inside a time budget, slews paid (a model of tilepy's rule, used in the older notebooks) |
| `tl.slewAwarePlan(probability, telescope, budget)` | selection by gain per second, then the best of the shortest-path and minimum-latency orders |
| `tl.rasterPlan(probability, telescope)` | the raster scan of the Athena papers (square tiles) |
| `tl.orderingsOfASet(probability, centers, telescope)` | four visiting orders of a fixed set (selection order, nearest neighbour, shortest path, snake) |
| `tsp.solve(distance, iterations)` | shortest open path from point 0 (nearest neighbour, 2-opt, Or-opt, iterated local search) |
| `tsp.latencySearch(slew, weights, order, exposure)` | minimum-latency order (heavy tiles early) |

Options of the planners:

| Option | Meaning | Default |
|---|---|---|
| `candidateNside` | HEALPix resolution of the candidate tile centres (nside 32: 1.8 deg spacing; 64: 0.9 deg; 128: 0.46 deg). Use a spacing below the tile radius. The candidates are the pixels of this grid that hold more than 1e-9 of the densest pixel's probability, and their neighbours | 32 |
| `solverIterations` | iterations of the iterated local search for the shortest path | 100 |
| `passes` | rounds of fill-then-reorder in `slewAwarePlan` | 4 |
| `square` (in `Telescope`) | square tile with sides along RA and Dec, half side `fieldOfViewRadius` (the Athena Wide Field Imager) | False |

## Notebooks

| Notebook | Content | Run time (cold, then with `cache/` filled) |
|---|---|---|
| [v0/slewAwareTiling.ipynb](../v0/slewAwareTiling.ipynb) | whether the order or the selection of the tiles matters more, how the gain grows as slews get slower, and how close the tour solver comes to the exact optimum | 51 s, 34 s |
| [v0/athenaWfi.ipynb](../v0/athenaWfi.ipynb) | Athena WFI on 10 deg² maps: raster, probability order and slew-aware plan over 3 days | 35 s, 27 s |
| [v0/ctaComparison.ipynb](../v0/ctaComparison.ipynb) | compares tilepy's own LST schedules on public GW maps with a joint choice of the tiles and of the slots, and measures the time to the first pointing | reads `output/benchmark/` and `cache/` (see below) |
| [v0/tspAddendum.ipynb](../v0/tspAddendum.ipynb) | for a telescope whose slews take a real share of the time, compares tilepy's greedy order and ranking, a shortest-path order, the slew-aware plan and tileX's genetic algorithm | reads `cache/` (see below) |
| [v0/schedulingTime.ipynb](../v0/schedulingTime.ipynb) | where the computing time of tilepy and of the slew-aware plan goes: grids, altitudes and disc sums, and tilepy without its repeated work | about 40 s, reads `output/profiling/` and `output/addendum/timing/` (see below) |

The notebooks are edited in place and executed in place from the repository root (`jupyter nbconvert --to notebook --execute --inplace <notebook>`, or any
runner built on nbclient); the run must exit 0. Every computation cell is followed by cells that only draw or print its numbers, so a figure is restyled and rerun in
seconds. Plans are cached in `cache/` (git-ignored) by `v0/cacheUtils.py`, keyed by their arguments and by the code of `v0/`'s physics modules without docstrings
and comments: changing a planner recomputes, editing a docstring does not. Delete `cache/` to start afresh. Committed notebooks are stripped of their outputs (nbstripout), except `ctaComparison.ipynb`, `tspAddendum.ipynb` and `schedulingTime.ipynb`, which keep
them so that GitHub shows their figures and tables (`.gitattributes`; a clone that ran `nbstripout --install` needs the same three lines in `.git/info/attributes`);
`python tools/exportFigures.py` copies the README figures from executed notebooks to `docs/figures/`.

## Comparison scripts

| Script | Environment | What it does |
|---|---|---|
| [tools/fetchTilepyConfigs.sh](../tools/fetchTilepyConfigs.sh) | shell | downloads tilepy's LST and Swift configurations at a release tag |
| [tools/runTilepyBenchmark.py](../tools/runTilepyBenchmark.py) `output/benchmark/cases.json` | `.venv` | runs tilepy's `PGWinFoV` on every case of the CTAO benchmark and saves its pointings, maps, slots, zenith-cut tests and timings |
| [tools/analyseBenchmark.py](../tools/analyseBenchmark.py) | main | computes the joint choices for every benchmark case, in parallel, into `cache/` |
| [tools/runTilepySmallFov.py](../tools/runTilepySmallFov.py) `output/addendum/cases.json` | `.venv` | runs tilepy's `PGWinFoV` and `Ranking_Space` for the addendum's slew-limited telescope |
| [tools/runAddendum.py](../tools/runAddendum.py) | main | finds the addendum's nights, calls `runTilepySmallFov.py`, and runs tileX's genetic algorithm in parallel, into `cache/` |
| [tools/timeTilepyAddendum.py](../tools/timeTilepyAddendum.py) | `.venv` | times tilepy for the addendum cases from the map file to the plan, for the first pointing and for the tiles used |
| [tools/timeSlewAwareAddendum.py](../tools/timeSlewAwareAddendum.py) | main | times the v0 slew-aware plan from the map file, stage by stage, on its own grids and on tilepy's |
| [tools/tilepyWithoutRepeats.py](../tools/tilepyWithoutRepeats.py) | `.venv` | a module, not run directly: replaces two of tilepy's functions while it is active, to skip the work repeated at every slot |
| [tools/profileTilepy.py](../tools/profileTilepy.py) | `.venv` | times tilepy stage by stage, with and without the repeated work, and compares the pointings on every benchmark case (about 20 min), into `output/profiling/` |
| [tools/athenaFeasibility.py](../tools/athenaFeasibility.py) | main, with `afterglowpy` | jet afterglow fluxes against WFI limits and the value of revisits, for [ATHENA_PLAN.md](ATHENA_PLAN.md) (about 30 s), into `output/athena/` |

tileX (v0.1.0) is cloned once into `references/tileX` (not versioned): `git clone https://github.com/mseglar/tileX references/tileX`.

The CTAO benchmark and the addendum use the public sky maps of ten LIGO-Virgo-KAGRA (LVK) alerts, from GraceDB (https://gracedb.ligo.org), downloaded once into
`references/data/gwMaps/` (not versioned). They are the LVK collaborations' public data; see the LVK public alerts user guide (https://emfollow.docs.ligo.org/userguide/).

```bash
for event in S190425z S190510g S190814bv S191216ap S200115j S200224ca S230518h S230529ay S240422ed S250206dm; do
  curl -s -f -o references/data/gwMaps/${event}_bayestar.fits.gz https://gracedb.ligo.org/api/superevents/$event/files/bayestar.fits.gz
done
```

Then, in this order: the first cell block of `v0/ctaComparison.ipynb` writes `output/benchmark/cases.json`; `tools/runTilepyBenchmark.py` runs tilepy on the cases
(about 2 h for 106 cases on one core; rerunning it only adds missing cases); `tools/analyseBenchmark.py` analyses them (about 1 h on three cores); the notebook
then reads the results in seconds. `tools/runAddendum.py` (about 40 min) does the same for the addendum, and the two timing scripts (about 7 min and 1 min) write
`output/addendum/timing/`, which the addendum notebook reads.

## Conventions

- Every number in the code carries its source: a physical constant, a bibliography key of [references/bibliography.bib](../references/bibliography.bib), a link, or the word "Placeholder".
- camelCase names, no unit suffixes; units are stated in comments and docstrings. Angles in degrees at the interfaces, times in s, probabilities per pixel summing to 1.
- Formulas live in the `*Utils.py` modules of `v0/`, each documented in its docstring with every symbol's meaning and units.

## Plot conventions

Defined once in [v0/plotStyle.py](../v0/plotStyle.py), which every notebook imports. Line styles mark where a method comes from: solid for tilepy's own rules,
dashed for this project's methods, dotted for naive references, dash-dotted for other published planners.

| Method | Colour | Line style |
|---|---|---|
| tilepy greedy order | tab:blue | solid |
| tilepy without repeated work | tab:blue | dashed |
| tilepy ranking (`Ranking_Space`) | tab:cyan | solid |
| TSP (shortest open path) | tab:orange | dashed |
| v0 slew-aware plan | tab:red | dashed |
| v0 joint choice (tiles on tilepy's slots) | tab:green | dashed |
| v0 joint slots and tiles | tab:purple | dashed |
| v0 tilepy's first pointing, then joint slots and tiles | tab:pink | dashed |
| tileX GA, random start | tab:brown | dash-dot |
| tileX GA, seeded with tilepy's plan | tab:brown | dash-dot-dot |
| nearest neighbour | tab:olive | dotted |
| raster scan | tab:gray | dotted |

| Quantity drawn as an image or as colour-coded points | Colormap |
|---|---|
| probability density (per deg²) | viridis |
| 90% credible area of a map (deg², log scale) | cividis |

The stages of a schedule in the timing bars use the Set2 palette: reading `#66c2a5`, regridding `#a6d854`, altitudes `#fc8d62`, disc sums `#8da0cb`, selection and
ordering `#e78ac3`, region and dark time `#b3b3b3`.

Tours and start markers drawn on the probability map use `#0000ff` and `#4c1800`, two colours chosen to differ from every colour of viridis, also for readers with colour-vision deficiencies.
