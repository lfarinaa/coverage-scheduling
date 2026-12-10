# Manual

Every function, with its formula, inputs, outputs and units, is listed in the [API reference](API.md), generated from the docstrings.
The results so far are in [RESULTS.md](RESULTS.md), the physical inputs and their sources in [PARAMETERS.md](../PARAMETERS.md).

## Setup

Two Python environments are used:

- the **main environment** (Python 3.12, the packages of [requirements.txt](../requirements.txt): numpy, scipy, healpy, numba, matplotlib, astropy for the comparison
  scripts, nbclient for the notebooks) runs `v0/`, the notebooks, the tests and the comparison with tileX;
- a **separate virtual environment** `.venv` (git-ignored) holds tilepy 3.0.8 itself, with `pandas<3`, because tilepy pins older numpy, scipy and matplotlib
  than the main environment, and tilepy 3.0.8 calls a pandas argument removed in pandas 3.

```bash
python -m venv .venv && .venv/bin/pip install "tilepy==3.0.8" "pandas<3"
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

Every planner returns the tile centres as unit vectors (shape (n, 3), in visiting order), the time at the end of each exposure in s, and the probability each
tile adds. `plotUtils.toLonLat(centers)` gives right ascension and declination in degrees.

| Function | What it does |
|---|---|
| `tl.greedyTiles(probability, radius, count)` | tilepy's greedy selection of a fixed number of tiles, no time model |
| `tl.tilepyPlan(probability, telescope, budget)` | tilepy's greedy rule run inside a time budget, slews paid |
| `tl.slewAwarePlan(probability, telescope, budget)` | selection by gain per second, then the best of the shortest-path and minimum-latency orders |
| `tl.rasterPlan(probability, telescope)` | the raster scan of the Athena papers (square tiles) |
| `tl.orderingsOfASet(probability, centers, telescope)` | four visiting orders of a fixed set (selection order, nearest neighbour, shortest path, snake) |
| `tl.tilepyRankingOrder`, `tl.tilepyClusterOrder` | tilepy's own reorderings for space observatories (`Ranking_Space`, `Ranking_Space_AI`) |
| `tsp.solve(distance, iterations)` | shortest open path from point 0 (nearest neighbour, 2-opt, Or-opt, iterated local search) |
| `tsp.latencySearch(slew, weights, order, exposure)` | minimum-latency order (heavy tiles early) |

Options of the planners:

| Option | Meaning | Default |
|---|---|---|
| `candidateNside` | HEALPix resolution of the candidate tile centres (nside 32: 1.8 deg spacing; 64: 0.9 deg; 128: 0.46 deg). Use a spacing below the tile radius | 32 |
| `solverIterations` | iterations of the iterated local search for the shortest path | 100 |
| `passes` | rounds of fill-then-reorder in `slewAwarePlan` | 4 |
| `square` (in `Telescope`) | square tile with sides along RA and Dec, half side `fieldOfViewRadius` (the Athena Wide Field Imager) | False |

## Notebooks

| Notebook | Content | Run time (cold, then with `cache/` filled) |
|---|---|---|
| [v0/slewAwareTiling.ipynb](../v0/slewAwareTiling.ipynb) | order against selection, the gain against slew speed, the tour solver against the exact optimum | 51 s, 34 s |
| [v0/athenaWfi.ipynb](../v0/athenaWfi.ipynb) | Athena WFI on 10 deg² maps: raster, probability order and slew-aware plan over 3 days | 35 s, 27 s |

The notebooks are edited in place and executed in place from the repository root (`jupyter nbconvert --to notebook --execute --inplace <notebook>`, or any
runner built on nbclient); the run must exit 0. Every computation cell is followed by cells that only draw or print its numbers, so a figure is restyled and rerun in
seconds. Plans are cached in `cache/` (git-ignored) by `v0/cacheUtils.py`, keyed by their arguments and by the code of `v0/`'s physics modules without docstrings
and comments: changing a planner recomputes, editing a docstring does not. Delete `cache/` to start afresh. The committed notebooks have no outputs (nbstripout);
`python tools/exportFigures.py` copies the README figures from executed notebooks to `docs/figures/`.

## Comparison scripts

| Script | Environment | What it does |
|---|---|---|
| [tools/runTilepy.py](../tools/runTilepy.py) `banana "2026-03-18 20:00:00" 2D` | `.venv` | runs tilepy's `GetSchedule` with the LST configuration on a synthetic map; output in `output/` |
| [tools/compareTilepy.py](../tools/compareTilepy.py) `banana` | main | reproduces tilepy's pointings slot by slot with v0's rule, and a joint choice of the tiles at the same slots |
| [tools/runTilepyRanking.py](../tools/runTilepyRanking.py) `banana 0.5 40 0.9 0.2` | `.venv` | runs tilepy's `Ranking_Space` and `Ranking_Space_AI` on v0's tiles and compares with v0's versions |
| [tools/compareTileX.py](../tools/compareTileX.py) `A` | main | runs the genetic algorithm of tileX (cloned to `references/tileX`) and v0 on the same map |

## Conventions

- Every number in the code carries its source: a physical constant, a bibliography key of [references/bibliography.bib](../references/bibliography.bib), a link, or the word "Placeholder".
- camelCase names, no unit suffixes; units are stated in comments and docstrings. Angles in degrees at the interfaces, times in s, probabilities per pixel summing to 1.
- Formulas live in the `*Utils.py` modules of `v0/`, each documented in its docstring with every symbol's meaning and units.

## Plot conventions

Defined once in [v0/plotStyle.py](../v0/plotStyle.py), which every notebook imports. Line styles mark where a method comes from: solid for tilepy's own rules,
dashed for this project's methods, dotted for naive references.

| Method | Colour | Line style |
|---|---|---|
| tilepy greedy order | tab:blue | solid |
| tilepy ranking (`Ranking_Space`) | tab:cyan | solid |
| tilepy clustering (`Ranking_Space_AI`) | tab:purple | solid |
| TSP (shortest open path) | tab:orange | dashed |
| v0 slew-aware plan | tab:red | dashed |
| v0 joint choice | tab:green | dashed |
| nearest neighbour | tab:olive | dotted |
| raster scan | tab:gray | dotted |

| Quantity drawn as an image | Colormap |
|---|---|
| probability density (per deg²) | viridis |

Tours and start markers drawn on the probability map use `#0000ff` and `#4c1800`, two colours chosen to differ from every colour of viridis, also for readers with colour-vision deficiencies.
