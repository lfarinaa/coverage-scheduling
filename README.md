# UberTilepy

> **Status: work in progress, local only (not pushed anywhere).** A drop-in replacement for the path planning of
> [tilepy](https://github.com/astro-transients/tilepy): given a probability sky map (gravitational-wave localisation) and a telescope
> with a small field of view, choose the pointings **and the order of visiting them** so that the detection probability grows as fast
> as possible. Targets: CTA first (to reproduce the published tilepy results), then Athena (small field of view, slews matter), then
> revisits over months to a year.

## The idea

tilepy picks, for each observation slot, the tile that covers the most uncovered probability (greedy maximum coverage) and observes
them in that order, with no cost for moving between tiles. That is the right thing when the slots are fixed by the night and the slew is
small. With a small field of view and a space telescope the slew is a real cost, so the order is a travelling-salesman path from the most
probable tile, and the selection itself becomes an orienteering problem (collect the most probability in a time budget).
About 30 tiles are typical, so simple solvers (nearest neighbour, 2-opt, Or-opt) that run in about a millisecond are enough.

## What tilepy already does about ordering

tilepy 3.0.8 selects tiles greedily and, for space observatories only, can reorder them afterwards (nearest-neighbour-like ranking or clustering, `doRank`).
It has no TSP, no slew-time model and no time budget; its papers list a TSP-style slew minimisation as future work. Details and numbers: [docs/RESULTS.md](docs/RESULTS.md).

## What is where

| | |
|---|---|
| [`v0/skymapUtils.py`](v0/skymapUtils.py) | Synthetic GW maps (product of rings: compact, banana, ring) at a chosen 90% area |
| [`v0/tilingUtils.py`](v0/tilingUtils.py) | tilepy-like greedy selection, slew model (trapezoid in speed), orderings, slew-aware selection under a time budget, figure of merit |
| [`v0/tspUtils.py`](v0/tspUtils.py) | Open-path TSP: nearest neighbour, 2-opt, Or-opt, iterated local search (numba), exact Held-Karp reference |
| [`v0/slewAwareTiling.ipynb`](v0/slewAwareTiling.ipynb) | Executable notebook with the results so far (source in `tools/buildNotebook.py`) |
| [`v0/athenaWfi.ipynb`](v0/athenaWfi.ipynb) | Athena WFI on 10 deg² maps: raster against probability order against slew-aware (source in `tools/buildAthenaNotebook.py`) |
| [`v0/plotUtils.py`](v0/plotUtils.py) | Plot helpers |
| [`tools/compareTileX.py`](tools/compareTileX.py) | Compare v0 with the genetic algorithm of tileX (cloned to `references/tileX`) |
| [`tools/runTilepyRanking.py`](tools/runTilepyRanking.py) | Run tilepy's own ordering functions and compare with v0 |
| [`tools/runTilepy.py`](tools/runTilepy.py), [`tools/compareTilepy.py`](tools/compareTilepy.py) | Run tilepy on a synthetic map (in `.venv`) and compare its pointings with v0's re-implementation and a joint choice |
| [`tests/test_v0.py`](tests/test_v0.py) | Regression tests |
| [`docs/RESULTS.md`](docs/RESULTS.md) | The comparison with tilepy's own ordering |
| [`PARAMETERS.md`](PARAMETERS.md) | Every input, its meaning, source and open decisions |
| [`ROADMAP.md`](ROADMAP.md) | What is planned |

## Quick start

```bash
conda activate astro
python tests/test_v0.py
jupyter nbconvert --to notebook --execute --inplace v0/slewAwareTiling.ipynb   # about 70 s
# tilepy itself lives in a separate environment (.venv, git-ignored): its pins would downgrade scipy and matplotlib in astro
```

Conventions are those of AutoDetOpt: every number carries a source or the word "Placeholder", camelCase names without unit suffixes,
formulas in `*Utils.py` files, a running `FINDINGS.md`.
