# UberTilepy

### Follow-up plans for gravitational-wave alerts that know what a slew costs

<p align="center">
  <img src="docs/figures/slewAwareVsGreedy.png" alt="Greedy plan against slew-aware plan on a banana-shaped sky map, and covered probability against time" width="950">
</p>

<sub>A 3 h follow-up of a 1000 deg² banana with 0.5 deg tiles of 60 s and a 1 deg/s slew (placeholder telescope). tilepy's greedy rule (left) jumps to the next best
tile wherever it is; the slew-aware plan (middle) walks along the strip and covers 18% more probability in the same time (right).</sub>

> **Status: work in progress, not yet a package.** The planners, the comparisons with tilepy and two notebooks work; the drop-in interface to tilepy is next.

## The idea

[tilepy](https://github.com/astro-transients/tilepy) schedules the follow-up of a gravitational-wave (GW) alert by a telescope with a small field of view: for each
observation slot it takes the tile that covers the most probability not yet covered (greedy maximum coverage). Moving between tiles is free in that model. For a
ground telescope with 20 min tiles that is right; for a small field of view, short exposures or a slow spacecraft, the slews take a real share of the time.

UberTilepy plans with the slews on the clock:

- **selection by gain per second:** the next tile is the one with the most probability per second of exposure plus slew from where the telescope stands;
- **order:** the visiting order is a shortest open path (a travelling-salesman problem, 2-opt, Or-opt and iterated local search) or, when the heavy tiles must come
  early, a minimum-latency order; about 30 tiles are solved in milliseconds on one core;
- **joint choice:** for fixed observation slots, the tiles are chosen together instead of one after the other.

## What it gives

| Case | Result |
|---|---|
| Small field of view, 3 h budget | **+18%** covered probability over tilepy's greedy rule at 1 deg/s, **+41%** at 0.25 deg/s |
| Same tiles, different order | 12% less time: the order alone gains little, the **selection** is what pays |
| Large-Sized Telescope (LST) of the Cherenkov Telescope Array Observatory (CTAO), tilepy's configuration | tilepy's pointings **reproduced exactly**; a joint choice of the 4 tiles covers **4 to 5%** more |
| Athena Wide Field Imager, 10 deg² region | ordering the tiles by probability (tilepy's rule already does) covers **3.6 to 9 times** more by day 1 than the raster scan of the Athena papers; with 1e4 s tiles the slews change nothing |

<p align="center">
  <img src="docs/figures/gainVsSlewSpeed.png" alt="Covered probability in 3 h against slew speed for the greedy and slew-aware plans" width="420">
</p>

Details, caveats and the comparison with tilepy's own reordering for space observatories are in [docs/RESULTS.md](docs/RESULTS.md). The sky maps are synthetic
and most telescope numbers are placeholders, each listed with its status in [PARAMETERS.md](PARAMETERS.md).

## Using it

The planners are plain Python functions (numpy, healpy, numba) in [`v0/`](v0); the [manual](docs/MANUAL.md) shows how to call them and run the notebooks,
and the [API reference](docs/API.md) gives every function with its formula. The results are in two executable notebooks,
[slewAwareTiling](v0/slewAwareTiling.ipynb) and [athenaWfi](v0/athenaWfi.ipynb).

---

<sub>Comments, real sky maps and telescope parameters are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and [ROADMAP.md](ROADMAP.md).</sub>
