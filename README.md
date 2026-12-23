# coverage-scheduling

Scheduling of follow-up observations of gravitational-wave alerts, with joint choices of tiles and observation slots compared against tilepy.

<p align="center">
  <img src="docs/figures/slotChoiceRisingRegion.png" alt="tilepy's four LST tiles on the edge of a rising region, against four tiles chosen with their slots" width="950">
</p>

<sub>The public map of S191216ap planned for the CTAO LST on the night of 2026-03-19. tilepy 3.2.0 (left) starts as soon as a tile passes its cuts and observes
the edge of the region in all four 20 min slots while the region rises. The dashed lines are the 20 deg altitude limit at the start of each slot. When the slots
are chosen together with the tiles (right), observations start 80 min later and cover 0.365 of the probability instead of 0.167.</sub>

The code is research code and not yet a package. All comparisons use public sky maps and run tilepy itself.

## Method

[tilepy](https://github.com/astro-transients/tilepy) schedules the follow-up of a gravitational-wave (GW) alert by a telescope whose field of view is much
smaller than the localisation. In each observation slot it observes the tile that covers the most probability not yet covered (greedy maximum coverage),
starting with the first dark slot in which such a tile passes its cuts. This project computes alternative schedules and compares them with tilepy's own output.
For the Cherenkov Telescope Array Observatory (CTAO), the tiles are chosen jointly on tilepy's slots, or the slots are chosen together with the tiles, so as to
maximise the probability of their union. For a telescope whose slews take a significant fraction of the time, the next tile is the one with the most
probability per second of exposure and slew.

## Results

| Case | Result |
|---|---|
| CTAO Large-Sized Telescope (LST), tilepy's configuration, 10 public alert maps at 13 start times (80 cases with tiles) | tiles chosen jointly on tilepy's slots: median +0.5%, mean +1.6%. Slots and tiles chosen jointly: more than +10% in 15 cases, up to +118%, and +5.4% summed over all cases |
| tilepy's first pointing issued at once (1.8 s), the rest chosen jointly | mean +6.2% |
| Slew-limited telescope (0.5 deg tiles, 60 s, finite acceleration), 3 public maps, 1 h | slew-aware plan: 7.5% to 13% more than tilepy, with slewing cut from 18% to 22% of the hour to 9% and 54 pointings instead of 46 to 49. Reordering tilepy's tiles also cuts the slewing but adds no coverage |
| Time from the map file to the plan, same case, one core | slew-aware plan in about 2 s against 37 to 43 s for tilepy; first pointing in about 1.5 s against 2.5 to 2.9 s. Most of tilepy's time is work repeated at every slot: without it, tilepy gives the same pointings in 2.4 to 2.8 s |
| Same case, tileX genetic algorithm (as released, minutes per run) | 52% to 87% less than tilepy from random plans, 0% to 7% less when started from tilepy's plan |

<p align="center">
  <img src="docs/figures/ctaGains.png" alt="Joint choice of slots and tiles against tilepy, and the distribution of gains over 80 cases" width="850">
</p>

The [summary with figures](docs/SUMMARY.md) goes through the results of every notebook in a few minutes. The details and limitations, including the delay of later slots and the use of covered probability as the score, are given in [docs/RESULTS.md](docs/RESULTS.md)
and in three executable notebooks, [ctaComparison](v0/ctaComparison.ipynb), [tspAddendum](v0/tspAddendum.ipynb) and
[schedulingTime](v0/schedulingTime.ipynb). Telescope numbers without a source are
marked as placeholders in [PARAMETERS.md](PARAMETERS.md).

## Usage

The planners are Python functions (numpy, healpy, numba, astropy) in [`v0/`](v0), and tilepy runs in its own environment. The [manual](docs/MANUAL.md) describes
the setup, the scripts and the notebooks, and the [API reference](docs/API.md) lists every function with its formula.

## Data and credits

The sky maps are public alerts of the LIGO, Virgo and KAGRA collaborations, obtained from [GraceDB](https://gracedb.ligo.org) (see the
[LVK public alerts user guide](https://emfollow.docs.ligo.org/userguide/)). tilepy and tileX are run from their authors' released code.

---

<sub>Comments, real telescope parameters and test cases are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and [ROADMAP.md](ROADMAP.md).</sub>
