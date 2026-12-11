# coverage-scheduling

### Joint choices of tiles and observation slots improve on tilepy's schedules for gravitational-wave follow-up

<p align="center">
  <img src="docs/figures/slotChoiceRisingRegion.png" alt="tilepy's four LST tiles on the edge of a rising region, against four tiles chosen with their slots" width="950">
</p>

<sub>The public map of S191216ap planned for the CTAO LST on the night of 2026-03-19. tilepy 3.2.0 (left) starts as soon as a tile clears its cut and spends its
four 20 min runs on the edge of the region as it rises; the dashed lines are the 20 deg altitude limit at the start of each slot. Choosing the slots together with
the tiles (right) starts 80 min later and covers 0.365 of the probability instead of 0.167.</sub>

> **Status: work in progress.** The comparisons run on public maps with tilepy itself; the code is research code, not yet a package.

## The idea

[tilepy](https://github.com/astro-transients/tilepy) schedules the follow-up of a gravitational-wave (GW) alert by a telescope with a field of view much
smaller than the localisation. In each observation slot it takes the tile that covers the most probability not yet covered (greedy maximum coverage), starting
with the first dark slots in which such a tile clears its cuts. This project measures how much two other choices recover, always against tilepy's own output:

- **joint choices:** the tiles chosen together for tilepy's slots, and the slots chosen together with the tiles, maximising the probability of their union;
- **selection that pays for slews:** for a telescope whose slews take a real share of the time, the next tile is the one with the most probability per second of
  exposure plus slew.

## Results

| Case | Result |
|---|---|
| CTAO Large-Sized Telescope (LST), tilepy's configuration, 10 public alert maps on 13 nights (80 cases with tiles) | choosing the 4 tiles jointly on tilepy's slots gains little (median +0.5%, mean +1.6%); **choosing the slots too gains above 10% in 15 cases, up to +118%**, when tilepy spends its runs on a rising region; +5.4% summed over all cases |
| Issuing tilepy's first pointing at once (1.8 s), then choosing the rest | keeps most of the gain (mean +6.2%) |
| Slew-limited telescope (0.5 deg tiles, 60 s, accelerating mount), 3 public maps, 1 h | the slew-aware plan covers **7.5% to 13% more** than tilepy's plan; reordering tilepy's tiles (its own ranking, or a shortest path) saves 5 to 8 min of slewing but no coverage |
| Same case, tileX's genetic algorithm (as shipped, minutes per run) | 52% to 87% less from random plans, 0% to 7% less when seeded with tilepy's plan |

<p align="center">
  <img src="docs/figures/ctaGains.png" alt="Joint choice of slots and tiles against tilepy, and the distribution of gains over 80 cases" width="850">
</p>

Details and caveats (the delay of later slots, the score being covered probability) are in [docs/RESULTS.md](docs/RESULTS.md) and in the two executable notebooks,
[ctaComparison](v0/ctaComparison.ipynb) and [tspAddendum](v0/tspAddendum.ipynb). Telescope numbers without a source are marked as placeholders in
[PARAMETERS.md](PARAMETERS.md).

## Using it

The planners are Python functions (numpy, healpy, numba, astropy) in [`v0/`](v0); tilepy runs in its own environment. The [manual](docs/MANUAL.md) explains the
setup, the scripts and the notebooks, and the [API reference](docs/API.md) gives every function with its formula.

## Data and credits

The sky maps are the public alerts of the LIGO, Virgo and KAGRA collaborations, from [GraceDB](https://gracedb.ligo.org) (see the
[LVK public alerts user guide](https://emfollow.docs.ligo.org/userguide/)). tilepy and tileX are run as published, by their authors' code.

---

<sub>Comments, real telescope parameters and test cases are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md) and [ROADMAP.md](ROADMAP.md).</sub>
