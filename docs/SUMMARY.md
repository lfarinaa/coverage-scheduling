# Summary of the results

The schedules of this project are compared with those of [tilepy](https://github.com/astro-transients/tilepy) 3.2.0 for the follow-up of gravitational-wave
alerts. They cover more probability because they choose better tiles and observation slots. Shorter slews help only when the time they save is used for more
tiles. The full tables and methods are in [RESULTS.md](RESULTS.md) and in the notebooks linked
from each section. In the figures, "v0" is the code of this project.

## Cherenkov Telescope Array Observatory (CTAO)

tilepy observes the most probable tile of each 20 min slot, starting with the first dark slot in which a tile passes its cuts. For the Large-Sized Telescope
(LST), choosing the slots together with the tiles was compared with tilepy on ten public alert maps, in 80 cases where tilepy finds tiles.

![tilepy's four tiles on the edge of a rising region, against four tiles chosen with their slots](figures/slotChoiceRisingRegion.png)

The figure shows the largest gain, S191216ap on 2026-03-19. The region is rising, and tilepy (left) spends its four slots on the edge that is already visible,
covering 0.167 of the probability. Starting 80 min later (right) covers 0.365.

Such cases are a minority. The median gain is 0.6% and the mean 9.1%, with more than 10% in 15 of the 80 cases. When tilepy's slots are kept and only the
tiles are chosen jointly, the median gain is 0.5%. In the 32 cases that use later slots, observations start 20 min later (median), and the score does not
count this delay. Issuing tilepy's first pointing at once and choosing the rest jointly keeps a mean gain of 6.2%.

The calculation is in [ctaComparison.ipynb](../v0/ctaComparison.ipynb).

## Telescope limited by its slews

For small tiles and short exposures, slewing takes a significant share of the time. The example telescope has tiles of 0.5 deg radius, 60 s exposures and a
slew speed of 1 deg/s. These are placeholder values, not those of a real instrument. Three public maps are planned for one hour.

![Paths between pointings for tilepy, its ranking, the slew-aware plan and the tileX genetic algorithm](figures/slewLimitedTracks.png)

Each row is one alert, and the line joins the pointings in the order they are observed, from the dot. P is the covered probability.

| Plan | Covered probability, against tilepy | Slewing in 1 h | Pointings in 1 h |
|---|---|---|---|
| tilepy, order of choice | reference | 10.5 to 13 min | 46 to 49 |
| tilepy, with its own ranking | the same | 5 to 6 min | 46 to 49 |
| slew-aware plan (this project) | 7.5% to 13% more | about 5.5 min | 54 |
| tileX genetic algorithm, started from tilepy's plan | 0% to 7% less | 10.5 to 13 min | 46 to 49 |

Reordering tilepy's tiles halves the slewing but adds no probability, because no tiles are added in the time saved. The slew-aware plan uses that time. tileX was
run as released for 10 to 12 min per map, and it optimises a different score, which counts overlapping tiles twice.

The calculation is in [tspAddendum.ipynb](../v0/tspAddendum.ipynb). On a synthetic map with a 3 h budget
([slewAwareTiling.ipynb](../v0/slewAwareTiling.ipynb)), the gain over a model of tilepy's rule falls from 41% at 0.25 deg/s to 9% at 4 deg/s.

## Computing time

![Time spent in each stage by tilepy, tilepy without repeated work and the slew-aware plan](figures/schedulingTime.png)

From the map file to the last pointing, tilepy takes about 40 s on the three maps above and the slew-aware plan about 2 s. Most of tilepy's time goes to work
repeated at every slot: it converts the whole sky to altitudes and sums the probability of every candidate tile again. A variant that keeps these results
takes 2.4 to 2.8 s and gives the same pointings on the three maps and in all 106 cases of the CTAO benchmark. The difference in speed therefore comes from the
repeated work, not from the way the tiles are chosen.

The calculation is in [schedulingTime.ipynb](../v0/schedulingTime.ipynb).

## Athena Wide Field Imager

The Athena papers tile a region of 10 deg² in a raster, with exposures of 10⁴ s. The figure compares the raster with plans that observe the most probable tiles
first, on two synthetic maps.

![Covered probability against time for a compact region and an arc](figures/athenaCoverage.png)

After 3 days, the most probable tiles first cover 0.79 against 0.73 for the raster on the compact map, and 0.58 against 0.15 on the arc. Slews take 0.4% of the
time, so accounting for them changes little. These numbers assume a response time of 4 h, from the 2013 proposal. NewAthena requires 12 h
([Cruise et al. 2025](https://arxiv.org/abs/2501.03100)), which leaves less time for tiles within the 3 days.

The calculation is in [athenaWfi.ipynb](../v0/athenaWfi.ipynb), and the next steps are in the [work plan](ATHENA_PLAN.md).

## Limitations

- The score is the covered probability. It counts neither the fading of the source nor the change of sensitivity with zenith angle.
- The slew-limited comparison uses a placeholder telescope and three maps.
- The slew-aware plan checks the altitude once, at the start. This is enough for the one-hour plans above, but not for a whole night.
