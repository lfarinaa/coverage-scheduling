# Results

The comparisons with tilepy run tilepy 3.2.0 itself on public sky maps from LIGO-Virgo-KAGRA (LVK) alerts, and no part of tilepy is re-implemented. The two
older studies in the last sections use synthetic maps (`v0/skymapUtils.py`) and this project's model of tilepy's greedy rule. Telescope numbers without a
source are placeholders and are listed in [PARAMETERS.md](../PARAMETERS.md). Each section names the notebook that computes it.

## CTAO LST schedules

These results come from [v0/ctaComparison.ipynb](../v0/ctaComparison.ipynb). tilepy 3.2.0 plans the follow-up with the Large-Sized Telescope (LST) of the
Cherenkov Telescope Array Observatory (CTAO), using its own `FollowupParameters_LST.ini` in 2D mode: 4 slots of 20 min, discs of 2.5 deg radius, a zenith cut
of 70 deg and a minimum of 0.02 of probability per tile. It is run on 106 cases, built from ten public alert maps (`bayestar`, 90% areas from 38 to 24,000 deg²),
each planned at its trigger time and on the 12 new-moon nights of 2026. tilepy finds tiles in 80 cases. The two maps larger than 5000 deg² get none, because no
LST tile reaches 0.02 on them. Every plan is scored by the probability of the union of its tiles on tilepy's high-resolution grid. The score that this project
gives to tilepy's own tiles equals the probabilities tilepy prints, to their four decimals, in all 80 cases.

| Plan | Median gain over tilepy | Mean gain | Cases above +10% | Largest | Summed over 80 cases |
|---|---|---|---|---|---|
| tilepy 3.2.0 | | | | | 26.56 |
| tiles chosen jointly, on tilepy's slots | +0.5% | +1.6% | 2 | +17% | 26.93 |
| tilepy's first pointing kept, then slots and tiles chosen jointly | +0.1% | +6.2% | 13 | +85% | 27.51 |
| slots and tiles chosen jointly | +0.6% | +9.1% | 15 | +118% | 28.00 |

On tilepy's own slots, its greedy tiles come close to the best joint choice. The gain exceeds 5% in 6 cases, mostly when the region sets during the night and
the joint plan starts on the part that sets first. The joint tiles cover less in the first slot (0.127 against 0.139 for tilepy on average).

The choice of slots has a larger effect. tilepy starts in the first dark slot in which a tile passes its cuts. When the region is rising, only its edge is
visible in those slots, and all four observations are spent on it. On S191216ap (2026-03-19) tilepy covers 0.167, while four later slots chosen with their tiles
cover 0.365. In the 32 cases where the joint plan uses later slots, its first slot starts 20 min after tilepy's (median) and its slots 25 min later on average.
The score does not account for this delay, which matters for a fading counterpart, or for the dependence of the LST sensitivity on zenith angle, which favours
waiting for a rising region.

tilepy issues its first pointing in 1.8 s (median, maximum 28 s). Issuing it at once and choosing the rest jointly loses 0.6% of the probability of the joint
plan on the same slots, and 2% of that of the plan with free slots, on average. The rest of the schedule can be computed during the first 20 min slot.

The joint searches are local searches (coordinate ascent with random perturbations), so their values are lower bounds on the best plans. tilepy 3.0.8 gave the
same pointings in every case; between the two versions, the 2D scheduler changed only by optional user-defined constraints.

## Slew-limited telescope

These results come from [v0/tspAddendum.ipynb](../v0/tspAddendum.ipynb). The telescope is a placeholder whose slews take a significant fraction of the time
(discs of 0.5 deg, 60 s per pointing, 1 deg/s cruise speed with 0.1 deg/s² acceleration), located at La Palma. Three public maps are planned on the night when
each is highest, with a budget of 1 h. tilepy 3.2.0 is run with this telescope (1 min slots, no minimum probability per tile), and its tiles are timed with the
same slew model as the other plans. Scores are summed on a grid of nside 1024.

| Map (90% area) | tilepy greedy | tilepy ranking | shortest path | v0 slew-aware | tileX GA, random | tileX GA, seeded |
|---|---|---|---|---|---|---|
| S191216ap (300 deg²) | 0.248 | 0.248 | 0.248 | 0.280 (+13%) | 0.119 | 0.241 |
| S240422ed (403 deg²) | 0.237 | 0.237 | 0.237 | 0.255 (+7.5%) | 0.109 | 0.221 |
| S200115j (908 deg²) | 0.177 | 0.177 | 0.177 | 0.193 (+9.2%) | 0.023 | 0.177 |

The gain comes from the selection of tiles. tilepy's greedy order spends 10.5 to 13 min of the hour slewing (18% to 22% of the budget), because it goes to the
next most probable tile wherever that tile is. The slew-aware plan moves along the region, slews for about 5.5 min (9%) and fits 54 pointings in the hour
against tilepy's 46 to 49. Reordering a fixed set of tiles adds no coverage. tilepy's own `Ranking_Space` (with the weights of its Swift configuration) and a
shortest-path order bring the slewing down to 5 to 6 min, but they observe the same tiles and do not use the time they save.

The genetic algorithm (GA) of tileX (v0.1.0 as released, 20 plans, 30 generations, 10 to 14 min per run on one core) covers 52% to 87% less than tilepy from
random plans, and 0% to 7% less when started from tilepy's plan. Its fitness counts overlapping discs separately and weights them by time, which is a different
objective from the covered probability.

The time to compute the plans is measured from the map file to the pointings, on one core, as the median of three runs. tilepy, scheduling only the 46 to 49
tiles that are used, takes 37 to 43 s for the plan and 2.5 to 2.9 s for its first pointing. The slew-aware plan takes 1.6 to 2.0 s for the plan (20 to 27
times faster) and 1.4 to 1.7 s for its first pointing, on its own grids (map nside 256, candidate centres nside 128). The two sets of grids are described in section 1 of the notebook. tilepy sums probability at nside 512 (the
resolution of the public maps) and takes its candidate centres from the 90% credible region at nside 256, 5,700 to 17,300 of them. v0 on its own grids sums at
nside 256 and takes candidate centres at nside 128 over every pixel that holds probability, 28,000 to 65,000 of them. Built on tilepy's grids (nside 512 and 256),
the v0 plan covers at most 1% more probability (0.283, 0.255 and 0.193 against 0.280, 0.255 and 0.193), and it takes 4 to 6.6 s, still 6 to 11 times faster
than tilepy for the plan but slower for the first pointing. Most of its time is spent before the search: reading and
regridding the map take about 0.6 s, and the altitude cut over every pixel with astropy 0.65 s (2.8 s on nside 512), while selection and ordering take 0.1 to
0.3 s. tileX has a first pointing only when its run ends.

## Computing time of tilepy

These results come from [v0/schedulingTime.ipynb](../v0/schedulingTime.ipynb). On the three maps of the slew-limited telescope, tilepy 3.2.0 takes 36 to 45 s
from the map file to the last of its 46 to 49 pointings (one core, median of three runs). Altitudes take 71% to 81% of it: at every slot `ZenithAngleCut`
converts the 786,432 pixels of the whole sky with astropy, to decide whether the probability above 20 deg reaches `minProbcut`. Summing the probability in
every candidate disc again at each slot takes another 13% to 25%.

`tools/tilepyWithoutRepeats.py` runs tilepy with these two steps replaced by versions that reuse what has not changed. The answer of the altitude test is taken
from the candidates alone when they suffice, and a disc is summed again only when a new tile can overlap it.

| Map (90% area) | tilepy | tilepy without repeated work | v0 slew-aware, own grids | v0 slew-aware, tilepy's grids |
|---|---|---|---|---|
| S191216ap (300 deg²) | 35.7 s | 2.4 s | 1.8 s | 6.5 s |
| S240422ed (403 deg²) | 40.4 s | 2.4 s | 2.0 s | 6.6 s |
| S200115j (908 deg²) | 44.6 s | 2.8 s | 1.6 s | 4.0 s |

The pointings are the same in the three cases and in all 106 cases of the CTAO benchmark (80 with tiles). The time advantage of the slew-aware plan over tilepy therefore comes
from this repeated work, not from its choice of tiles. With the LST configuration on one night, the variant is 4 to 10 times faster when tilepy goes through
24 to 28 slots, and about 2 times faster when the first four slots are used. For well-localised events, whose public maps come at nside 1024 or 2048, reading
and regridding the map take 9 to 21 s and dominate in both.

The altitude of a pixel can be computed from one rotation per moment, which includes precession, nutation and the rotation of the Earth. It agrees with astropy
to 0.35 arcmin and takes 0.05 s for the whole sky at nside 256, against 0.5 s. Leaving out precession gives errors of 17 to 23 arcmin in 2026.

## Tile reordering in tilepy

This section is based on the code of tilepy 3.2.0, its releases and the two tilepy papers ([arXiv 2508.07824](https://arxiv.org/abs/2508.07824),
[arXiv 2601.18668](https://arxiv.org/abs/2601.18668)). tilepy has no travelling-salesman (TSP) solver or slew-time optimisation, and the papers list
"Travelling Salesman style slew-minimisation (possibly AI aided)" as future work. It does have an optional final stage for space observatories, enabled by
`doRank`, which reorders the selected pointings in one of two ways.

`Ranking_Space` starts at the most probable pointing and then takes the remaining pointing with the lowest value of `alphaR * d/dMax - betaR * p/pMax`, where d is
the flat (RA, Dec) distance to the last pointing and p its probability, both normalised over the pointings left. This is a nearest-neighbour rule with a
probability term. `Ranking_Space_AI` groups the pointings by agglomerative clustering with a 1 deg threshold and visits them cluster by cluster.

In both cases the selection of the pointings stays greedy, and there is no time budget, exposure or slew-time model. The ranking runs only for space
observatories with a two-line-element (TLE) orbit, so it cannot rank the pointings of a mission at the second Lagrange point (L2) such as Athena. In tilepy
3.2.0 both functions call `pandas.read_csv(..., delim_whitespace=True)`, an argument removed in pandas 3, so `doRank` fails with pandas 3. The environment used
here pins `pandas<3`.

## Tile order and selection on synthetic maps

These results come from [v0/slewAwareTiling.ipynb](../v0/slewAwareTiling.ipynb). The map is a synthetic banana of 1000 deg², with tiles of 0.5 deg radius,
60 s per tile and slews at 1 deg/s with 0.1 deg/s² acceleration (placeholders). The greedy plans use this project's model of tilepy's rule.

For a fixed set of 40 greedy tiles, the shortest open path takes 2662 s against 3019 s in selection order, 12% less. Nearest neighbour (2678 s) and a snake
raster (2672 s) come within 1% of it on this thin strip. All orders cover the same probability, so the gain is limited to the slew time.

Within a 3 h budget, the slew-aware plan covers 0.282 against 0.239 for the greedy model (+18%). The gain grows as the slews get slower: +9% at 4 deg/s, +12% at
2 deg/s, +18% at 1 deg/s, +28% at 0.5 deg/s and +41% at 0.25 deg/s. With the LST's 20 min tiles the slews take 0.4% of the time and the order has no effect.

Nearest neighbour followed by 2-opt and Or-opt comes within 7.5% of the exact shortest path (Held-Karp) on random sets of 10 to 15 points. With 100 iterations
of iterated local search the worst case is 1.0%, at 4 ms for 30 points and 55 ms for 100 points. The slew-aware plan of 163 tiles takes 3.5 s on one core.

## Athena WFI on synthetic maps

These results come from [v0/athenaWfi.ipynb](../v0/athenaWfi.ipynb). The Wide Field Imager (WFI) has square tiles of 0.4 deg², observed for 1e4 s each, with a
target-of-opportunity delay of 4 h and slews at 1 deg/min [nandra2013athena]. The maps are synthetic, with 90% areas of 10 deg² (a compact blob and an arc about
20 deg long). The raster is a snake over a lattice of tiles that touch the 90% region.

| Map | Plan | P(1 d) | P(2 d) | P(3 d) |
|---|---|---|---|---|
| compact | raster | 0.117 | 0.465 | 0.734 |
| | greedy (probability order) | 0.423 | 0.656 | 0.789 |
| | v0 slew-aware | 0.423 | 0.656 | 0.789 |
| arc | raster | 0.025 | 0.067 | 0.149 |
| | greedy (probability order) | 0.231 | 0.433 | 0.576 |
| | v0 slew-aware | 0.231 | 0.431 | 0.589 |

A slew of about 0.6 deg at 1 deg/min takes about 40 s against 1e4 s of exposure, so the order of the tiles has no effect. Compared with the raster, the
probability-ordered plan covers 3.6 times more by day 1 on the compact map and 9 times more on the arc. This follows from the maps being peaked; on the uniform
map that the Athena papers assume, the raster order would make no difference. A dead time per tile adds the same constant to every tile and changes no ranking.
With the 30 min per tile that [ronchini2022perspectives] assume, the probability order covers 0.743 by day 3 against 0.655 for the raster (compact map).
