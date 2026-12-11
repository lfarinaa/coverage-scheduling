# Results

The comparisons with tilepy run tilepy 3.2.0 itself on public sky maps of the LIGO-Virgo-KAGRA (LVK) alerts; no part of tilepy is re-implemented. The older studies
of the last two sections use synthetic maps (`v0/skymapUtils.py`) and v0's model of tilepy's greedy rule. Telescope numbers without a source are placeholders,
listed in [PARAMETERS.md](../PARAMETERS.md). Each section names the notebook that computes it.

## Choosing the slots as well as the tiles covers more than tilepy's LST schedules

From [v0/ctaComparison.ipynb](../v0/ctaComparison.ipynb). tilepy 3.2.0 plans the follow-up with the Large-Sized Telescope (LST) of the Cherenkov Telescope Array
Observatory (CTAO), with its own `FollowupParameters_LST.ini` (2D mode): 4 slots of 20 min, discs of 2.5 deg, a zenith cut of 70 deg and a minimum of 0.02 of
probability per tile. It is run on 106 cases: ten public alert maps (`bayestar`, 90% areas from 38 to 24,000 deg²), each at its trigger time and on the 12 new-moon
nights of 2026. tilepy finds tiles in 80 cases; the two maps above 5000 deg² get none (no LST tile reaches 0.02). Every plan is scored by the probability of the
union of its tiles on tilepy's high-resolution grid; v0's score of tilepy's own tiles equals the probabilities tilepy prints, to their 4 decimals, in all 80 cases.

| Plan | Median gain over tilepy | Mean gain | Cases above +10% | Largest | Summed over 80 cases |
|---|---|---|---|---|---|
| tilepy 3.2.0 | | | | | 26.56 |
| tiles chosen jointly, on tilepy's slots | +0.5% | +1.6% | 2 | +17% | 26.93 |
| tilepy's first pointing kept, then slots and tiles chosen jointly | +0.1% | +6.2% | 13 | +85% | 27.51 |
| slots and tiles chosen jointly | +0.6% | +9.1% | 15 | +118% | 28.00 |

- **On tilepy's own slots its greedy tiles are close to the best joint choice.** The gain is above 5% in 6 cases; it is largest when the region sets during the
  night, where the joint plan starts on the part that sets first. The joint tiles give up some probability in the first slot (0.127 against tilepy's 0.139 on average).
- **tilepy loses most through the choice of slots.** It starts in the first dark slots in which a tile clears its cuts. When the region is rising, those slots see
  only its edge, and its 4 runs are spent there: on S191216ap (2026-03-19) tilepy covers 0.167, while 4 later slots chosen with their tiles cover 0.365.
- **The gain costs time.** In the 32 cases where the free plan uses later slots, its first slot comes 20 min later (median) and its slots 25 min later on average.
  The score does not count that delay, which matters for a fading counterpart, nor the LST's sensitivity against zenith angle, which favours waiting for a rising region.
- **First pointing.** tilepy issues its first pointing in 1.8 s (median; largest 28 s). Issuing it at once and choosing the rest jointly loses 0.6% of the
  same-slot joint value and 2% of the free plan's value on average; the rest can be computed during the first 20 min slot.
- The joint searches are local searches (coordinate ascent with perturbations); their values are lower bounds of the best plans. tilepy 3.0.8 gave the same
  pointings in every case: between the two versions the 2D path changed only by optional user-defined constraints.

## The slew-aware plan covers more than tilepy's plan for a slew-limited telescope

From [v0/tspAddendum.ipynb](../v0/tspAddendum.ipynb). A placeholder telescope whose slews take a real share of the time (discs of 0.5 deg, 60 s per pointing, 1 deg/s
cruise with 0.1 deg/s² acceleration), at La Palma, on three public maps on the night each is highest, with a budget of 1 h. tilepy 3.2.0 is run itself with this
telescope (1 min slots, no minimum probability per tile) and its tiles are timed with the same slew model. Scores are summed on a grid of nside 1024.

| Map (90% area) | tilepy greedy | tilepy ranking | shortest path | v0 slew-aware | tileX GA, random | tileX GA, seeded |
|---|---|---|---|---|---|---|
| S191216ap (300 deg²) | 0.248 | 0.248 | 0.248 | 0.280 (+13%) | 0.119 | 0.241 |
| S240422ed (403 deg²) | 0.237 | 0.237 | 0.237 | 0.255 (+7.5%) | 0.109 | 0.221 |
| S200115j (908 deg²) | 0.177 | 0.177 | 0.177 | 0.193 (+9.2%) | 0.023 | 0.177 |

- **Selection that pays for the slews is what gains**: the slew-aware plan walks along the region, while tilepy's greedy plan hops to the next best tile.
- **Reordering a fixed set gains no coverage**: tilepy's own `Ranking_Space` (weights of its Swift configuration) and a shortest-path order cut the slewing from 10 to
  13 min to about 5 min, but cover the same tiles and cannot use the time they free.
- **tileX's genetic algorithm** (v0.1.0 as shipped, 20 plans, 30 generations, 11 to 14 min per run on one core) covers 52% to 87% less from random plans, and 0% to 7%
  less when seeded with tilepy's plan; its fitness counts overlapping discs separately and weights them by time, a different objective from the covered probability.
- First pointing: tilepy under 0.8 s, the slew-aware plan under 0.4 s; tileX only when its run ends.

## tilepy reorders tiles only for space observatories and has no TSP solver

Checked in the code of tilepy 3.2.0, its releases and the two tilepy papers ([arXiv 2508.07824](https://arxiv.org/abs/2508.07824),
[arXiv 2601.18668](https://arxiv.org/abs/2601.18668)). No travelling-salesman (TSP) or slew-time optimisation exists; the papers list "Travelling Salesman style
slew-minimisation (possibly AI aided)" as future work. What exists is an optional last stage for space observatories, switched on by `doRank`:

- `Ranking_Space` reorders the selected pointings: start at the most probable, then take the remaining pointing with the lowest `alphaR * d/dMax - betaR * p/pMax`,
  with d the flat (RA, Dec) distance to the last pointing and p its probability, both normalised over the pointings left. It is a nearest-neighbour rule with a
  probability term.
- `Ranking_Space_AI` clusters the pointings (agglomerative clustering, 1 deg threshold) and visits them cluster by cluster.
- The selection stays greedy; there is no time budget, exposure or slew-time model. The ranking runs only for space observatories with a two-line-element (TLE) orbit,
  so it cannot rank pointings of a mission at L2 such as Athena.
- In tilepy 3.2.0 both functions call `pandas.read_csv(..., delim_whitespace=True)`, an argument removed in pandas 3, so `doRank` fails with pandas 3; the
  environment used here pins `pandas<3`.

## Selection matters more than order for a small field of view (synthetic maps)

From [v0/slewAwareTiling.ipynb](../v0/slewAwareTiling.ipynb): a banana map of 1000 deg², tiles of 0.5 deg radius, 60 s per tile, slew 1 deg/s with 0.1 deg/s²
acceleration (placeholders), and v0's model of tilepy's greedy rule.

- **Order of a fixed set.** For 40 greedy tiles the shortest open path takes 2662 s against 3019 s in selection order (12% less); nearest neighbour (2678 s) and a snake
  raster (2672 s) are within 1% of it on this thin strip. All orders cover the same probability, so the gain is bounded by the slew time.
- **Selection inside a 3 h budget.** The slew-aware plan covers 0.282 against 0.239 for the greedy model (+18%). The gain grows as the slews get slower: +9% at
  4 deg/s, +12% at 2, +18% at 1, +28% at 0.5 and +41% at 0.25 deg/s.
- **With the LST's 20 min tiles** the slews are 0.4% of the time and the order does not matter.
- **Solver.** Nearest neighbour with 2-opt and Or-opt is within 7.5% of the exact path (Held-Karp) on random sets of 10 to 15 points; with 100 iterations of iterated
  local search the worst case is 1.0%, at 4 ms for 30 points and 55 ms for 100. The slew-aware plan of 163 tiles takes 3.5 s on one core.

## Only the choice of the first tiles matters for the Athena WFI (synthetic maps)

From [v0/athenaWfi.ipynb](../v0/athenaWfi.ipynb): square tiles of 0.4 deg² (the Wide Field Imager), 1e4 s per tile, target-of-opportunity delay 4 h, slew 1 deg/min
[nandra2013athena], on synthetic 10 deg² maps (a compact blob and an arc about 20 deg long). The raster is a snake over a lattice of tiles that touch the 90% region.

| Map | Plan | P(1 d) | P(2 d) | P(3 d) |
|---|---|---|---|---|
| compact | raster | 0.117 | 0.465 | 0.734 |
| | greedy (probability order) | 0.423 | 0.656 | 0.789 |
| | v0 slew-aware | 0.423 | 0.656 | 0.789 |
| arc | raster | 0.025 | 0.067 | 0.149 |
| | greedy (probability order) | 0.231 | 0.433 | 0.576 |
| | v0 slew-aware | 0.231 | 0.431 | 0.589 |

- A slew of about 0.6 deg at 1 deg/min takes about 40 s against 1e4 s of exposure, so the order of the tiles changes nothing.
- Against the raster, the probability-ordered plan covers 3.6 times more by day 1 on the compact map and 9 times more on the arc, a property of a peaked map: on the
  uniform map that the Athena papers assume, the raster order would not matter.
- A dead time per tile is a constant per tile and changes no ranking. With the 30 min per tile that [ronchini2022perspectives] assume, the probability order covers
  0.743 by day 3 against 0.655 for the raster (compact map).
