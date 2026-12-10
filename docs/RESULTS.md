# Results

All maps are synthetic (`v0/skymapUtils.py`) and the slew rates are placeholders unless a source is given in [PARAMETERS.md](../PARAMETERS.md).
The numbers come from the notebooks of `v0/` and the scripts of `tools/` named in each section.

## On a small field of view, the selection of the tiles matters more than their order

Banana map of 1000 deg² (90% credible area), tiles of 0.5 deg radius, 60 s per tile, slew 1 deg/s with 0.1 deg/s² acceleration (placeholders), from
[v0/slewAwareTiling.ipynb](../v0/slewAwareTiling.ipynb).

- **Order of a fixed set.** For the 40 tiles of tilepy's greedy selection, the shortest open path takes 2662 s against 3019 s in selection order (12% less time).
  Nearest neighbour (2678 s), a snake raster (2672 s) and tilepy's own ranking (2680 s) are within 1% of it on this thin strip. All orders cover the same probability,
  so the gain is bounded by the slew time.
- **Selection inside a time budget.** With 3 h and the slews on the clock, the slew-aware plan (best gain per second from the current tile) covers 0.282 against 0.239
  for tilepy's greedy rule (+18%, 163 tiles against 134): the greedy rule hops across the map to the next best tile, the slew-aware plan walks along the strip.
  The gain grows as the slews get slower: +9% at 4 deg/s, +12% at 2, +18% at 1, +28% at 0.5 and +41% at 0.25 deg/s.
- **For tilepy's Large-Sized Telescope (LST) configuration** (2.5 deg radius, 20 min tiles, 4 tiles) the slews are 0.4% of the time and the order does not matter.
- **Solver.** Nearest neighbour with 2-opt and Or-opt is within 7.5% of the exact path (Held-Karp) on random sets of 10 to 15 points (worst of 30); with 100 iterations of
  iterated local search the worst case is 1.0%, at 4 ms for 30 points and 55 ms for 100.
- **Compute time.** The slew-aware plan of 163 tiles takes 3.5 s on one core (tilepy's rule 0.08 s); the minimum-latency search over the final set dominates.
  It is below 0.3 s for the 20 to 30 tiles of the Athena case.

## v0 reproduces tilepy's LST pointings; choosing the tiles jointly covers 4 to 5% more

tilepy 3.0.8 itself was run ([tools/runTilepy.py](../tools/runTilepy.py)) on the synthetic banana (1000 deg²) and compact (50 deg²) maps with its LST configuration
(2D algorithm, La Palma, event on 2026-03-18 at 20:00 UTC, near new moon), and [tools/compareTilepy.py](../tools/compareTilepy.py) re-implements its rule slot by slot:
the 90% region on the nside 256 grid, a zenith cut of 70 deg at each slot time, a disc of 2.5 deg on the nside 512 grid, the best uncovered probability per slot.

- **Reproduction.** All 4 pointings of both maps agree to 0.000 deg, and the covered probabilities agree (banana 0.1498; compact 0.9033 in tilepy, 0.9032 in v0).
  So v0's greedy rule is tilepy's rule for the 2D mode. The other modes (galaxy catalogue, several observatories) are not checked.
- **tilepy finds no tiling for the 5000 deg² ring**: no tile reaches its `minProbcut` of 0.02.
- **Joint choice.** Choosing the 4 tiles together for the same 4 slot times, each visible at its own slot (coordinate ascent from the greedy choice and 20 random starts),
  covers 0.1551 on the banana (+3.6%) and 0.9521 on the compact map (+5.4%). Greedy maximum coverage is only guaranteed to reach $1 - 1/e$ of the optimum
  [nemhauser1978]; on the compact blob four overlapping discs placed together cover more than taking the best disc first. This gain needs no slew model.
  It is checked against tilepy's own pointings on two synthetic maps only; tilepy's other constraints (the zenith weighting, `maxRuns`) are not yet in the joint search.

## Athena WFI: which tiles come first matters, their order does not

From [v0/athenaWfi.ipynb](../v0/athenaWfi.ipynb): square tiles of 0.4 deg² (the Wide Field Imager), 1e4 s per tile, target-of-opportunity delay 4 h, slew 1 deg/min
[nandra2013athena], on synthetic 10 deg² maps: a compact blob and an arc about 20 deg long. The raster is a snake over a lattice of tiles that touch the 90% region.

| Map | Plan | P(1 d) | P(2 d) | P(3 d) |
|---|---|---|---|---|
| compact | raster | 0.117 | 0.465 | 0.734 |
| | tilepy greedy order | 0.423 | 0.656 | 0.789 |
| | v0 slew-aware | 0.423 | 0.656 | 0.789 |
| arc | raster | 0.025 | 0.067 | 0.149 |
| | tilepy greedy order | 0.231 | 0.433 | 0.576 |
| | v0 slew-aware | 0.231 | 0.431 | 0.589 |

- A slew of about 0.6 deg at 1 deg/min takes about 40 s against 1e4 s of exposure, so the order of the tiles changes nothing; the slew-aware plan equals the probability order.
- Against the raster, the probability-ordered plan covers 3.6 times more by day 1 on the compact map and 9 times more on the arc. This is a property of a peaked map:
  on the uniform map that the Athena papers assume, the raster order would not matter.
- A dead time per tile is a constant per tile and changes no ranking. With the 30 min per tile that [ronchini2022perspectives] assume, the probability order covers
  0.743 by day 3 against 0.655 for the raster (compact map).
- Planning takes 0.2 to 0.4 s per plan on one core.

## tilepy 3.0.8 does have non-greedy ordering, but not a TSP, and not for ground telescopes (2026-10-14)

Checked the installed 3.0.8 code, the releases, pull requests and branches of the repository, and the two tilepy papers ([arXiv 2508.07824](https://arxiv.org/abs/2508.07824), [arXiv 2601.18668](https://arxiv.org/abs/2601.18668)).
No TSP, 2-opt or slew-time optimisation exists in the code or in any branch. What exists is an optional last stage, "observation planner", for **space** observatories (switched on by `doRank`, with weights `alphaR` and `betaR` in the configuration):

- **`Ranking_Space`:** reorders the already selected pointings. Start at the highest probability, then always take the remaining pointing with the lowest `alphaR * d/dMax - betaR * p/pMax`, with d the distance to the last one
  (flat in RA and Dec degrees, no cos dec factor, normalised by the largest distance among those left at that step). It is a nearest-neighbour rule with a probability penalty. `alphaR = betaR = 0` (the default) keeps the probability order.
- **`Ranking_Space_AI`:** agglomerative clustering of the pointings (distance threshold 1 deg on RA and Dec, scikit-learn defaults), then pointings by decreasing probability inside each cluster. The cluster order is the arbitrary label order.
- **Not changed:** the selection of the tiles stays greedy, there is no time budget, no exposure and no slew-time model (the distance is an angle). Both papers list "Travelling Salesman style slew-minimisation (possibly AI aided)" as **future work** ([arXiv 2601.18668](https://arxiv.org/abs/2601.18668)).
- **Open issue 68** of the repository is about the order of observatories in a multi-observatory run, not about tiles.

v0 re-implements both orderings (`tilepyRankingOrder`, `tilepyClusterOrderFromCoordinates`) from the code, and `tools/runTilepyRanking.py` runs **tilepy's own functions** (`Ranking_Space`, `Ranking_Space_AI`) on the
same tiles and compares: the orders are identical in 11 of 12 runs (the other differs at an exact tie between two distances, slew 278.9 s against 278.5 s). Running the whole space scheduler was tried first with the
Swift configuration (the only shipped space configuration with `doRank`, as in the paper's Fig. 5), but it needs a live orbit and Earth-occultation visibility and returned no tiles for the synthetic maps
(the tiles seen at any moment of the window are dropped), so the two ranking functions are called directly on a pointing file in tilepy's format. That is the same code on the same input.

Slew time of the same 40 greedy tiles (placeholder telescope, 1 deg/s, 0.1 deg/s^2), from tilepy's own output:

| Case | probability order | tilepy ranking, config values (0.9, 0.2) | tilepy ranking (1, 0) | tilepy clustering | TSP (v0) |
|---|---|---|---|---|---|
| banana, 0.5 deg radius | 619 s | 279 s | 279 s | 569 s | 262 s |
| compact, 0.5 deg radius | 414 s | 265 s | 245 s | 338 s | 234 s |
| banana, 2.5 deg radius | 1553 s | 647 s | 551 s | 1382 s | 524 s |

- tilepy's ranking with the Swift configuration weights (`alphaR` 0.9, `betaR` 0.2) cuts the slew time by 40 to 55% against the probability order, and ends within 6 to 24% of the TSP tour; with a distance weight only (1, 0) within 5 to 8%.
  The clustering variant gains 8 to 18%, and its result depends on rounding at the 1e-15 level (grid pointings have equal distances): the same tiles in memory and read back from the text file were labelled differently (606 s against 569 s).
- So for **ordering a fixed set** tilepy already has most of what a TSP gives. What it lacks, and what v0 adds: a real slew time instead of an angle, the time budget, and **the selection of tiles that knows about the slews** (+18% covered probability at 1 deg/s). Also not covered by tilepy: the CTA slots.
- **tilepy 3.0.8 bug found:** `Ranking_Space` and `Ranking_Space_AI` call `pandas.read_csv(..., delim_whitespace=True)`, removed in pandas 3.0 (installed by default today), so `doRank` crashes with a `TypeError`. The comparison environment uses `pandas<3`.
- The ranking only runs for space observatories with a TLE orbit. Athena at L2 has none, so tilepy as shipped cannot rank Athena pointings at all.

