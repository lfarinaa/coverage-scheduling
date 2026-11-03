# Results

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

