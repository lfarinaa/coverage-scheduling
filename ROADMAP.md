# Roadmap

- [x] Synthetic GW map generator (compact, banana, ring) with a target 90% area.
- [x] tilepy-like greedy baseline, slew model, four orderings, open-path TSP solvers with an exact check.
- [x] LST field of view from the tilepy configuration (2.5 deg radius, 20 min tiles, 4 runs). Athena X-IFU (5 arcmin) and WFI (40 x 40 arcmin) still to verify against the NewAthena papers.
- [x] Replicate tilepy for the LST: tilepy itself run in `.venv` on the synthetic maps, v0's re-implementation agrees on every pointing.
- [ ] Joint tile choice for the LST (+4 to 5%, tools/compareTilepy.py) as a proper module with visibility per slot, tested against tilepy's output, and shown in a
      CTA notebook (the comparison with tilepy runs only as scripts today); then a published CTA result (tile count and covered probability for a given map), with the
      same constraints (zenith, darkness) or a documented simplification. Benchmark on several event times and maps, not two.
- [x] Executable notebooks `v0/slewAwareTiling.ipynb` and `v0/athenaWfi.ipynb`, with plans cached by their inputs.
- [ ] Show how much the TSP order gains over greedy order and over a snake raster, as a function of field of view, tile count and the
      ratio of slew to exposure time. Cumulative probability against time, not just the total.
- [x] Orienteering selection, first version: gain per second from the current position, TSP reorder, refill (`slewAwarePlan`).
- [ ] Orienteering selection, better: local search that swaps tiles, and check against an exact or CP-SAT solution on small cases (ortools is in `.venv`).
- [ ] Time budget of `slewAwarePlan` at 100+ tiles is seconds (3.5 s for 163 tiles, of which the minimum-latency search over the final set is most), against the 1 s goal:
      profile, make the latency moves incremental (O(1) per move instead of recomputing the sum), cut iterations.
- [x] Athena WFI: 10 deg2 maps, 0.4 deg2 square tiles, 1e4 s, slew 1 deg/min and 30 min dead time: the order is irrelevant, which tile first is what matters.
- [ ] Athena X-IFU on a refined region or a galaxy list: needs its own exposure and use case (open decision).
- [ ] Time-weighted figure of merit for a fading afterglow (`figureOfMerit(timeWeight=...)`), and the minimum-latency order inside it.
- [ ] Athena: small field of view, space telescope (no night, but Earth and Sun constraints and a slew model), compare with the raster scan
      of the Athena white papers (to find).
- [ ] Revisits: a merger that predates the radiation by months to a year, a time-dependent probability map (the localisation grows with
      the source ageing and the instrument sensitivity changes), and a plan over many visits.
- [ ] Speed: single core well below 1 s for the full plan, measured; consider a numba-free or C-portable version for on-board use.
- [x] Check what tilepy offers beyond greedy: reordering only (nearest-neighbour-like ranking and clustering for space observatories), no TSP.
- [x] Run tilepy's own ranking functions on the same tiles (`tools/runTilepyRanking.py`): identical order in 11 of 12 runs.
- [x] Compare with the genetic algorithm of mseglar's tileX on the three metrics. Open: tileX seeded with tilepy's tiles (its intended use), larger populations, a vectorised fitness for speed.
- [ ] Drop-in package: same inputs and outputs as tilepy's `PGWinFoV` (astropy Table of time, RA, Dec, PGW, ...), tested in a separate
      environment where tilepy is installed.
