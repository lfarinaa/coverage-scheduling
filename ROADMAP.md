# Roadmap

- [x] Synthetic GW map generator (compact, banana, ring) with a target 90% area.
- [x] tilepy-like greedy baseline, slew model, four orderings, open-path TSP solvers with an exact check.
- [x] LST field of view from the tilepy configuration (2.5 deg radius, 20 min tiles, 4 runs). Athena X-IFU (5 arcmin) and WFI (40 x 40 arcmin) still to verify against the NewAthena papers.
- [x] Replicate tilepy for the LST: tilepy itself run in `.venv` on the synthetic maps, v0's re-implementation agrees on every pointing.
- [x] CTA benchmark of tilepy 3.2.0 itself on 10 public LVK maps and 13 start times, against joint choices of the tiles and of the slots (`v0/ctaUtils.py`,
      `v0/ctaComparison.ipynb`); tilepy's output is the reference, none of its rules is re-implemented.
- [ ] CTA: count the delay of later slots (a fading counterpart) and the LST's sensitivity against zenith angle in the score; compare with a published CTAO
      result (tile count and covered probability for a given map); add the galaxy-catalogue (3D) mode.
- [ ] Time to the first pointing: issue the first tile within about 1 s (tilepy's level) without losing the joint gain, for example by computing the joint choice
      for the first slot on a coarse grid; build the candidate discs once per alert and reuse them across slots and telescopes.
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
- [ ] Athena with single and repeated visits, following [docs/ATHENA_PLAN.md](docs/ATHENA_PLAN.md): WFI sensitivity from the 2026 response files, jet light curves,
      a single pass (stage A), then visits spread over months (stage B).
- [ ] Revisits: a merger that predates the radiation by months to a year, a time-dependent probability map (the localisation grows with
      the source ageing and the instrument sensitivity changes), and a plan over many visits.
- [ ] Speed: single core well below 1 s for the full plan, measured from the map file. The addendum profile (docs/RESULTS.md) puts 0.6 s in reading and
      regridding the map, 0.65 s in the astropy altitude cut over every pixel and 0.3 s in building the candidate discs (a Python loop over about 50,000
      discs), against 0.1 to 0.3 s for the search. In that order: compute the altitudes from one rotation per moment
      (`timingUtils.altitudesByRotation`, 0.05 s, within 0.35 arcmin of astropy), which also makes a check at every pointing affordable; build the candidate discs in one vectorised or compiled pass; take the candidate centres from a credible region (for example 99%) instead of every pixel that holds probability, which
      covers 14% to 33% of the sky on the addendum maps; read the multi-order (MOC) maps that LVK distributes, which hold far
      fewer pixels. A C or C++ port for on-board use comes after these, once a profile shows the remaining time in the search.
- [ ] Use established solvers instead of the hand-written ones where they meet the time budget: OR-Tools or LKH (elkai) for the tour, and a check of the joint
      choices against an exact integer program (OR-Tools CP-SAT) on small cases.
- [x] Check what tilepy offers beyond greedy: reordering only (nearest-neighbour-like ranking and clustering for space observatories), no TSP.
- [x] Compare with the genetic algorithm of tileX on the three metrics; redone on public maps where slews matter, also seeded with tilepy's plan (`v0/tspAddendum.ipynb`). Open: larger populations and longer runs, a vectorised fitness for speed.
- [ ] Drop-in package: same inputs and outputs as tilepy's `PGWinFoV` (astropy Table of time, RA, Dec, PGW, ...), tested in a separate
      environment where tilepy is installed.
