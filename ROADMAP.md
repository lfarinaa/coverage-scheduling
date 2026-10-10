# Roadmap

- [x] Synthetic GW map generator (compact, banana, ring) with a target 90% area.
- [x] tilepy-like greedy baseline, slew model, four orderings, open-path TSP solvers with an exact check.
- [ ] Check typical fields of view for CTA (LST, MST, SST) and Athena (X-IFU, WFI) against the papers and the tilepy configuration.
- [ ] Replicate a published tilepy result for CTA (tile count and covered probability for a given map), with the same constraints
      (zenith, darkness) or a documented simplification.
- [ ] Show how much the TSP order gains over greedy order and over a snake raster, as a function of field of view, tile count and the
      ratio of slew to exposure time. Cumulative probability against time, not just the total.
- [ ] Orienteering selection: choose the tiles knowing the slews (greedy by gain per unit time, then local search that swaps tiles), so that
      the tile set differs from tilepy's.
- [ ] Athena: small field of view, space telescope (no night, but Earth and Sun constraints and a slew model), compare with the raster scan
      of the Athena white papers (to find).
- [ ] Revisits: a merger that predates the radiation by months to a year, a time-dependent probability map (the localisation grows with
      the source ageing and the instrument sensitivity changes), and a plan over many visits.
- [ ] Speed: single core well below 1 s for the full plan, measured; consider a numba-free or C-portable version for on-board use.
- [ ] Drop-in package: same inputs and outputs as tilepy's `PGWinFoV` (astropy Table of time, RA, Dec, PGW, ...), tested in a separate
      environment where tilepy is installed.
