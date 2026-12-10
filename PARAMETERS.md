# Parameters and what they stand for

Every number in the code is a placeholder until a source is listed here. Bibliography keys are in
[references/bibliography.bib](references/bibliography.bib). "To verify" means it came from a search snippet and has not been read in the paper.

| Input | Value now | Stands for | Source / status |
|---|---|---|---|
| LST field of view | 2.5 deg radius | Circular tile of tilepy (`FOV`) | tilepy `examples/config/FollowupParameters_LST.ini` (copy in `references/tilepy/`), same file: tile `duration` 20 min, `maxRuns` 4, `maxZenith` 70 deg. The LST is the CTA case to verify first. MST and SST are not needed for now |
| Athena X-IFU field of view | 5 arcmin equivalent diameter (0.0417 deg radius) | Small tile | [ronchini2022perspectives] Sect. 3.3, [carrera2021athenaMM]. Hexagonal-ish, the disc is an approximation |
| Athena WFI field of view | 0.4 deg2 (40 x 40 arcmin, a square: the disc of tilepy is an approximation) | The tile of the GW search | [carrera2021athenaMM] Sect. 3.3.2, [ronchini2022perspectives] |
| Athena search region | up to 10 deg2 (mosaic or raster), and sources better than 1 deg2 for direct pointing | The ROI the papers consider | Both papers: WFI mosaics of at most 10 deg2. The X-IFU is **not** used to tile a GW region: it needs about 2 arcmin and follows a counterpart found by WFI or a wide-field X-ray telescope [ronchini2022perspectives] |
| Athena tile exposure | 1e4 s (GW BNS case), at least 23 pointings of about 9 ks for 10 deg2 (LISA case), minimum 5 ks | Per WFI tile | [ronchini2022perspectives], [carrera2021athenaMM] Sect. 4 |
| Athena ToO response | 4 h (80% of targets) | Delay before the first tile | [nandra2013athena] Table 7.1, [ronchini2022perspectives] |
| Athena slew rate | 1 deg/min (2013 requirement); 4 deg/min assumed in the white paper's LISA raster | Slew speed between tiles | [nandra2013athena] Table 7.1; [carrera2021athenaMM] Sect. 4. NewAthena value to find |
| Athena post-slew settling | 0.5 h is the requirement "for settling within the X-IFU field of view" after a ToO slew; **not** a per-tile raster cost | Settling to the arcsec pointing needed to put a source in the 5 arcmin X-IFU | [nandra2013athena] Table 7.1. [ronchini2022perspectives] Sect. 3.3 *assumes* 0.5 h as a dead time per WFI tile ("to slew to the adjacent sub-region", citing this table); the table does not say that, and the white paper has no dead time. It is therefore only a sensitivity in the notebook, not a baseline: any extra wait after a raster step (about 0.6 deg) is not given in either source, so the model has none and only the slew speed is scanned |
| Athena instrument exchange | 0.5 h | Moving the WFI or the X-IFU into the focus (movable instrument platform) | [nandra2013athena] Table 7.1 |
| `maxRate`, `acceleration` | LST-like 4 deg/s, 1 deg/s^2; small-FoV demo 1 deg/s, 0.1 deg/s^2 | Trapezoidal slew profile. The notebook scans the speed | **Placeholder.** Real LST and Athena values to find |
| (no settle time) | | A wait after each slew for vibration to damp | **Removed 2026-10-11**: no source gives one for a raster step. The Athena 0.5 h "post slew settling" is a ToO requirement, see the Athena rows |
| `exposure` | 1200 s (LST, tilepy `duration`); 60 s (demo) | Time per tile | LST: tilepy config. Demo: Placeholder |
| Example map areas | 50, 1000, 5000 deg^2 (90%) | Compact, banana, ring events | Placeholder shapes, sizes typical of LVK ([singer2014lvk], to verify) |
| Tile candidates | HEALPix centres: nside 32 by default (1.8 deg spacing), 64 for 0.5 deg tiles, 128 for the WFI (0.46 deg) | Where a tile may be centred | Placeholder (a spacing below the tile size); tilepy uses its own reduced nside (256 in the LST configuration) |

## tilepy inputs relevant to ordering

| Input | Default | Meaning | Source |
|---|---|---|---|
| `doRank` | false | Switch on the observation planner (reordering) for space observatories | tilepy 3.0.8, `ObservationScheduler.py` |
| `alphaR`, `betaR` | 0, 0 | Weights of distance and probability in `Ranking_Space`; 0, 0 keeps the probability order | `RankingObservationTimes.py` |
| clustering threshold | 1.0 deg | Hard-coded in `Ranking_Space_AI` | same |

## Open decisions

- **Athena X-IFU is the case of most interest** (science and size). Its 5 arcmin tile is about 0.0136 deg^2, so a 50 deg^2 map is thousands of tiles: it needs a map of order 1 deg^2 or a galaxy-targeted list. Open decision.

- **Figure of merit.** Decided 2026-10-10: covered probability within a time budget, with room for extension (`figureOfMerit(times, added, budget, timeWeight)`). Candidates to add: detection probability (coverage times the chance
  that the source is visible, depends on distance and the flux decay), coverage with revisits, time to reach a given coverage.
- **Tile set or order.** Decided: both. `orderingsOfASet` keeps tilepy's tile set and changes only the order; `slewAwarePlan` also chooses the tiles, which is where the gain is
  on a small field of view (docs/RESULTS.md).
