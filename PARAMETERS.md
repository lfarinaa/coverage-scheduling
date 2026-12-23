# Parameters

Every number in the code is a placeholder until a source is listed here. Bibliography keys are in
[references/bibliography.bib](references/bibliography.bib). "To verify" means it came from a search snippet and has not been read in the paper.

| Input | Value now | Stands for | Source / status |
|---|---|---|---|
| LST field of view | 2.5 deg radius | Circular tile of tilepy (`FOV`) | tilepy `examples/config/FollowupParameters_LST.ini` (fetched by `tools/fetchTilepyConfigs.sh`), same file: tile `duration` 20 min, `maxRuns` 4, `maxZenith` 70 deg. The LST is the CTA case to verify first. MST and SST are not needed for now |
| Athena X-IFU field of view | 5 arcmin equivalent diameter (0.0417 deg radius) | Small tile | [ronchini2022perspectives] Sect. 3.3, [carrera2021athenaMM]. Hexagonal-ish, the disc is an approximation |
| Athena WFI field of view | 0.4 deg2 (40 x 40 arcmin, a square: the disc of tilepy is an approximation) | The tile of the GW search | [carrera2021athenaMM] Sect. 3.3.2, [ronchini2022perspectives] |
| Athena search region | up to 10 deg2 (mosaic or raster), and sources better than 1 deg2 for direct pointing | The ROI the papers consider | Both papers: WFI mosaics of at most 10 deg2. The X-IFU is not used to tile a GW region: it needs about 2 arcmin and follows a counterpart found by WFI or a wide-field X-ray telescope [ronchini2022perspectives] |
| Athena tile exposure | 1e4 s (GW BNS case), at least 23 pointings of about 9 ks for 10 deg2 (LISA case), minimum 5 ks | Per WFI tile | [ronchini2022perspectives], [carrera2021athenaMM] Sect. 4 |
| Athena ToO response | 4 h (80% of targets) | Delay before the first tile | [nandra2013athena] Table 7.1, [ronchini2022perspectives] |
| NewAthena WFI requirements | response to alerts 12 h, field of regard 34%, 0.86 m² at 1 keV, half-energy width 9 arcsec, 40 x 40 arcmin | Current values, to replace the 2013 ones | [cruise2025newathena] Table 1. Not used in `v0/athenaWfi.ipynb` yet, see [docs/ATHENA_PLAN.md](docs/ATHENA_PLAN.md) |
| Athena slew rate | 1 deg/min (2013 requirement); 4 deg/min assumed in the white paper's LISA raster | Slew speed between tiles | [nandra2013athena] Table 7.1; [carrera2021athenaMM] Sect. 4. NewAthena value to find |
| Athena post-slew settling | 0.5 h is the requirement "for settling within the X-IFU field of view" after a ToO slew; not a cost per raster tile | Settling to the arcsec pointing needed to put a source in the 5 arcmin X-IFU | [nandra2013athena] Table 7.1. [ronchini2022perspectives] Sect. 3.3 assumes 0.5 h as a dead time per WFI tile ("to slew to the adjacent sub-region", citing this table); the table does not say that, and the white paper has no dead time. It is therefore only a sensitivity in the notebook, not a baseline: any extra wait after a raster step (about 0.6 deg) is not given in either source, so the model has none and only the slew speed is scanned |
| Athena instrument exchange | 0.5 h | Moving the WFI or the X-IFU into the focus (movable instrument platform) | [nandra2013athena] Table 7.1 |
| `maxRate`, `acceleration` | LST-like 4 deg/s, 1 deg/s^2; small-FoV demo 1 deg/s, 0.1 deg/s^2 | Trapezoidal slew profile. The notebook scans the speed | Placeholder; real LST and Athena values are still to be found |
| (no settle time) | | A wait after each slew for vibration to damp | Not modelled, because no source gives one for a raster step. The Athena 0.5 h "post slew settling" is a ToO requirement, see the Athena rows |
| `exposure` | 1200 s (LST, tilepy `duration`); 60 s (demo) | Time per tile | LST: tilepy config. Demo: Placeholder |
| Example map areas | 50, 1000, 5000 deg^2 (90%) | Compact, banana, ring events | Placeholder shapes, sizes typical of LVK ([singer2014lvk], to verify) |
| Tile candidates | HEALPix centres: nside 32 by default (1.8 deg spacing), 64 for 0.5 deg tiles, 128 for the WFI (0.46 deg) | Where a tile may be centred | Placeholder (a spacing below the tile size); tilepy uses its own reduced nside (256 in the LST configuration) |

## CTAO benchmark and addendum (v0/ctaComparison.ipynb, v0/tspAddendum.ipynb)

| Input | Value | Stands for | Source / status |
|---|---|---|---|
| Sky maps | `bayestar.fits.gz` of S190425z, S190510g, S190814bv, S191216ap, S200115j, S200224ca, S230518h, S230529ay, S240422ed, S250206dm (90% areas 38 to 24000 deg²) | The rapid map an observatory receives first | Public LVK alerts, GraceDB [lvkPublicAlerts] |
| LST configuration | `FollowupParameters_LST.ini` of tilepy 3.2.0, with `algorithm` = 2D | tilepy's own LST setup (FOV 2.5 deg, 20 min, 4 runs, zenith 70 deg, minProbcut 0.02) | tilepy examples at the tag v3.2.0 (`tools/fetchTilepyConfigs.sh`, not versioned) |
| Start times | each map's trigger time, and 19:00 UTC on the 12 new-moon dates of 2026 | Samples of which part of the sky is up in a dark night | New moons computed with astropy [usnoMoonPhases]; 19:00 UTC: Placeholder (before dusk all year at La Palma) |
| Joint search | coordinate ascent from tilepy's tiles plus 5 perturbations | A lower bound of the best joint choice | Placeholder effort; one ascent already reaches the best value in most cases (notebook) |
| Addendum telescope | discs of 0.5 deg, 60 s per pointing, 1 deg/s cruise, 0.1 deg/s² acceleration, 1 h budget | A telescope whose slews take a real share of the time | Placeholder (as in `slewAwareTiling.ipynb`). tilepy is run for it with the LST site and visibility, FOV 0.5 deg, 1 min slots, 90 runs and minProbcut 0 (`tools/runTilepySmallFov.py`) |
| tileX settings | 20 plans, 30 generations, its default operators and fitness, minimum altitude 20 deg | tileX's GA within minutes on one core | tileX v0.1.0 defaults [seglar2025tilex], except the minimum altitude (tilepy's zenith cut, for all methods); budget: Placeholder |

## tilepy inputs relevant to ordering

| Input | Default | Meaning | Source |
|---|---|---|---|
| `doRank` | false | Switch on the observation planner (reordering) for space observatories | tilepy 3.2.0, `ObservationScheduler.py` |
| `alphaR`, `betaR` | 0, 0 | Weights of distance and probability in `Ranking_Space`; 0, 0 keeps the probability order | `RankingObservationTimes.py` |
| clustering threshold | 1.0 deg | Hard-coded in `Ranking_Space_AI` | same |

## Choices of method

The Athena X-ray Integral Field Unit (X-IFU) is the case of most scientific interest, but its 5 arcmin tile covers about 0.0136 deg², so a 50 deg² map needs
thousands of tiles. Tiling with the X-IFU requires a localisation of order 1 deg² or a list of target galaxies, and this case is not yet treated.

The figure of merit is the probability covered within a time budget. `figureOfMerit(times, added, budget, timeWeight)` allows extensions, such as the
detection probability (coverage times the chance that the source is detectable, which depends on its distance and flux decay), coverage with revisits, or the
time to reach a given coverage.

Both the tile set and the order are studied. `orderingsOfASet` keeps tilepy's tile set and changes only the order, while `slewAwarePlan` also chooses the tiles,
which is where the gain lies for a small field of view (see [docs/RESULTS.md](docs/RESULTS.md)).
