# Work plan for the Athena case

This plan covers the search for the X-ray counterpart of a binary neutron star (BNS) merger with the Wide Field Imager (WFI) of NewAthena, the current design of
the Athena mission of the European Space Agency (ESA), with launch planned for 2037. The merger is localised by gravitational-wave (GW) detectors to a region
larger than the 0.4 deg² field of the WFI, so that several pointings are needed.

The work has two stages. Stage A makes one pass over the region, without revisits. Stage B treats sources that brighten weeks to months after the merger, where
the plan has to choose when to observe and when to come back. Bibliography keys refer to [references/bibliography.bib](../references/bibliography.bib). The fluxes and
detection fractions below come from [tools/athenaFeasibility.py](../tools/athenaFeasibility.py) unless a reference is given.

## 1. Results that shape the plan

**Order of the tiles.** The existing WFI notebook (`v0/athenaWfi.ipynb`) shows that slews take 0.4% of the time when each tile is exposed for 10 ks. A shorter path
between tiles therefore gains nothing. The choices left to optimise are the tiles, the exposure of each tile and the time of each visit.

**Viewing angle.** The X-ray light curve of a jet depends mostly on the angle between the jet axis and the line of sight. The table gives the 0.5 to 2 keV flux of
a jet like that of GW170817 at 200 Mpc.

| Viewing angle | Flux 12 h after the merger (erg cm⁻² s⁻¹) | Peak flux (erg cm⁻² s⁻¹) | Time of the peak | Stage |
|---|---|---|---|---|
| 0° | 4 × 10⁻¹² | before 12 h | before 12 h | A |
| 10° | 8 × 10⁻¹⁴ | before 12 h | before 12 h | A |
| 15° | 1 × 10⁻¹⁵ | 2.4 × 10⁻¹⁵ | 27 days | A and B |
| 20° | 2 × 10⁻¹⁷ | 5.8 × 10⁻¹⁶ | 90 days | B |
| 25° | 3 × 10⁻¹⁹ | 2.0 × 10⁻¹⁶ | 180 days | B |
| 30° | 8 × 10⁻²¹ | 0.9 × 10⁻¹⁶ | 280 days | B |
| 45° | 4 × 10⁻²⁴ | 0.1 × 10⁻¹⁶ | 2 years | out of reach |

The WFI limit used here is 5.3 × 10⁻¹⁶ in 7 ks and 1.1 × 10⁻¹⁶ in 70 ks [piro2023athenaLisa, Table 2]. It was computed for the earlier, larger mirror. A wait of
years applies only to large angles, and at 45° the jet stays below 1.1 × 10⁻¹⁶ even at 100 Mpc.

**Value of a revisit.** For mergers with random orientation, a fixed exposure per tile was divided equally among one, two or three visits, and the best dates were chosen.
The table gives the fraction of all mergers detected.

| Exposure per tile, distance | One visit at 12 h | One visit at the best date | Two visits, detected | Two visits, detected with a change of flux |
|---|---|---|---|---|
| 20 ks, 100 Mpc | 5.1% | 14.3% (day 150) | 14.3% | 14.0% |
| 20 ks, 200 Mpc | 4.7% | 8.9% (day 100) | 7.9% | 7.2% |
| 20 ks, 400 Mpc | 3.5% | 5.1% (day 60) | 5.2% | 4.2% |
| 80 ks, 100 Mpc | 6.4% | 18.5% (day 200) | 18.5% | 17.6% |
| 80 ks, 200 Mpc | 4.7% | 12.3% (day 200) | 11.8% | 11.5% |
| 80 ks, 400 Mpc | 4.3% | 7.2% (day 60) | 7.2% | 6.6% |

Dividing the exposure does not detect more mergers than one visit at a well-chosen date. The large gain, a factor of 1.4 to 2.9, comes from waiting. A second visit is
needed for another reason. The sky contains about 3000 X-ray sources per deg² at 10⁻¹⁵ erg cm⁻² s⁻¹ in 2 to 10 keV [piro2023athenaLisa], most of them active galactic
nuclei with a spectrum close to that of an afterglow. A single image cannot tell which one is the counterpart. A change of flux between two visits can, and it keeps
81% to 98% of the detections of the best single visit. Stage B is therefore judged by the probability of identifying the source, not by the covered probability.

These fractions use the older flux limits and three values of the ambient density, so they guide the plan and are not results. The light curve reproduces the observed
flux of GW170817 at 109 days (model/observed 0.96), but is low at 9 days (0.53) and at 940 days (0.16). Work package 2 addresses this.

## 2. Assumed instrument

| Input | Value | Source and status |
|---|---|---|
| Effective area with the optical filter | `athena_wfi_sixte_13rows_w_filter_LDA_v20260511.arf`, 0.88 m² at 1 keV | WFI files of the SIXTE simulator, version 1.12.1, May 2026 [sixteWfi2026]. The requirement is 0.86 m² [cruise2025newathena]; the earlier Athena had 1.4 m² |
| Energy redistribution | `athena_wfi_sixte_v20230523.rmf` | same archive |
| Vignetting | `athena_sixte_vig_13rows_20260511.fits` | same archive |
| Point spread function | `athena_sixte_psf_20260511.fits`; half-energy width 9 arcsec on axis, 10 arcsec averaged over the field | same archive; widths from [cruise2025newathena] |
| Particle background | 8 × 10⁻³ counts cm⁻² s⁻¹ keV⁻¹, flat | same archive |
| Sky background | Milky Way and unresolved extragalactic emission | Missing. The WFI team publishes a background model, but its server refused the automated download |
| Field of view | square of 40 arcmin | [cruise2025newathena] |
| Response time to an alert | 12 h | [cruise2025newathena]. The existing notebook uses 4 h, the value of the 2013 proposal |
| Field of regard | 34% of the sky at any time | [cruise2025newathena]. Modelled as a band of Sun angles; the limits of the band are to be found |
| Slew rate | 1 deg/min | 2013 proposal [nandra2013athena]. No NewAthena value found; scanned from 1 to 4 deg/min |
| Overhead per pointing | none, with 10 and 30 min as variations | No NewAthena value found |

The smaller mirror and the wider point spread function (9 arcsec, against 5 arcsec in the older limits) make every exposure longer. The factor is about 1.6 when
source photons are the limit and about 5 when the background is, so the sensitivity has to be recomputed before any schedule.

The X-ray Integral Field Unit (X-IFU), with its field of 4 arcmin, is used after the WFI has found the source. It enters stage B only as the final observation.

## 3. Source model

**Temporal evolution.** The light curve is computed with `afterglowpy` [ryan2020afterglowpy] for a jet with a Gaussian energy profile. GW170817 is the reference. Parameters
are drawn from the published joint fit rather than set to its medians, because energy, density and microphysics are correlated. The spread between mergers comes from
short gamma-ray burst samples, with a reference to be added to the bibliography.

**Spectral energy distribution.** The X-ray spectrum is a power law with photon index 1.585 [troja2022gw170817], absorbed by the hydrogen column of the Milky Way at
the position of the source. `afterglowpy` gives the spectrum at each time, including the steepening if the cooling frequency enters the band. Counts are obtained by folding
the spectrum with the response files of section 2.

**Delayed components.** Three cases are kept apart, because their evidence differs.

- The off-axis jet rises for weeks to months. It is observed in GW170817 and is the baseline of stage B.
- The kilonova afterglow, from the shock of the slower ejecta, peaks 3 to 30 years after the merger [carrera2021athenaMM]. Its flux depends on ejecta speed and
  density, and no detection is established. It is an extension of stage B for the nearest events.
- A constant late component of 1.5 × 10³⁸ erg s⁻¹ is allowed by the GW170817 data with an evidence below about 2σ [ryan2024longterm]. An earlier analysis found a
  stronger excess [hajela2022excess]. It is used only as a variation.

## 4. Cases

| Case | Region (90%) | Source | Question |
|---|---|---|---|
| A0 | 10 deg² blob and arc, existing maps | constant flux, equal exposures | Does the new code reproduce `v0/athenaWfi.ipynb`? |
| A1 | same maps | on-axis and 10° jets, 400 Mpc to 2 Gpc, fading from 12 h | How should exposure be divided among tiles while the source fades? |
| A2 | simulated GW maps, 1 to 40 deg² | drawn from a merger population | What does the plan gain over a raster for a realistic sample? |
| B1 | 1, 3 and 10 deg² | 15° to 30° jets, 100 to 400 Mpc | Which dates are best when the angle is known only from the GW signal? |
| B2 | same | same, with the field of regard | How much is lost when part of the region is hidden at the best date? |
| B3 | same | same, with field sources | How often is the counterpart identified, and how many false candidates remain? |
| B4 | same | same | What does replanning after each visit add to a fixed calendar? |

The regions come from the Einstein Telescope (ET). In the design with two L-shaped detectors of 15 km, it localises 24 mergers per year within 10 deg² and 162 within
40 deg², of which 2 and 20 are seen within 15° of the axis [branchesi2023etDesigns, Table 1]. The other designs of that table are variations. The sample of A2 is
simulated with GWFish [dupletsa2023gwfish], which gives position, distance and inclination together. Stage B needs all three, because distance and inclination set
the expected date and flux of the peak.

Two limits on the number of useful events have to be reported with the results.

- Off-axis jets are detectable only to a few hundred Mpc. A sphere of 400 Mpc contains about 27 mergers per year for a rate of 100 Gpc⁻³ yr⁻¹, and the table of section 1
  gives 4% to 7% of them at that distance. This is of order one or two events per year, before visibility.
- Optical telescopes will often find the kilonova first. The Rubin Observatory covers 9.6 deg² in one image. Tiling with the WFI is then unnecessary, and only the dates
  of the visits remain to be chosen. Tiling is needed when the kilonova is missed, for example near the Sun or behind dust.

Region size also sets the cost. At 20 ks per tile, 10 deg² (25 tiles) takes 5.8 days and 1 deg² (3 tiles) takes 17 h. At 80 ks per tile they take 23 and 2.8 days.

## 5. Figures of merit

In stage A, the figure of merit is the probability of detecting the source, which is modelled as

P(detected) = Σᵢ pᵢ · P(Fᵢ > F_lim(Tᵢ)), where

- i numbers the tiles of the plan;
- pᵢ is the probability, from the GW map, that the source is in tile i and in no earlier tile (dimensionless);
- P(Fᵢ > F_lim(Tᵢ)) is the probability, over the source models, that the flux exceeds the limit during the exposure of tile i;
- Fᵢ is the mean 0.5 to 2 keV flux during that exposure, in erg cm⁻² s⁻¹;
- F_lim is the flux limit of the WFI, in erg cm⁻² s⁻¹;
- Tᵢ is the exposure of tile i, in s.

With a constant, bright source this is the covered probability used so far.

In stage B, the figure of merit is the probability of identifying the source. A source counts as identified when it is detected in at least one visit and its counts
in two visits differ by more than a set significance. The significance is chosen so that fewer than one field source per region passes by chance or by its
own variability. This choice needs a published variability distribution of active galactic nuclei. The covered probability and the total exposure are reported next to it.

## 6. Schedulers compared

| Stage | Baseline | Proposed |
|---|---|---|
| A | raster with equal exposures [ronchini2022perspectives]; tiles in order of probability, as in tilepy | tiles and exposures chosen together, by gain in P(detected) per second |
| B | single pass at 12 h; the same raster repeated on fixed dates; single pass at the best date | visits (tile, date, exposure) chosen by gain in P(identified) per second, inside the visibility windows |
| B, adaptive | the fixed calendar above | after each visit, source models excluded by the data are down-weighted and the remaining visits are planned again |

The single pass at the best date is the baseline that matters most, since it is simple and detects as many mergers. For small cases the plans are checked against an exact
solution with the CP-SAT solver of OR-Tools.

## 7. Work packages

| | Content | Output | Check before going on |
|---|---|---|---|
| 1 | WFI sensitivity from the response files, against exposure, off-axis angle and absorption | `v0/wfiUtils.py`, flux limit curves | Ratio to the published limits explained by area and point spread function, without adjusting any input |
| 2 | Source model: light curves and spectra over angle, distance, density; draws from the GW170817 fit | `v0/afterglowUtils.py`, cached grid | Model/observed ratio for each Chandra epoch of GW170817 |
| 3 | Stage A, cases A0 and A1 | `v0/athenaSinglePass.ipynb` | A0 equals the existing notebook |
| 4 | GW sample with GWFish, case A2 | cached maps and posteriors | Counts within 10 and 40 deg² compared with the published table |
| 5 | Visibility through the year | addition to `v0/wfiUtils.py` | Visible fraction equal to 34% on any date |
| 6 | Stage B, cases B1 and B2 | `v0/athenaRevisits.ipynb` | With one visit and constant flux, equals stage A |
| 7 | Field sources and identification, case B3; replanning, case B4 | same notebook | False candidates per region counted in simulations without a counterpart |
| 8 | Results, parameters, manual, tests | `docs/` | Notebooks run from start to end within the time limit of the project |

Stage A needs packages 1 to 3, and package 4 for the realistic sample. It can be shown on its own. Stage B starts after it.

The light curves are the main computation. A set of 35 curves takes about 4 s on five cores, so a grid of 10,000 takes about 20 minutes, once, and is cached.

## 8. Open inputs

- The sky background model of the WFI team has to be downloaded by hand from the WFI site of the Max Planck Institute for Extraterrestrial Physics.
- NewAthena values for slew rate, overhead per pointing and Sun angle limits were not found in public documents.
- The merger rate, the spread of jet parameters and the variability of active galactic nuclei need a reference each.
- Black hole and neutron star mergers, and massive black hole binaries seen by the Laser Interferometer Space Antenna (LISA), are outside this plan. In the LISA case the region
  shrinks before the merger, which the visit scheduler of stage B could handle later.
