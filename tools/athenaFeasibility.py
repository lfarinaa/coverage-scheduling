"""Feasibility numbers for the Athena plan (docs/ATHENA_PLAN.md): jet afterglow fluxes against Wide Field Imager (WFI) limits, and the value of revisits.

The light curves are those of a jet like the one of GW170817, seen from other angles and distances. Run with the environment that has afterglowpy:
python tools/athenaFeasibility.py (about 30 s on 5 cores). Writes output/athena/feasibility.json.
"""
import itertools
import json
import pathlib
from multiprocessing import Pool

import afterglowpy
import astropy.units as u
import numpy as np
from astropy.cosmology import Planck18, z_at_value

secondsPerDay = 86400.0
hertzPerKev = 2.418e17                                       # 1 keV / h, CODATA
centimetresPerMpc = 3.0857e24
# Gaussian jet, posterior medians for GW170817 with the Planck H0 prior [ryan2020afterglowpy, Table 3]; angles in rad, energy in erg, density in cm^-3
jetParameters = dict(jetType=afterglowpy.jet.Gaussian, specType=0, thetaCore=0.066, thetaWing=0.47, E0=10**52.96, n0=10**-2.70, p=2.168,
                     epsilon_e=10**-1.42, epsilon_B=10**-3.96, xi_N=1.0)
log10Densities, densityWeights = (-3.7, -2.7, -1.7), (0.25, 0.5, 0.25)   # median and about the 68% range of the same table; weights: Placeholder
daysAfterMerger = np.geomspace(0.3, 3000.0, 40)
visitDays = (0.5, 3, 10, 20, 30, 60, 100, 150, 200, 300)     # candidate visit times; the first is the 12 h alert response [cruise2025newathena, Table 1]
viewingAngles = np.arange(1.0, 46.0, 3.0)                    # deg; larger angles stay below every limit used here
# 0.5-2 keV flux (erg cm^-2 s^-1) reached anywhere in the WFI field at 5 sigma and 90% completeness, against exposure (ks) [piro2023athenaLisa, Table 2].
# Computed for the earlier, larger mirror: NewAthena needs longer exposures (see the plan).
limitExposures, limitFluxes = np.array([7.0, 70.0, 250.0]), np.array([5.3e-16, 1.1e-16, 5.3e-17])


def bandFlux(viewingAngle, distance, log10Density=-2.7, band=(0.5, 2.0)):
    """Energy flux (erg cm^-2 s^-1) in a band (keV) at daysAfterMerger, for a viewing angle (deg) and a luminosity distance (Mpc).

    The spectrum is taken as one power law between the two ends of the band. Galactic absorption is not applied.
    """
    redshift = float(z_at_value(Planck18.luminosity_distance, distance * u.Mpc)) if distance > 50 else 0.0098    # 0.0098: GW170817 [ryan2020afterglowpy]
    parameters = dict(jetParameters, n0=10**log10Density, thetaObs=np.radians(viewingAngle), d_L=distance * centimetresPerMpc, z=redshift)
    times = daysAfterMerger * secondsPerDay
    low, high = (afterglowpy.fluxDensity(times, np.full(times.size, energy * hertzPerKev), **parameters) for energy in band)      # mJy
    slope, ratio = np.log(high / low) / np.log(band[1] / band[0]), band[1] / band[0]
    return low * 1e-26 * hertzPerKev * band[0] * (ratio ** (slope + 1.0) - 1.0) / (slope + 1.0)                                    # 1 mJy = 1e-26 cgs


def bandFluxOfCase(case):
    """bandFlux for one tuple of arguments, for the process pool."""
    return bandFlux(*case)


def limitingFlux(exposure):
    """0.5-2 keV flux limit (erg cm^-2 s^-1) after an exposure (ks): power laws between the published points, photon-limited (1/t) below 7 ks."""
    if exposure < limitExposures[0]:
        return limitFluxes[0] * limitExposures[0] / exposure
    return float(np.exp(np.interp(np.log(exposure), np.log(limitExposures), np.log(limitFluxes))))


def bestVisits(fluxAtVisits, caseWeights, exposurePerTile, visitCount, mustVary):
    """Best fixed visit times for a total exposure per tile (ks) shared equally among visitCount visits.

    fluxAtVisits has one row per (angle, density) and one column per visitDays. Returns the fraction of mergers that qualify and the days. A merger
    qualifies when it exceeds the limit in one visit or, with mustVary, when its flux changes by more than the limit between two visits.
    """
    limit = limitingFlux(exposurePerTile / visitCount)

    def fraction(columns):
        """Weighted fraction of the cases that qualify for the visits in these columns."""
        chosen = fluxAtVisits[:, list(columns)]
        signal = chosen.max(axis=1) - (chosen.min(axis=1) if mustVary else 0.0)
        return float(caseWeights[signal > limit].sum())

    best = max(itertools.combinations(range(len(visitDays)), visitCount), key=fraction)
    return {"fraction": fraction(best), "days": [visitDays[column] for column in best]}


def main():
    """Compute the cross-check with GW170817, the flux grid and the comparison of one, two and three visits."""
    distances, tableAngles = (100, 200, 400, 1000, 2000), (0, 10, 15, 20, 25, 30, 45)
    gridCases = list(itertools.product(tableAngles, distances))
    priorCases = [(angle, distance, density) for distance in distances[:3] for angle in viewingAngles for density in log10Densities]
    with Pool(5) as pool:
        curves = pool.map(bandFluxOfCase, [(np.degrees(0.40), 41.0, -2.70, (0.3, 10.0))] + gridCases + priorCases, chunksize=3)
    atDays = lambda curve, days: np.exp(np.interp(np.log(days), np.log(daysAfterMerger), np.log(np.maximum(curve, 1e-60))))
    observedDays, observedFlux = [9.2, 108.7, 940.0], [4.7e-15, 25e-15, 1.6e-15]          # 0.3-10 keV [troja2022gw170817, Table 1]
    results = {"gw170817": {"days": observedDays, "modelOverObserved": (atDays(curves[0], observedDays) / observedFlux).tolist()}, "grid": [], "visits": []}
    for (angle, distance), curve in zip(gridCases, curves[1:]):
        results["grid"].append({"angle": angle, "distance": distance, "peakDay": float(daysAfterMerger[curve.argmax()]), "peakFlux": float(curve.max()),
                                "flux12h": float(atDays(curve, 0.5)), "detectableDays": {str(exposure): daysAfterMerger[curve > flux][[0, -1]].tolist()
                                if (curve > flux).any() else None for exposure, flux in zip(limitExposures, limitFluxes)}})
    caseWeights = np.array([np.sin(np.radians(angle)) * np.radians(3.0) * weight for angle in viewingAngles for weight in densityWeights])  # isotropic orientations
    priorCurves = np.array(curves[1 + len(gridCases):]).reshape(3, len(caseWeights), -1)
    for exposure, distanceIndex in itertools.product((20.0, 80.0), range(3)):
        flux = np.array([atDays(curve, visitDays) for curve in priorCurves[distanceIndex]])
        row = {"exposurePerTile": exposure, "distance": distances[distanceIndex],
               "firstNight": float(caseWeights[flux[:, 0] > limitingFlux(exposure)].sum())}
        row.update({f"{count} visits{', variable' if mustVary else ''}": bestVisits(flux, caseWeights, exposure, count, mustVary)
                    for count, mustVary in ((1, False), (2, False), (2, True), (3, False), (3, True))})
        results["visits"].append(row)
    path = pathlib.Path(__file__).resolve().parent.parent / "output" / "athena" / "feasibility.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(results, indent=1))
    print("model / observed for GW170817:", np.round(results["gw170817"]["modelOverObserved"], 2))
    for row in results["visits"]:
        print(row["exposurePerTile"], "ks", row["distance"], "Mpc, first night %.3f;" % row["firstNight"],
              "; ".join(f"{name} {value['fraction']:.3f} {value['days']}" for name, value in row.items() if isinstance(value, dict)))


if __name__ == "__main__":
    main()
