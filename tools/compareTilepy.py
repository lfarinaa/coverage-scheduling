"""Compares tilepy's own pointings (from tools/runTilepy.py) with v0's re-implementation of its greedy rule, slot by slot.

For every observation slot: candidates are the pixels of the reduced grid (nside 256) inside the 90% region that are above the horizon cut
(zenith < maxZenith) at the slot time; the best one is the pixel whose disc of radius FOV holds most of the not yet covered probability (taken on the
nside 512 grid); its disc is then marked covered. Run in the astro environment from the repository root:
    python tools/compareTilepy.py banana
"""
import sys
from pathlib import Path

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
from astropy.table import Table
from astropy.time import Time

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
import skymapUtils as su
import tilingUtils as tl
import plotUtils as pu

kind = sys.argv[1]
fieldOfViewRadius, maxZenith, reducedNside, highNside = 2.5, 70.0, 256, 512      # tilepy's FollowupParameters_LST.ini [references/tilepy]
location = co.EarthLocation(lat=28.761944 * u.deg, lon=-17.89 * u.deg, height=2200 * u.m)   # same file.
theirs = Table.read(root / "output" / f"tilepy_{kind}" / f"synthetic_{kind}" / "PGinFoV" / "SuggestedPointings_2DProbOptimisation.txt", format="ascii")

probability = su.exampleSkymap(kind, nside=highNside)
reduced = hp.ud_grade(probability, reducedNside, power=-2)
order = np.argsort(reduced)[::-1]
region = order[:np.searchsorted(np.cumsum(reduced[order]), 0.9) + 1]          # 90% region at the reduced grid (tilepy's percentageMOC)
centers = np.stack(hp.pix2vec(reducedNside, region), axis=1)
discs = [tl.discPixels(highNside, vector, fieldOfViewRadius) for vector in centers]
longitude, latitude = pu.toLonLat(centers)
sky = co.SkyCoord(longitude * u.deg, latitude * u.deg, frame="icrs")
remaining = probability.copy()
print(f"{'time':20s} {'tilepy RA, Dec, P':>30s}   {'v0 RA, Dec, P':>30s}   separation")
total = 0.0
for row in theirs:
    time = Time(row["Time[UTC]"], scale="utc")
    visible = sky.transform_to(co.AltAz(obstime=time, location=location)).alt.value > 90.0 - maxZenith
    gains = np.array([remaining[d].sum() if v else -1.0 for d, v in zip(discs, visible)])
    best = int(np.argmax(gains))
    ours = co.SkyCoord(longitude[best] * u.deg, latitude[best] * u.deg)
    theirCoord = co.SkyCoord(row["RA[deg]"] * u.deg, row["DEC[deg]"] * u.deg)
    total += gains[best]
    print(f"{row['Time[UTC]']:20s} {row['RA[deg]']:9.3f} {row['DEC[deg]']:8.3f} {row['PGW']:8.4f}   {longitude[best]:9.3f} {latitude[best]:8.3f} {gains[best]:8.4f}   {ours.separation(theirCoord).deg:.3f} deg")
    remaining[discs[best]] = 0.0
print(f"total: tilepy {theirs['PGW'].sum():.4f}, v0 {total:.4f}")

# Joint choice of the same number of tiles at the same slot times (each tile must be visible at its own slot): coordinate ascent from the greedy
# choice and from random starts. The greedy rule is not optimal for maximum coverage (it is within 1 - 1/e of it), and with a time-dependent horizon
# it may be worse.
slots = [Time(t, scale="utc") for t in theirs["Time[UTC]"]]
visibleBySlot = [sky.transform_to(co.AltAz(obstime=t, location=location)).alt.value > 90.0 - maxZenith for t in slots]


def coverage(choice):
    """Probability of the union of the chosen tiles' discs (no double counting): Σ_i p_i [pixel i in at least one disc], with [·] the indicator function."""
    covered = np.zeros(probability.size, dtype=bool)
    for index in choice:
        covered[discs[index]] = True
    return probability[covered].sum()


def coordinateAscent(choice):
    """Joint choice of one tile per slot by coordinate ascent: for each slot in turn, replace its tile by the visible candidate that adds most to the union of the
    other slots' tiles, and repeat until no slot changes. Each step can only raise the covered probability, so it ends at a local optimum.
    Input and output: list of candidate indices, one per slot."""
    choice = list(choice)
    improved = True
    while improved:
        improved = False
        for slot in range(len(choice)):
            others = np.zeros(probability.size, dtype=bool)
            for k, index in enumerate(choice):
                if k != slot:
                    others[discs[index]] = True
            freeProbability = np.where(others, 0.0, probability)
            gains = np.array([freeProbability[d].sum() if v else -1.0 for d, v in zip(discs, visibleBySlot[slot])])
            best = int(np.argmax(gains))
            if gains[best] > freeProbability[discs[choice[slot]]].sum() + 1e-12:
                choice[slot], improved = best, True
    return choice


rng = np.random.default_rng(0)
greedyChoice = []
remaining = probability.copy()
for slot in range(len(slots)):
    gains = np.array([remaining[d].sum() if v else -1.0 for d, v in zip(discs, visibleBySlot[slot])])
    greedyChoice.append(int(np.argmax(gains)))
    remaining[discs[greedyChoice[-1]]] = 0.0
best = coordinateAscent(greedyChoice)
bestValue = coverage(best)
for _ in range(20):
    start = [int(rng.choice(np.where(v)[0])) for v in visibleBySlot]
    candidate = coordinateAscent(start)
    if coverage(candidate) > bestValue:
        best, bestValue = candidate, coverage(candidate)
print(f"greedy {coverage(greedyChoice):.4f}   joint search {bestValue:.4f}   gain {100 * (bestValue / coverage(greedyChoice) - 1):+.1f}%")
