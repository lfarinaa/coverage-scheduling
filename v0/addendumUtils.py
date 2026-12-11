"""The comparison of the addendum notebook (v0/tspAddendum.ipynb). For a telescope whose slews take a real share of the time, it compares on public sky maps
tilepy's greedy plan and tilepy's own reordering (both from tilepy itself, tools/runTilepySmallFov.py), a shortest-path reordering of the same tiles, v0's
slew-aware plan and tileX's genetic algorithm.

Every method plans pointings of a slew-limited telescope inside the same time budget, and every plan is timed and scored the same way: the pointings are
visited in the method's order, each starting when the previous exposure has ended and the slew to it is done (tilingUtils.timeline), and the score is the
probability of the union of the discs of the pointings that end inside the budget and are above 20 deg of altitude at La Palma (tileXUtils.scorePlan).
tileX chooses start times itself, with gaps of 10 to 30 s whatever the slew; here its pointings keep its order but get the same timing as the others.
The telescope is a placeholder where the slews matter: discs of 0.5 deg radius, 60 s per pointing, a cruise speed of 1 deg/s and an acceleration of 0.1 deg/s².
Units: angles in degrees, times in s. Naming: camelCase, no unit suffixes.
"""
import time
from datetime import datetime, timedelta, timezone

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
from astropy.time import Time

import cacheUtils
import plotUtils
import tileXUtils
import tilingUtils
import tspUtils

laPalma = co.EarthLocation(lat=28.761944 * u.deg, lon=-17.89 * u.deg, height=2200 * u.m)   # tilepy's FollowupParameters_LST.ini [references/tilepy]
slewLimited = tilingUtils.Telescope(fieldOfViewRadius=0.5, exposure=60.0, maxRate=1.0, acceleration=0.1)   # Placeholder telescope (as in slewAwareTiling.ipynb)
minimumAltitude = 20.0      # deg: tilepy's maxZenith of 70 deg, used for every method
budget = 3600.0             # s. Placeholder: one hour of a night
rankingWeights = (0.9, 0.2)  # alphaR, betaR of tilepy's Swift configuration (FollowupParameters_SWIFT.ini), the shipped configuration that ranks


def readRingMap(path, nside=256):
    """A HEALPix sky map file as probability per pixel in RING ordering at the given resolution (healpy reads any ordering and returns RING), summing to 1."""
    probability = hp.ud_grade(hp.read_map(str(path), field=0), nside, power=-2)
    return probability / probability.sum()


def darkStartWithMapHigh(probability, dates, location=laPalma, sunAltitude=-18.0, altitude=40.0, step=900.0):
    """Start time (timezone-aware UTC datetime) in the dark time of the given nights when the most probability is above `altitude` degrees.

    For each date the night from 18:00 to 08:00 UTC the next morning is scanned in steps of `step` s; a time counts when the Sun is below sunAltitude degrees
    (astronomical darkness at -18 deg). Output: (best start, probability above the altitude then)."""
    nside = hp.npix2nside(probability.size)
    keep = probability > 1e-6 * probability.max()
    ra, dec = hp.pix2ang(nside, np.where(keep)[0], lonlat=True)
    sky = co.SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")
    best, bestProbability = None, -1.0
    for date in dates:
        evening = datetime.fromisoformat(f"{date} 18:00:00").replace(tzinfo=timezone.utc)
        for offset in np.arange(0.0, 14 * 3600.0, step):
            moment = evening + timedelta(seconds=float(offset))
            frame = co.AltAz(obstime=Time(moment), location=location)
            if co.get_sun(Time(moment)).transform_to(frame).alt.deg > sunAltitude:
                continue
            visible = float(probability[keep][sky.transform_to(frame).alt.deg > altitude].sum())
            if visible > bestProbability:
                best, bestProbability = moment, visible
    return best, bestProbability


def visiblePart(probability, moment, location=laPalma, cut=minimumAltitude):
    """The map with the pixels below `cut` degrees of altitude at `moment` set to zero (not renormalised): what a planner without a visibility model should
    be given, so that it does not choose tiles below the horizon cut. Over a 1 h plan the sky turns by 15 deg, so tiles near the cut can still set."""
    nside = hp.npix2nside(probability.size)
    ra, dec = hp.pix2ang(nside, np.arange(probability.size), lonlat=True)
    altitude = co.SkyCoord(ra * u.deg, dec * u.deg, frame="icrs").transform_to(co.AltAz(obstime=Time(moment), location=location)).alt.deg
    return np.where(altitude > cut, probability, 0.0)


def startOffsets(times, exposure):
    """Start of each exposure in s from the plan start, from the ends of the exposures (tilingUtils.timeline)."""
    return np.asarray(times, dtype=float) - exposure


def tilepyMethods(tilepyRun, telescope=slewLimited):
    """The plans built from tilepy's own output (tools/runTilepySmallFov.py): tilepy's greedy tiles in its order, the same tiles in tilepy's Ranking_Space
    order, and the same tiles in the order of the shortest open path (tspUtils.solve). Only the tiles of tilepy's plan that fit in the budget once slews are
    paid are kept. Input: the loaded tilepy.npz. Output: dictionary name -> plan (RA, Dec in degrees, start offsets in s, wall times to the first pointing
    and in all in s, tilepy's for its plans)."""
    fitting = int(tilepyRun["fitting"])
    ra, dec = tilepyRun["ra"][:fitting], tilepyRun["dec"][:fitting]
    vectors = hp.ang2vec(ra, dec, lonlat=True)
    slew = telescope.slew(tilingUtils.separationMatrix(vectors))
    firstSeconds, seconds = float(tilepyRun["firstWallTime"]), float(tilepyRun["wallTime"])
    plans = {}
    start = time.perf_counter()
    shortest = tspUtils.solve(slew, 100)
    tspSeconds = time.perf_counter() - start
    for name, order, extra in (("tilepy greedy order", np.arange(fitting), 0.0), ("tilepy ranking", tilepyRun["rankedOrder"], 0.0), ("TSP", shortest, tspSeconds)):
        times = tilingUtils.timeline(slew, order, telescope.exposure)
        plans[name] = dict(ra=ra[order], dec=dec[order], offsets=startOffsets(times, telescope.exposure), firstSeconds=firstSeconds, seconds=seconds + extra)
    return plans


def slewAwareMethod(probability, telescope=slewLimited, candidateNside=128):
    """v0's slew-aware plan (tilingUtils.slewAwarePlan) within the budget, as a plan in the format of tilepyMethods. Its first pointing is the candidate with
    the largest probability, known once the candidate gains exist."""
    start = time.perf_counter()
    problem = tilingUtils.TileProblem(probability, telescope.fieldOfViewRadius, candidateNside)
    firstSeconds = time.perf_counter() - start
    start = time.perf_counter()
    centers, times, _ = tilingUtils.slewAwarePlan(probability, telescope, budget, candidateNside)
    seconds = time.perf_counter() - start
    ra, dec = plotUtils.toLonLat(centers)
    return dict(ra=ra, dec=dec, offsets=startOffsets(times, telescope.exposure), firstSeconds=firstSeconds, seconds=seconds)


@cacheUtils.cached
def tileXPlan(probability, geneCount, nightStartIso, populationSize, generations, seedPlan=None, seed=0, telescope=slewLimited, candidateNside=128):
    """tileX's GA on the candidates of the 90% region (pixel centres of candidateNside), as a plan in the same format as v0Methods, cached by its inputs.

    The GA chooses its own start times (kept as tileXOffsets, s from nightStartIso); offsets are the common timing of its pointings in its order. Its first
    pointing is known only when the run ends (the plan is the whole chromosome), so firstSeconds equals the total wall time. Also returns the best fitness
    per generation (tileX's own score).
    """
    nightStart = datetime.fromisoformat(nightStartIso)
    reduced = hp.ud_grade(probability, candidateNside, power=-2)
    order = np.argsort(reduced)[::-1]
    region = order[:np.searchsorted(np.cumsum(reduced[order]), 0.9) + 1]
    candidateRa, candidateDec = hp.pix2ang(candidateNside, region, lonlat=True)
    best, history, seconds = tileXUtils.runGeneticAlgorithm(probability, telescope.fieldOfViewRadius, candidateRa, candidateDec, geneCount, nightStart,
                                                            laPalma, telescope.exposure, populationSize, generations, seedPlan=seedPlan, seed=seed,
                                                            minimumAltitude=minimumAltitude)
    ra, dec = np.array([gene["ra_deg"] for gene in best]), np.array([gene["dec_deg"] for gene in best])
    tileXOffsets = np.array([(gene["start_time"] - nightStart).total_seconds() for gene in best])
    vectors = hp.ang2vec(ra, dec, lonlat=True)
    slew = telescope.slew(np.degrees(np.arccos(np.clip(vectors @ vectors.T, -1.0, 1.0))))
    offsets = startOffsets(tilingUtils.timeline(slew, np.arange(len(ra)), telescope.exposure), telescope.exposure)   # the common timing, tileX's order
    return dict(ra=ra, dec=dec, offsets=offsets, tileXOffsets=tileXOffsets, firstSeconds=seconds, seconds=seconds, history=history)


def scoreAll(probability, plans, nightStart, budget, telescope=slewLimited):
    """The common score of every plan (tileXUtils.scorePlan) within the budget, plus its slew time in s (constant speed between consecutive pointings)."""
    rows = {}
    for name, plan in plans.items():
        score = tileXUtils.scorePlan(probability, telescope.fieldOfViewRadius, plan["ra"], plan["dec"], plan["offsets"], telescope.exposure, laPalma, nightStart,
                                     budget, minimumAltitude)
        vectors = hp.ang2vec(np.asarray(plan["ra"]), np.asarray(plan["dec"]), lonlat=True)
        steps = np.degrees(np.arccos(np.clip(np.sum(vectors[1:] * vectors[:-1], axis=1), -1.0, 1.0)))
        rows[name] = dict(score, slewTime=float(telescope.slew(steps).sum()), firstSeconds=plan["firstSeconds"], seconds=plan["seconds"])
    return rows
