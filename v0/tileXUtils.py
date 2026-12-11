"""Runs the genetic algorithm (GA) of tileX [seglar2025tilex] (https://github.com/mseglar/tileX, v0.1.0, cloned to references/tileX, not versioned) and scores
any plan with one common metric, for the comparison of the addendum notebook (v0/tspAddendum.ipynb).

tileX represents a plan as a chromosome: a list of genes, each a pointing (RA, Dec), a start time and an exposure. Its fitness rewards the probability in a disc
around each pointing, weighted by exp(-t / 2 h) with t the time since the start of the night, and subtracts penalties for slews (1e-3 per second at 2 deg/s),
airmass above 2.5, overlap in time between genes, and pointings below its minimum altitude (50 each). Evolution keeps the best 40% of the plans, two of them
unchanged (elitism), and breeds the rest by one-point crossover and mutations of ±0.2 deg in RA or Dec or ±60 s in start time. All of that is tileX's own code;
this module only builds the initial plans, runs the loop and times it.

The common metric is the one of v0 (tilingUtils.figureOfMerit): the probability of the union of the discs of the pointings that are above the altitude cut at
their start time, with no double counting, inside a time budget measured from the start of the plan.
Units: angles in degrees, times in s or as timezone-aware datetimes. Naming: camelCase, no unit suffixes.
"""
import functools
import random
import sys
import time
import warnings
from datetime import timedelta
from pathlib import Path

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
from astropy.time import Time

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "references" / "tileX"))
# tileX measures slews as separations between AltAz frames of different times, which makes astropy warn at every call; the warning does not change the numbers.
warnings.filterwarnings("ignore", category=co.NonRotationTransformationWarning)


def tileXModules(minimumAltitude):
    """Import tileX and set its minimum altitude (deg) without editing its files: tileX hard-codes 35 deg in is_visible, the comparison uses tilepy's
    zenith cut of 70 deg (20 deg of altitude) for every method. Returns (evolve_population, compute_fitness)."""
    import tileX.fitness
    import tileX.observatory
    from tileX import evolve_population
    tileX.fitness.is_visible = functools.partial(tileX.observatory.is_visible, min_alt_deg=minimumAltitude)
    return evolve_population, tileX.fitness.compute_fitness


def gene(ra, dec, startTime, exposure, identifier):
    """One tileX gene: a pointing in degrees, its start time (timezone-aware datetime) and exposure in s, in tileX's dictionary format."""
    return {"id": identifier, "ra_deg": float(ra), "dec_deg": float(dec), "start_time": startTime, "exposure_s": float(exposure), "quality": 1.0}


def sequentialChromosome(ra, dec, nightStart, exposure, gapRange=(10.0, 30.0), jitter=60.0):
    """A chromosome visiting the given pointings in order, as tileX's make_chromosome_from_tiles builds one: each start is the previous end plus a random gap
    (gapRange, s), the first start is jittered by up to `jitter` s. Uses Python's random module, as tileX does."""
    genes, clock = [], nightStart
    for index, (pointingRa, pointingDec) in enumerate(zip(ra, dec)):
        startTime = clock + timedelta(seconds=random.uniform(0.0, jitter) if index == 0 else 0.0)
        genes.append(gene(pointingRa, pointingDec, startTime, exposure, f"T{index:04d}"))
        clock = startTime + timedelta(seconds=exposure + random.uniform(*gapRange))
    return genes


def runGeneticAlgorithm(probability, radius, candidateRa, candidateDec, geneCount, nightStart, location, exposure, populationSize, generations,
                        seedPlan=None, seed=0, minimumAltitude=20.0):
    """Run tileX's GA and return (best chromosome, best fitness per generation, wall time in s).

    The initial population is made of plans of geneCount pointings drawn at random from the candidates (tileX's make_population), or, when seedPlan = (ra, dec)
    is given, of copies of that plan in its order with tileX's mutation applied to all but the first copy (the use the tileX slides describe: seeding with
    tilepy's pointings). probability is a RING-ordered HEALPix map (tileX reads it with nest=False); radius is the disc radius in degrees.
    """
    from tileX.genetic import mutate
    evolvePopulation, computeFitness = tileXModules(minimumAltitude)
    random.seed(seed)
    np.random.seed(seed)
    nside = hp.npix2nside(probability.size)
    if seedPlan is None:
        population = []
        for _ in range(populationSize):
            picks = random.sample(range(len(candidateRa)), geneCount)
            population.append(sequentialChromosome(candidateRa[picks], candidateDec[picks], nightStart, exposure))
    else:
        base = sequentialChromosome(np.asarray(seedPlan[0]), np.asarray(seedPlan[1]), nightStart, exposure, jitter=0.0)
        population = [base] + [mutate(base, 0.2) for _ in range(populationSize - 1)]
    start = time.perf_counter()
    history = []

    def fitnessOf(chromosome):
        """tileX's fitness of one plan on this map."""
        return computeFitness(chromosome, nightStart, location, None, probability, nside, radius_deg=radius)

    for _ in range(generations):
        fitnesses = [fitnessOf(chromosome) for chromosome in population]
        history.append(max(fitnesses))
        population = evolvePopulation(population, fitnesses, retain_frac=0.4, mutation_rate=0.2, elitism=2)
    fitnesses = [fitnessOf(chromosome) for chromosome in population]
    best = population[int(np.argmax(fitnesses))]
    history.append(max(fitnesses))
    return sorted(best, key=lambda item: item["start_time"]), history, time.perf_counter() - start


def altitudes(ra, dec, times, location):
    """Altitude in degrees of each pointing (RA, Dec in degrees) at its own time (astropy Time or datetimes)."""
    coordinates = co.SkyCoord(np.asarray(ra) * u.deg, np.asarray(dec) * u.deg, frame="icrs")
    return coordinates.transform_to(co.AltAz(obstime=Time(times), location=location)).alt.deg


def scorePlan(probability, radius, ra, dec, startOffsets, exposure, location, planStart, budget, minimumAltitude=20.0):
    """The common metric of a plan: covered probability within the budget, counting only pointings above the altitude cut at their start.

    Inputs: the RING map, the disc radius (deg), the pointings (RA, Dec in degrees, in time order), their start times as offsets in s from planStart (a datetime),
    the exposure per pointing (s), the site, the budget (s, from planStart) and the altitude cut (deg).
    The covered probability is modelled as Σ_i p_i [pixel i in the disc of at least one pointing k with T_k ≤ B and altitude_k > cut], where p_i is the probability
    of pixel i, T_k the end of the k-th exposure (offset plus exposure), B the budget and [·] the indicator function.
    Output: dictionary with the covered probability, the number of pointings inside the budget, how many of those are below the cut, and the plan duration (s).
    """
    nside = hp.npix2nside(probability.size)
    startOffsets = np.asarray(startOffsets, dtype=float)
    ends = startOffsets + exposure
    inside = ends <= budget
    times = [planStart + timedelta(seconds=float(offset)) for offset in startOffsets]
    up = altitudes(ra, dec, times, location) > minimumAltitude if len(times) else np.array([], dtype=bool)
    covered = np.zeros(probability.size, dtype=bool)
    for keep, pointingRa, pointingDec in zip(inside & up, ra, dec):
        if keep:
            covered[hp.query_disc(nside, hp.ang2vec(pointingRa, pointingDec, lonlat=True), np.radians(radius))] = True
    return dict(coverage=float(probability[covered].sum()), pointings=int(inside.sum()), belowCut=int((inside & ~up).sum()),
                duration=float(ends.max()) if ends.size else 0.0)
