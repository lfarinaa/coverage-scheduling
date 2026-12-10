"""Compares v0 with the genetic algorithm of tileX (https://github.com/mseglar/tileX, v0.1.0, cloned to references/tileX, not versioned) on the same problem.

Three numbers per method: time to the first pointing, total running time (both wall clock, one core), and the covered probability of the final plan,
evaluated the same way for all (union of the discs, no double counting, at the pointings that are above 20 deg of altitude at their start time: tilepy's zenith cut of 70 deg).
Run in the astro environment from the repository root:
    python tools/compareTileX.py A      # LST configuration of tilepy: 4 tiles of 2.5 deg radius, 20 min each
    python tools/compareTileX.py B      # small field of view: 30 tiles of 0.5 deg radius, 60 s each, slews paid
The GA is tileX's own code (population, mutate, crossover, evolve_population, compute_fitness) with its default operators and fitness weights; the candidate tiles it
chooses from are the pixels of the nside-32 (A) or 64 (B) grid inside the 90% region, written in the tile-file format of tileX (RA, Dec, PGW).
"""
import random
import sys
import time
from datetime import datetime, timedelta, timezone
from pathlib import Path

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
from astropy.time import Time

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
sys.path.insert(0, str(root / "references" / "tileX"))
import skymapUtils as su
import tilingUtils as tl
import plotUtils as pu
from tileX import make_population, evolve_population
import functools
import warnings
import tileX.fitness
from tileX.fitness import compute_fitness
warnings.filterwarnings("ignore")
# tileX hard-codes a minimum altitude of 35 deg (observatory.MIN_ALT_DEG_DEFAULT) in is_visible; tilepy's LST configuration uses a zenith cut of 70 deg = 20 deg of altitude, and all
# four pointings of the tilepy run are below 35 deg (their tileX fitness is -200: four hard violations). The same cut for both, without editing tileX:
tileX.fitness.is_visible = functools.partial(tileX.fitness.is_visible, min_alt_deg=20.0)

case = sys.argv[1]
populationSize, generations = (int(sys.argv[2]) if len(sys.argv) > 2 else 40), (int(sys.argv[3]) if len(sys.argv) > 3 else 60)
location = co.EarthLocation(lat=28.761944 * u.deg, lon=-17.89 * u.deg, height=2200 * u.m)   # La Palma, tilepy's FollowupParameters_LST.ini.
nightStart = datetime(2026, 3, 18, 20, 40, 24, tzinfo=timezone.utc)                          # First slot of the tilepy run (tools/runTilepy.py).
if case == "A":
    telescope, genes, candidateNside, exposure = tl.Telescope(2.5, 1200.0, 4.0, 1.0), 4, 32, 1200.0
else:
    telescope, genes, candidateNside, exposure = tl.Telescope(0.5, 60.0, 1.0, 0.1), 30, 64, 60.0
nside = 128
probability = su.exampleSkymap("banana", nside=nside)
radius = telescope.fieldOfViewRadius


def visible(longitude, latitude, time_):
    """True when the direction (RA, Dec in degrees) is above 20 deg of altitude at La Palma at the given time (tilepy's zenith cut of 70 deg)."""
    sky = co.SkyCoord(longitude * u.deg, latitude * u.deg)
    return sky.transform_to(co.AltAz(obstime=Time(time_), location=location)).alt.deg > 20.0


def scoreOfChromosome(chromosome):
    """The common metric: union coverage of the visible genes and the slew-paid duration of the plan under v0's slew model."""
    covered = np.zeros(probability.size, dtype=bool)
    tilesUsed = []
    for gene in chromosome:
        if visible(gene["ra_deg"], gene["dec_deg"], gene["start_time"]):
            vector = hp.ang2vec(np.radians(90.0 - gene["dec_deg"]), np.radians(gene["ra_deg"]))
            covered[tl.discPixels(nside, vector, radius)] = True
            tilesUsed.append(vector)
    return float(probability[covered].sum()), len(tilesUsed), len(set((round(g["ra_deg"], 3), round(g["dec_deg"], 3)) for g in chromosome))


# Candidate tiles for tileX: grid pixels in the 90% region.
reduced = hp.ud_grade(probability, candidateNside, power=-2)
order = np.argsort(reduced)[::-1]
region = order[:np.searchsorted(np.cumsum(reduced[order]), 0.9) + 1]
longitude, latitude = pu.toLonLat(np.stack(hp.pix2vec(candidateNside, region), axis=1))
tilesFile = Path("/tmp") / f"tileX_tiles_{case}.txt"
np.savetxt(tilesFile, np.stack([longitude, latitude, reduced[region]], axis=1), fmt="%.6f")
print(f"case {case}: {genes} genes, {len(region)} candidate tiles, population {populationSize}, {generations} generations")

# ---- v0 (greedy rule of tilepy, then v0's choices) -------------------------------------------------------------------------------------------
start = time.perf_counter()
problem = tl.TileProblem(probability, radius, candidateNside)
firstTile = int(np.argmax(problem.gains))
firstSeconds = time.perf_counter() - start
tl_centers, tl_added = tl.greedyTiles(probability, radius, genes, candidateNside)
greedySeconds = time.perf_counter() - start
print(f"v0 greedy        : first tile {firstSeconds:7.3f} s, total {greedySeconds:7.3f} s, coverage (no visibility cut) {tl_added.sum():.4f}")
if case == "B":
    budget = float(genes) * exposure + 400.0
    start = time.perf_counter()
    aware = tl.slewAwarePlan(probability, telescope, budget, candidateNside)
    print(f"v0 slew-aware    : total {time.perf_counter() - start:7.3f} s, {len(aware[0])} tiles, coverage {aware[2].sum():.4f}, duration {aware[1][-1]:.0f} s")

# ---- tileX GA ---------------------------------------------------------------------------------------------------------------------------------
random.seed(0)
np.random.seed(0)
population = make_population(populationSize, genes, tilesFile, nightStart, exposure_s=exposure, min_gap_s=10.0, max_gap_s=30.0)
start = time.perf_counter()
history = []
for generation in range(generations):
    fitnesses = [compute_fitness(c, nightStart, location, None, probability, nside, radius_deg=radius) for c in population]
    best = population[int(np.argmax(fitnesses))]
    history.append((time.perf_counter() - start, max(fitnesses), scoreOfChromosome(best)[0]))
    population = evolve_population(population, fitnesses, retain_frac=0.4, mutation_rate=0.2, elitism=2)
fitnesses = [compute_fitness(c, nightStart, location, None, probability, nside, radius_deg=radius) for c in population]
best = population[int(np.argmax(fitnesses))]
total = time.perf_counter() - start
coverage, used, distinct = scoreOfChromosome(best)
print(f"tileX GA         : first pointing {total:7.1f} s (the plan exists only at the end), total {total:7.1f} s, coverage {coverage:.4f}, genes visible {used}/{genes}, distinct tiles {distinct}")
for index in (0, len(history) // 4, len(history) // 2, len(history) - 1):
    print(f"   generation {index:3d}: {history[index][0]:7.1f} s, best fitness {history[index][1]:8.3f}, coverage of its best plan {history[index][2]:.4f}")
