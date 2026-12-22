"""A variant of tilepy's 2D scheduler that skips repeated work, to measure how much of tilepy's time is repetition (v0/schedulingTime.ipynb).

tilepy itself still runs (PGWinFoV, its map reading, its region, its slots). While the context manager withoutRepeats() is active, two of the functions it
calls at every slot are replaced by versions that give the same answer from less work:
- ZenithAngleCut asks whether the probability above the zenith cut reaches minProbcut. The replacement first adds up only the candidate centres (the 90%
  region). When they already reach the threshold the answer is yes, because the rest of the sky can only add probability. Otherwise the altitude of every
  pixel comes from one rotation (timingUtils.altitudesByRotation), which stays within altitudeMargin of astropy's: the probability above the limit plus the
  margin and above the limit minus the margin enclose tilepy's sum. Only when minProbcut falls between the two does tilepy's own function decide.
- ComputeProbability2D sums the uncovered probability in the disc around every visible candidate. The replacement keeps each sum and recomputes it only when
  a newly scheduled disc can overlap it (centres closer than two radii).
Both use the same altitudes of the candidates, computed once per slot with astropy as in tilepy. Dark time only: grey time, user constraints, occultation and
plots are not supported and raise an error. Needs the tilepy environment (.venv).
"""
import sys
from contextlib import contextmanager
from pathlib import Path

import astropy.coordinates as co
import astropy.units as u
import healpy as hp
import numpy as np
from tilepy.include import TilingDetermination

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "v0"))
from timingUtils import altitudesByRotation

tilepyZenithAngleCut = TilingDetermination.ZenithAngleCut
tilepyGetRegionPixReduced = TilingDetermination.GetRegionPixReduced
altitudeMargin = 0.02           # deg, three times the largest difference from astropy measured in v0/schedulingTime.ipynb (0.35 arcmin, mostly aberration)
overlapMargin = 0.01            # deg, added to two radii so that rounding never leaves out a disc that overlaps


class ReusedWork:
    """What is kept between the slots of one PGWinFoV call: the candidate centres, their altitudes at the current slot, and the sum in each disc.

    Attributes: ra, dec (deg) and vectors (unit vectors) of the candidates; pixels (their index on the reduced grid); gains (uncovered probability in each
    disc, NaN until first needed); covered (True for the high-resolution pixels already observed); discEvaluations (number of discs summed so far);
    wholeSkyTests (number of slots decided from the altitude of every pixel by rotation); tilepyTests (number of slots left to tilepy's own function).
    """

    def __init__(self):
        """Start with no candidates; they are known when tilepy computes its credible region."""
        self.ra = self.dec = self.vectors = self.pixels = self.gains = self.covered = self.skyVectors = None
        self.altitudeTime = self.altitudes = None
        self.discEvaluations = self.wholeSkyTests = self.tilepyTests = 0

    def region(self, probability, percentage, nside, scheme):
        """tilepy's GetRegionPixReduced, with the centres it returns (RA, Dec in degrees) kept for the later steps."""
        ra, dec, area = tilepyGetRegionPixReduced(probability, percentage, nside, scheme)
        self.ra, self.dec = ra, dec
        self.vectors = hp.ang2vec(ra, dec, lonlat=True)
        self.gains = np.full(len(ra), np.nan)
        return ra, dec, area

    def candidateAltitudes(self, time, obspar):
        """Altitudes in degrees of the candidate centres at a slot start, from astropy, computed once per slot."""
        if self.altitudeTime != time:
            frame = co.AltAz(obstime=time, location=obspar.location)
            self.altitudes = co.SkyCoord(self.ra, self.dec, frame="icrs", unit=(u.deg, u.deg)).transform_to(frame).alt.value
            self.altitudeTime = time
        return self.altitudes

    def zenithAngleCut(self, probability, isNested, time, obspar):
        """Replacement of ZenithAngleCut: (whether the slot is usable, probability per pixel used for the decision). See the module docstring."""
        if obspar.useGreytime:
            raise NotImplementedError("dark time only")
        if self.pixels is None:
            self.pixels = hp.ang2pix(obspar.reducedNside, self.ra, self.dec, nest=isNested, lonlat=True)
        visible = self.pixels[self.candidateAltitudes(time, obspar) >= 90.0 - obspar.maxZenith]
        if probability[visible].sum() >= obspar.minProbcut:
            return True, probability[visible]
        self.wholeSkyTests += 1
        if self.skyVectors is None:
            self.skyVectors = np.stack(hp.pix2vec(obspar.reducedNside, np.arange(probability.size), nest=isNested), axis=1)
        altitudes = altitudesByRotation(self.skyVectors, time, obspar.location)
        limit = 90.0 - obspar.maxZenith
        surely, possibly = (probability[altitudes > limit + margin].sum() for margin in (altitudeMargin, -altitudeMargin))
        if surely >= obspar.minProbcut or possibly < obspar.minProbcut:
            return bool(surely >= obspar.minProbcut), probability[altitudes > limit]
        self.tilepyTests += 1
        return tilepyZenithAngleCut(probability, isNested, time, obspar)

    def discSum(self, candidate, highResolution, obspar, isNested):
        """Uncovered probability inside the disc of one candidate, summed over the pixels in the order tilepy uses, so the result is the same number."""
        disc = hp.query_disc(obspar.HRnside, self.vectors[candidate], np.radians(obspar.FOV), nest=isNested)
        self.discEvaluations += 1
        return highResolution[disc if self.covered is None else disc[~self.covered[disc]]].sum()

    def computeProbability2D(self, obspar, probability, isNested, highResolution, radecs, time, observedPixels, observedPixelsHighResolution, counter,
                             dirName, occultedPixels=None):
        """Replacement of ComputeProbability2D: (probability of the best tile, its centre as a SkyCoord or None, the two lists of observed pixels)."""
        if obspar.useGreytime or obspar.doPlot or occultedPixels is not None or getattr(obspar, "userConstraints", None):
            raise NotImplementedError("dark time, no plots, no occultation and no user constraints only")
        visible = np.where(self.candidateAltitudes(time, obspar) > 90.0 - obspar.maxZenith)[0]
        for candidate in visible[np.isnan(self.gains[visible])]:
            self.gains[candidate] = self.discSum(candidate, highResolution, obspar, isNested)
        # tilepy leaves out candidates inside an observed disc, unless that would leave none.
        free = visible[~np.isin(self.pixels[visible], observedPixels)]
        ordered = free if free.size else visible
        for _ in range(2):      # tilepy sorts twice; the same two sorts give the same choice when two discs hold equal probability
            ordered = ordered[np.flipud(np.argsort(self.gains[ordered]))]
        if ordered.size == 0:
            return 0.0, None, observedPixels, observedPixelsHighResolution
        best = ordered[0]
        bestProbability = float(self.gains[best])
        if bestProbability >= obspar.minProbcut:
            if self.covered is None:
                self.covered = np.zeros(highResolution.size, dtype=bool)
            disc = hp.query_disc(obspar.HRnside, self.vectors[best], np.radians(obspar.FOV), nest=isNested)
            self.covered[disc] = True
            observedPixelsHighResolution.extend(disc)
            observedPixels.extend(hp.query_disc(obspar.reducedNside, self.vectors[best], np.radians(obspar.FOV), nest=isNested))
            overlapping = self.vectors @ self.vectors[best] > np.cos(np.radians(min(2.0 * obspar.FOV + overlapMargin, 180.0)))
            self.gains[overlapping] = np.nan        # recomputed when next visible
        centre = co.SkyCoord(self.ra[best], self.dec[best], frame="icrs", unit=(u.deg, u.deg))
        return bestProbability, centre, observedPixels, observedPixelsHighResolution


@contextmanager
def withoutRepeats():
    """While active, one call of tilepy's PGWinFoV uses the replacements above. Yields the ReusedWork of that call; tilepy is restored on exit."""
    work = ReusedWork()
    originals = {name: getattr(TilingDetermination, name) for name in ("GetRegionPixReduced", "ZenithAngleCut", "ComputeProbability2D")}
    TilingDetermination.GetRegionPixReduced = work.region
    TilingDetermination.ZenithAngleCut = work.zenithAngleCut
    TilingDetermination.ComputeProbability2D = work.computeProbability2D
    try:
        yield work
    finally:
        for name, function in originals.items():
            setattr(TilingDetermination, name, function)
