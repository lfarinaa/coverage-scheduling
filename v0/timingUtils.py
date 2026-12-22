"""Helpers of the notebook on scheduling time (v0/schedulingTime.ipynb): altitudes from one rotation per moment, and the measured stages of each scheduler."""
import json

import astropy.units as u
import erfa
import numpy as np
from astropy.time import Time

# Stages of a schedule in the order they run, with the text used in tables and legends; colours are in plotStyle.stageColors.
stageLabels = {"read": "read the map file", "regrid": "regrid the map", "altitudes": "altitudes and visibility", "discSums": "probability in the discs",
               "search": "selection and ordering", "other": "region and dark time"}


def zenithDirection(moment, location):
    """Unit vector of the zenith of a site at a moment, in the axes of the International Celestial Reference System (ICRS), which RA and Dec refer to.

    It is z = Rᵀ n, where
    - n is the zenith of the site in Earth-fixed axes, (cos φ cos λ, cos φ sin λ, sin φ), with φ the geodetic latitude and λ the longitude;
    - R is the rotation from celestial to Earth-fixed axes at the moment (precession, nutation and the rotation of the Earth), from erfa.c2t06a, the
      International Astronomical Union routine that astropy uses. Polar motion (below 1 arcsec) is set to zero.
    Inputs: moment (timezone-aware datetime), location (astropy EarthLocation). Output: array of 3 numbers.
    """
    time = Time(moment)
    latitude, longitude = location.lat.to_value(u.rad), location.lon.to_value(u.rad)
    zenith = np.array([np.cos(latitude) * np.cos(longitude), np.cos(latitude) * np.sin(longitude), np.sin(latitude)])
    return erfa.c2t06a(time.tt.jd1, time.tt.jd2, time.ut1.jd1, time.ut1.jd2, 0.0, 0.0).T @ zenith


def altitudesByRotation(vectors, moment, location):
    """Altitudes in degrees of directions given as ICRS unit vectors (shape (n, 3)): arcsin(v · z), with z the zenith direction (zenithDirection).
    Leaves out aberration and the deflection of light by the Sun, which move a direction by less than 0.4 arcmin."""
    return np.degrees(np.arcsin(np.clip(vectors @ zenithDirection(moment, location), -1.0, 1.0)))


def altitudesWithoutPrecession(ra, dec, moment, location):
    """Altitudes in degrees from the textbook formula sin h = sin φ sin δ + cos φ cos δ cos(θ + λ - α), with α and δ the catalogue (ICRS) RA and Dec used
    as if they referred to the equator of the moment, θ the mean sidereal time at Greenwich, φ and λ the latitude and longitude. For comparison only."""
    latitude, longitude = location.lat.to_value(u.rad), location.lon.to_value(u.rad)
    hourAngle = Time(moment).sidereal_time("mean", "greenwich").to_value(u.rad) + longitude - np.radians(ra)
    sine = np.sin(latitude) * np.sin(np.radians(dec)) + np.cos(latitude) * np.cos(np.radians(dec)) * np.cos(hourAngle)
    return np.degrees(np.arcsin(np.clip(sine, -1.0, 1.0)))


def tilepyStages(run):
    """Seconds per stage (keys of stageLabels) of one tilepy run saved by tools/profileTilepy.py."""
    stages = {name: sum(values) for name, values in run["stages"].items()}
    return dict(read=stages["read"], regrid=stages["regrid"], altitudes=stages["zenithCut"], discSums=stages["discSums"], search=0.0,
                other=stages["region"] + stages["darkSlots"])


def tilepyFirstPointingSeconds(run):
    """Seconds from the map file to the first pointing of a saved tilepy run in which the first slot is used: everything before the slots, plus one slot."""
    stages = run["stages"]
    return sum(stages[name][0] for name in ("read", "regrid", "region", "darkSlots", "zenithCut", "discSums"))


def v0Stages(run):
    """Seconds per stage (keys of stageLabels) of one v0 slew-aware run saved by tools/timeSlewAwareAddendum.py."""
    return dict(read=run["read"], regrid=run["regrid"], altitudes=run["altitudeCut"], discSums=run["candidates"], search=run["plan"], other=0.0)


def loadProfiles(root):
    """The saved measurements: (addendum profile, LST timings, LST pointing checks, v0 stage timings), from output/ under the repository root (a Path)."""
    profiling = root / "output" / "profiling"
    return tuple(json.loads(path.read_text()) for path in (profiling / "addendum.json", profiling / "lstTimes.json", profiling / "lstPointings.json",
                                                           root / "output" / "addendum" / "timing" / "v0.json"))
