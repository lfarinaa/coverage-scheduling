"""Synthetic gravitational-wave localisation maps on a HEALPix grid: the "source extension generator".

A real LIGO-Virgo-KAGRA map is a banana: the arrival-time difference between two detectors fixes the angle to the baseline (a ring on the
sky), the timing error sets the ring width, and the amplitude ratio puts more probability on one part of the ring. A third detector
crosses the ring with a second one and breaks it into one or two blobs. The model here is exactly that, a product of rings,

    p(x) proportional to  prod_k  exp( -(theta_k(x) - ringAngle_k)^2 / (2 ringWidth_k^2) ) * exp( kappa_k cos(phi_k(x) - phi0_k) ),

with theta_k the angle from the axis of baseline k and phi_k the azimuth around it. It has the right topology and size for testing a tiling
algorithm, not the right physics (no antenna patterns, no distance posterior). Real maps are read with healpy in the same format.

Units: angles in degrees at the interface, radians inside, areas in square degrees. Naming: camelCase everywhere, no unit suffixes.
"""
import healpy as hp
import numpy as np

fullSkyArea = 4.0 * 180.0**2 / np.pi          # deg^2. Physical constant: 4 pi sr in square degrees (41253).


def unitVector(longitude, latitude):
    """Unit vector of a direction given in degrees (right ascension, declination)."""
    lon, lat = np.radians(longitude), np.radians(latitude)
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def ringGeometry(nside, axisLongitude, axisLatitude):
    """Angle from the axis (deg) and azimuth around it (rad, from the direction of increasing RA towards the north) of every pixel. Depends only on the axis,
    so it is computed once per ring and reused while the widths are scaled."""
    axis = unitVector(axisLongitude, axisLatitude)
    x, y, z = hp.pix2vec(nside, np.arange(hp.nside2npix(nside)))
    pixels = np.stack([x, y, z])
    theta = np.degrees(np.arccos(np.clip(axis @ pixels, -1.0, 1.0)))
    # Azimuth around the axis, measured from the direction of the pole projected onto the plane perpendicular to the axis.
    reference = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.99 else np.array([1.0, 0.0, 0.0])
    east = np.cross(reference, axis)
    east /= np.linalg.norm(east)
    north = np.cross(axis, east)
    return theta, np.arctan2(north @ pixels, east @ pixels)


def ringDensityFromGeometry(geometry, ringAngle, ringWidth, azimuthCenter=0.0, azimuthConcentration=0.0):
    theta, azimuth = geometry
    return (np.exp(-0.5 * ((theta - ringAngle) / ringWidth) ** 2)
            * np.exp(azimuthConcentration * (np.cos(azimuth - np.radians(azimuthCenter)) - 1.0)))   # the -1 only keeps the numbers from overflowing


def ringDensity(nside, axisLongitude, axisLatitude, ringAngle, ringWidth, azimuthCenter=0.0, azimuthConcentration=0.0):
    """Unnormalised density of one ring: Gaussian in the angle from the axis, von Mises in the azimuth around it. Degrees in."""
    return ringDensityFromGeometry(ringGeometry(nside, axisLongitude, axisLatitude), ringAngle, ringWidth, azimuthCenter, azimuthConcentration)


def normalise(density):
    """Probability per pixel, summing to 1."""
    return density / density.sum()


def credibleArea(probability, credibility=0.9):
    """Area in deg^2 of the smallest set of pixels that holds the given probability."""
    order = np.argsort(probability)[::-1]
    cumulative = np.cumsum(probability[order])
    count = int(np.searchsorted(cumulative, credibility * cumulative[-1])) + 1
    return count * fullSkyArea / probability.size


def _product(geometries, rings, widthScale=1.0):
    density = np.ones(geometries[0][0].size)
    for geometry, ring in zip(geometries, rings):
        parameters = {key: value for key, value in ring.items() if key not in ("axisLongitude", "axisLatitude")}
        parameters["ringWidth"] = parameters["ringWidth"] * widthScale
        density = density * ringDensityFromGeometry(geometry, **parameters)
    return density


def ringProduct(nside, rings):
    """Normalised map from a list of ring dictionaries (keyword arguments of ringDensity, without nside)."""
    geometries = [ringGeometry(nside, ring["axisLongitude"], ring["axisLatitude"]) for ring in rings]
    return normalise(_product(geometries, rings))


def scaleToArea(nside, rings, targetArea, credibility=0.9, searchNside=256):
    """Scale every ring width by one common factor, found by bisection, until the credible area equals targetArea (deg^2).
    The search runs on a grid of at most searchNside (the area is then right to a pixel of that grid, 0.05 deg^2 at 256) and the factor is applied at nside."""
    coarse = min(nside, searchNside)
    geometries = [ringGeometry(coarse, ring["axisLongitude"], ring["axisLatitude"]) for ring in rings]
    low, high = 0.005, 50.0
    for _ in range(30):
        middle = np.sqrt(low * high)
        density = _product(geometries, rings, middle)
        total = density.sum()
        area = credibleArea(density / total, credibility) if total > 0.0 else 0.0   # a width that underflows to nothing counts as too small
        low, high = (middle, high) if area < targetArea else (low, middle)
    fine = [ringGeometry(nside, ring["axisLongitude"], ring["axisLatitude"]) for ring in rings] if nside != coarse else geometries
    return normalise(_product(fine, rings, np.sqrt(low * high)))


def exampleSkymap(kind, nside=128, area=None, azimuthConcentration=None):
    """Three example maps. kind is "compact" (one blob, three detectors), "banana" (two detectors, uneven arc) or "ring" (almost uniform ring).
    azimuthConcentration, if given, replaces the one of the banana or ring (larger means a shorter arc: 4 gives an arc about 100 deg long, 30 about 20 deg).

    Placeholder shapes: the sizes follow typical LVK 90% areas (tens of deg^2 for good three-detector events, hundreds to thousands for
    two-detector ones, see the LVK observing scenarios, https://arxiv.org/abs/1304.0670), the geometry is arbitrary.
    """
    if kind == "compact":
        rings = [dict(axisLongitude=30.0, axisLatitude=20.0, ringAngle=60.0, ringWidth=1.0),
                 dict(axisLongitude=120.0, axisLatitude=-10.0, ringAngle=80.0, ringWidth=1.0),
                 dict(axisLongitude=200.0, axisLatitude=40.0, ringAngle=70.0, ringWidth=1.0)]
        defaultArea = 50.0
    elif kind == "banana":
        rings = [dict(axisLongitude=180.0, axisLatitude=0.0, ringAngle=55.0, ringWidth=1.0, azimuthCenter=60.0, azimuthConcentration=4.0)]
        defaultArea = 1000.0
    elif kind == "ring":
        rings = [dict(axisLongitude=30.0, axisLatitude=20.0, ringAngle=75.0, ringWidth=1.0, azimuthConcentration=0.3)]
        defaultArea = 5000.0
    else:
        raise ValueError(f"unknown kind {kind}")
    if azimuthConcentration is not None:
        rings = [dict(ring, azimuthConcentration=azimuthConcentration) if "azimuthConcentration" in ring else ring for ring in rings]
    return scaleToArea(nside, rings, defaultArea if area is None else area)
