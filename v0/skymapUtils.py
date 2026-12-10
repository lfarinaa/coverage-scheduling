"""Synthetic gravitational-wave (GW) localisation maps on a HEALPix grid (Hierarchical Equal Area isoLatitude Pixelisation, healpy).

A real LIGO-Virgo-KAGRA (LVK) map is a banana: the arrival-time difference between two detectors fixes the angle to the baseline (a ring on
the sky), the timing error sets the ring width, and the amplitude ratio puts more probability on one part of the ring. A third detector
crosses the ring with a second one and breaks it into one or two blobs. The model here is exactly that: the probability density at a
sky direction x is modelled as a product of rings,

    p(x) ∝ Π_k exp(-(θ_k(x) - θ0_k)² / (2 σ_k²)) · exp(κ_k [cos(φ_k(x) - φ0_k) - 1]),

where
- p(x) is the probability per pixel at direction x, normalised to sum to 1 over the sky;
- k runs over the rings (one per detector baseline);
- θ_k(x) is the angle in degrees between x and the axis of baseline k;
- θ0_k is the ring opening angle in degrees, set by the arrival-time difference;
- σ_k is the ring width in degrees, set by the timing error;
- φ_k(x) is the azimuth of x around the axis of baseline k, in radians;
- φ0_k is the azimuth in radians where the ring is brightest;
- κ_k is the dimensionless von Mises concentration: 0 is a uniform ring, larger values make a shorter arc.

The model has the right topology and size for testing a tiling algorithm, not the right physics (no antenna patterns, no distance posterior).
Real maps are read with healpy in the same format.

Units: angles in degrees at the interface, radians inside, areas in square degrees. Naming: camelCase everywhere, no unit suffixes.
"""
import healpy as hp
import numpy as np

fullSkyArea = 4.0 * 180.0**2 / np.pi          # deg^2. Physical constant: 4 pi sr in square degrees (41253).


def unitVector(longitude, latitude):
    """Cartesian unit vector of a sky direction.

    Inputs: longitude (right ascension) and latitude (declination) in degrees, scalars or arrays of equal shape.
    Output: array of shape (3, ...) holding (cos δ cos α, cos δ sin α, sin δ), where α is the longitude and δ the latitude.
    """
    lon, lat = np.radians(longitude), np.radians(latitude)
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def ringGeometry(nside, axisLongitude, axisLatitude):
    """Angle from a ring axis and azimuth around it for every pixel of a HEALPix grid.

    Inputs: the HEALPix resolution nside (12 nside² pixels, RING ordering) and the axis direction in degrees.
    Output: a pair (θ, φ) of arrays over the pixels, where θ is the angle from the axis in degrees and φ the azimuth around the axis in radians,
    measured from the direction of the celestial pole projected onto the plane perpendicular to the axis (from the x axis when the axis is within 8 deg of a pole).
    The pair depends only on the axis, so it is computed once per ring and reused while the widths are scaled.
    """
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
    """Unnormalised density of one ring, from the precomputed (θ, φ) of ringGeometry.

    The density is modelled as exp(-(θ - θ0)² / (2 σ²)) · exp(κ [cos(φ - φ0) - 1]), where
    - θ and φ are the angle from the axis (deg) and the azimuth around it (rad) of each pixel;
    - θ0 is ringAngle, the opening angle of the ring in degrees;
    - σ is ringWidth, the Gaussian width of the ring in degrees;
    - φ0 is azimuthCenter, the azimuth of the brightest part in degrees;
    - κ is azimuthConcentration, the dimensionless von Mises concentration (0 is a uniform ring).
    The -1 inside the second exponential only keeps the numbers from overflowing; it cancels in the normalisation.
    Output: array over the pixels, maximum 1.
    """
    theta, azimuth = geometry
    return (np.exp(-0.5 * ((theta - ringAngle) / ringWidth) ** 2)
            * np.exp(azimuthConcentration * (np.cos(azimuth - np.radians(azimuthCenter)) - 1.0)))


def ringDensity(nside, axisLongitude, axisLatitude, ringAngle, ringWidth, azimuthCenter=0.0, azimuthConcentration=0.0):
    """Unnormalised density of one ring on a HEALPix grid of resolution nside: ringDensityFromGeometry applied to ringGeometry.

    All angles in degrees; see ringDensityFromGeometry for the formula and the meaning of each parameter.
    """
    return ringDensityFromGeometry(ringGeometry(nside, axisLongitude, axisLatitude), ringAngle, ringWidth, azimuthCenter, azimuthConcentration)


def normalise(density):
    """Probability per pixel, p_i = d_i / Σ_j d_j, where d_i is the unnormalised density of pixel i. The output sums to 1."""
    return density / density.sum()


def credibleArea(probability, credibility=0.9):
    """Area in deg² of the smallest set of pixels that holds the given fraction of the probability (the 90% credible area by default).

    The pixels are sorted by decreasing probability and counted until their cumulative sum reaches credibility times the total;
    the area is that count times the area of one pixel, 41253 deg² / (number of pixels).
    """
    order = np.argsort(probability)[::-1]
    cumulative = np.cumsum(probability[order])
    count = int(np.searchsorted(cumulative, credibility * cumulative[-1])) + 1
    return count * fullSkyArea / probability.size


def _product(geometries, rings, widthScale=1.0):
    """Unnormalised product of ring densities, Π_k ringDensityFromGeometry, with every ring width multiplied by the dimensionless widthScale.

    Inputs: one (θ, φ) geometry per ring and the ring dictionaries (keyword arguments of ringDensity). Output: array over the pixels.
    """
    density = np.ones(geometries[0][0].size)
    for geometry, ring in zip(geometries, rings):
        parameters = {key: value for key, value in ring.items() if key not in ("axisLongitude", "axisLatitude")}
        parameters["ringWidth"] = parameters["ringWidth"] * widthScale
        density = density * ringDensityFromGeometry(geometry, **parameters)
    return density


def ringProduct(nside, rings):
    """Normalised map (probability per pixel, summing to 1) on a grid of resolution nside, from a list of ring dictionaries
    (keyword arguments of ringDensity, without nside). The model is the product of rings of the module docstring."""
    geometries = [ringGeometry(nside, ring["axisLongitude"], ring["axisLatitude"]) for ring in rings]
    return normalise(_product(geometries, rings))


def scaleToArea(nside, rings, targetArea, credibility=0.9, searchNside=256):
    """Map whose credible area equals targetArea (deg²), made by scaling every ring width by one common factor.

    The factor is found by bisection in its logarithm between 0.005 and 50 (30 steps), on a grid of at most searchNside, so the area is right to about one
    pixel of that grid (0.05 deg² at nside 256); the factor is then applied at nside. A width that underflows to an empty map counts as too small.
    Output: probability per pixel on the nside grid, summing to 1.
    """
    coarse = min(nside, searchNside)
    geometries = [ringGeometry(coarse, ring["axisLongitude"], ring["axisLatitude"]) for ring in rings]
    low, high = 0.005, 50.0          # Bracket of the width factor: wide enough for 1 to 10^4 deg² with the example rings (Placeholder).
    for _ in range(30):              # 30 halvings of a factor-10^4 bracket in log: the factor to 3e-4 relative.
        middle = np.sqrt(low * high)
        density = _product(geometries, rings, middle)
        total = density.sum()
        area = credibleArea(density / total, credibility) if total > 0.0 else 0.0
        low, high = (middle, high) if area < targetArea else (low, middle)
    fine = [ringGeometry(nside, ring["axisLongitude"], ring["axisLatitude"]) for ring in rings] if nside != coarse else geometries
    return normalise(_product(fine, rings, np.sqrt(low * high)))


def exampleSkymap(kind, nside=128, area=None, azimuthConcentration=None):
    """One of three example maps, as probability per pixel (RING ordering) summing to 1.

    Inputs:
    - kind is "compact" (one blob from three crossing rings, default 50 deg²), "banana" (one uneven arc, 1000 deg²) or "ring" (an almost uniform ring, 5000 deg²);
    - nside is the HEALPix resolution;
    - area, if given, replaces the default 90% credible area in deg²;
    - azimuthConcentration, if given, replaces the dimensionless von Mises concentration of the banana or ring (larger means a shorter arc:
      4 gives an arc about 100 deg long, 30 about 20 deg).

    Placeholder shapes: the sizes follow typical LVK 90% areas (tens of deg² for good three-detector events, hundreds to thousands for
    two-detector ones [singer2014lvk], https://arxiv.org/abs/1304.0670); the axes and angles are arbitrary.
    """
    if kind == "compact":
        rings = [dict(axisLongitude=30.0, axisLatitude=20.0, ringAngle=60.0, ringWidth=1.0),          # Placeholder geometry
                 dict(axisLongitude=120.0, axisLatitude=-10.0, ringAngle=80.0, ringWidth=1.0),
                 dict(axisLongitude=200.0, axisLatitude=40.0, ringAngle=70.0, ringWidth=1.0)]
        defaultArea = 50.0
    elif kind == "banana":
        rings = [dict(axisLongitude=180.0, axisLatitude=0.0, ringAngle=55.0, ringWidth=1.0, azimuthCenter=60.0, azimuthConcentration=4.0)]   # Placeholder geometry
        defaultArea = 1000.0
    elif kind == "ring":
        rings = [dict(axisLongitude=30.0, axisLatitude=20.0, ringAngle=75.0, ringWidth=1.0, azimuthConcentration=0.3)]   # Placeholder geometry
        defaultArea = 5000.0
    else:
        raise ValueError(f"unknown kind {kind}")
    if azimuthConcentration is not None:
        rings = [dict(ring, azimuthConcentration=azimuthConcentration) if "azimuthConcentration" in ring else ring for ring in rings]
    return scaleToArea(nside, rings, defaultArea if area is None else area)
