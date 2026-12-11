"""Plot helpers for the notebooks: a flat longitude-latitude view of a HEALPix map with tiles and tours. Naming: camelCase, angles in degrees."""
import healpy as hp
import numpy as np

import plotStyle


def toLonLat(vectors):
    """Right ascension and declination in degrees of unit vectors.

    Input: array of shape (n, 3) (or one vector). Output: a pair of arrays (α, δ), with α = atan2(y, x) wrapped to [0, 360) and δ = arcsin(z).
    """
    vectors = np.atleast_2d(vectors)
    return np.degrees(np.arctan2(vectors[:, 1], vectors[:, 0])) % 360.0, np.degrees(np.arcsin(np.clip(vectors[:, 2], -1, 1)))


def drawMap(axis, probability, extent=None, resolution=400, cmap=plotStyle.quantityColormaps["probability density"]):
    """Draw the probability density of a HEALPix map, in probability per deg², as a longitude-latitude image on a matplotlib axis.

    Inputs: the probability per pixel (summing to 1), extent = (lonMin, lonMax, latMin, latMax) in degrees (default: the full sky), the number of image
    samples per side, and the colormap. Returns the image, for a colorbar. The density is p_i · N / 41253 deg², where p_i is the probability of the pixel under each sample and N the number of pixels.
    """
    lonMin, lonMax, latMin, latMax = extent or (0.0, 360.0, -90.0, 90.0)
    lon, lat = np.meshgrid(np.linspace(lonMin, lonMax, resolution), np.linspace(latMax, latMin, resolution))
    nside = hp.npix2nside(probability.size)
    image = probability[hp.ang2pix(nside, np.radians(90.0 - lat), np.radians(lon % 360.0))] * probability.size / (4 * 180.0**2 / np.pi)
    mappable = axis.imshow(image, extent=(lonMin, lonMax, latMin, latMax), cmap=cmap, aspect="auto")
    axis.set_xlabel("RA (deg)")
    axis.set_ylabel("Dec (deg)")
    return mappable


def drawTour(axis, centers, fieldOfViewRadius, color=plotStyle.tourOnMapColor, label=None, circles=True):
    """Draw a visiting path through tile centres (unit vectors, in visiting order) as a line, with the first tile marked by a dot (colours from plotStyle).

    With circles=True, each tile is drawn as a circle of fieldOfViewRadius (deg), stretched by 1 / cos δ in right ascension (flat approximation,
    the stretch capped at 1 / 0.05 near the poles).
    """
    lon, lat = toLonLat(centers)
    axis.plot(lon, lat, "-", color=color, lw=0.8, label=label)
    axis.plot(lon[0], lat[0], "o", color=plotStyle.startOnMapColor, ms=5)
    if circles:
        angle = np.linspace(0, 2 * np.pi, 50)
        for x, y in zip(lon, lat):
            axis.plot(x + fieldOfViewRadius * np.cos(angle) / max(np.cos(np.radians(y)), 0.05), y + fieldOfViewRadius * np.sin(angle),
                      color=color, lw=0.3, alpha=0.6)


def extentOf(probability, margin=5.0, credibility=0.99):
    """Longitude-latitude box (lonMin, lonMax, latMin, latMax), in degrees, around the pixels that hold the given fraction of the probability,
    widened by margin degrees on every side. Only for maps that do not cross RA = 0."""
    nside = hp.npix2nside(probability.size)
    order = np.argsort(probability)[::-1]
    keep = order[:np.searchsorted(np.cumsum(probability[order]), credibility) + 1]
    lon, lat = toLonLat(np.stack(hp.pix2vec(nside, keep), axis=1))
    return lon.min() - margin, lon.max() + margin, max(lat.min() - margin, -90.0), min(lat.max() + margin, 90.0)


def drawSlotPlan(axis, probability, extent, tiles, added, altitudeGrid, radius, title, cutAltitude=20.0):
    """Draw one plan of the CTAO comparison: the probability map, each tile as a circle of `radius` degrees numbered by its slot, and the zenith-cut line
    (altitude cutAltitude degrees) at the start of each slot, dashed, in the colour of that slot's tile. Inputs: the RING map, the extent (deg), the tiles as
    (RA, Dec) pairs in slot order, the probability each adds, the output of ctaUtils.altitudeGrids, and a title. RA increases to the left. Returns the image."""
    import matplotlib.pyplot as plt
    longitude, latitude, altitudes = altitudeGrid
    slotColors = plt.cm.autumn(np.linspace(0.0, 0.8, max(len(tiles), 1)))
    image = drawMap(axis, probability, extent, resolution=400)
    for altitude, color in zip(altitudes, slotColors):
        axis.contour(longitude, latitude, altitude, levels=[cutAltitude], colors=[color], linewidths=1.0, linestyles="--")
    angle = np.linspace(0, 2 * np.pi, 100)
    for slot, ((ra, dec), color) in enumerate(zip(tiles, slotColors)):
        axis.plot(ra + radius * np.cos(angle) / np.cos(np.radians(dec)), dec + radius * np.sin(angle), color=color, lw=1.6)
        axis.text(ra, dec, str(slot + 1), color=color, ha="center", va="center", fontsize=11, fontweight="bold")
    axis.set_xlim(extent[1], extent[0])
    axis.set_title(f"{title}: union {sum(added):.3f}\nadded per slot " + ", ".join(f"{value:.3f}" for value in added), fontsize=9)
    return image


def _slotTime(slot):
    """astropy Time (UTC) of a slot start given as an ISO string, with or without a fraction of a second and a time zone."""
    from datetime import datetime
    from astropy.time import Time
    return Time(datetime.fromisoformat(str(slot)), scale="utc")


def altitudeGrids(extent, slotTimes, location, shape=(200, 300)):
    """Altitude in degrees over a longitude-latitude grid at each slot start, for drawing the zenith-cut line of every slot.

    Inputs: extent = (lonMin, lonMax, latMin, latMax) in degrees, slot times (ISO strings), the site, the grid shape (rows, columns).
    Output: (longitude grid, latitude grid, list of altitude grids, one per slot), all in degrees.
    """
    import astropy.coordinates as co
    import astropy.units as u
    longitude, latitude = np.meshgrid(np.linspace(extent[0], extent[1], shape[1]), np.linspace(extent[2], extent[3], shape[0]))
    sky = co.SkyCoord(longitude.ravel() * u.deg, latitude.ravel() * u.deg, frame="icrs")
    return longitude, latitude, [sky.transform_to(co.AltAz(obstime=_slotTime(slot), location=location)).alt.deg.reshape(longitude.shape) for slot in slotTimes]


def ringOrdered(problem):
    """The high-resolution map of a SlotProblem in RING ordering, for drawing with plotUtils."""
    return hp.reorder(problem.highResolution, n2r=True) if problem.isNested else problem.highResolution
