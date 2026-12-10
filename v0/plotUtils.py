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
