"""Plot conventions of the project: one colour and line style per plan or ordering method, one colormap per quantity, used by every notebook and script.

A reader can then identify a method across figures by its look alone. Line styles mark where a method comes from:
- solid: tilepy's own plans (its greedy order and its ranking), the baseline to beat;
- dashed: the methods of this project (shortest path, slew-aware plan, joint choice);
- dotted: naive references (raster scan, nearest neighbour);
- dash-dotted: other published planners (tileX's genetic algorithm).
The table is repeated in docs/MANUAL.md, section "Plot conventions"; a change here is applied to every figure.
"""
import matplotlib.pyplot as plt

# Colour (matplotlib's tab10 qualitative palette) and line style of each method, keyed by the name used in the notebooks.
methodStyles = {
    "tilepy greedy order": dict(color="tab:blue", linestyle="-"),
    "tilepy without repeated work": dict(color="tab:blue", linestyle="--"),     # tilepy's plan and colour, with this project's changes (dashed)
    "tilepy ranking": dict(color="tab:cyan", linestyle="-"),
    "TSP": dict(color="tab:orange", linestyle="--"),
    "v0 slew-aware": dict(color="tab:red", linestyle="--"),
    "v0 joint choice": dict(color="tab:green", linestyle="--"),
    "v0 joint slots and tiles": dict(color="tab:purple", linestyle="--"),
    "v0 tilepy's first pointing, then joint slots and tiles": dict(color="tab:pink", linestyle="--"),
    "nearest neighbour": dict(color="tab:olive", linestyle=":"),
    "raster scan": dict(color="tab:gray", linestyle=":"),
    "tileX GA, random start": dict(color="tab:brown", linestyle="-."),
    "tileX GA, seeded": dict(color="tab:brown", linestyle=(0, (5, 1, 1, 1, 1, 1))),   # dash-dot-dot: the same planner, started from tilepy's plan
}

# Names used for the same method in older code (tilingUtils.orderingsOfASet keys), mapped to the keys above.
methodAliases = {"greedy order (tilepy)": "tilepy greedy order", "snake raster": "raster scan", "tilepy greedy": "tilepy greedy order",
                 "slew-aware": "v0 slew-aware"}

# Colormap of each quantity drawn as an image or as colour-coded points.
quantityColormaps = {"probability density": "viridis", "90% area": "cividis"}

# Colour of each stage of a schedule in the stacked bars of the timing figures (matplotlib's Set2 palette, lighter than the method colours above).
stageColors = {"read": "#66c2a5", "regrid": "#a6d854", "altitudes": "#fc8d62", "discSums": "#8da0cb", "search": "#e78ac3", "other": "#b3b3b3"}

# Lines and markers drawn on the probability map: two colours chosen to differ from every colour of viridis, including for readers with colour-vision
# deficiencies (margins of 3.8 and 3.2 just-noticeable differences for the worst reader, from a perceptual colour-difference search).
tourOnMapColor = "#0000ff"
startOnMapColor = "#4c1800"


def styleOf(methodName):
    """Keyword arguments (color, linestyle) of matplotlib's plot and step for a method, looked up by its name or one of its older aliases.

    A name that starts with a known method (for example "tilepy ranking (alpha 1, beta 0.5)") takes that method's style. Raises KeyError for an unknown method,
    so a new method cannot be drawn without being given a style here first.
    """
    name = methodAliases.get(methodName, methodName)
    if name in methodStyles:
        return dict(methodStyles[name])
    for known in sorted(methodStyles, key=len, reverse=True):
        if name.startswith(known):
            return dict(methodStyles[known])
    raise KeyError(f"no plot style for method '{methodName}': add it to plotStyle.methodStyles")


def applyDefaults():
    """Figure defaults shared by the notebooks: resolution and font size."""
    plt.rcParams.update({"figure.dpi": 110, "font.size": 9})
