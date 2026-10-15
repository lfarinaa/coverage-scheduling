"""Builds v0/athenaWfi.ipynb (unexecuted). Execute it with:
    jupyter nbconvert --to notebook --execute --inplace v0/athenaWfi.ipynb      (and check that the exit code is 0)"""
import nbformat as nbf
from pathlib import Path

cells = []
md = lambda text: cells.append(nbf.v4.new_markdown_cell(text.strip()))
code = lambda text: cells.append(nbf.v4.new_code_cell(text.strip()))

md("""
# Athena WFI: following up a 10 deg² gravitational-wave region

The papers ([Ronchini et al. 2022](https://arxiv.org/abs/2204.01746), the [Athena multi-messenger white paper](https://arxiv.org/abs/2110.15677)) tile a GW region of
up to 10 deg² with the **WFI** (0.4 deg², square) in a raster, 1e4 s per tile. The X-IFU follows a counterpart later and is not used to tile. Here the raster is compared with a
probability-ordered plan (tilepy's selection rule) and with the slew-aware plan of v0, on synthetic 10 deg² maps. Every telescope number has its source in `PARAMETERS.md`.

The figure of merit is the one agreed for v0: **the probability covered within a time budget**, here the time after the trigger. The source fades, so a tile observed later is worth less;
the budget stands in for that (the time weight is a hook in `figureOfMerit`).

**Ordering for this figure of merit.** The shortest tour (TSP) minimises the total slew time. The covered probability at an early time wants the heavy tiles first, which is
the minimum-latency problem (probability-weighted waiting time). With 1e4 s exposures and slews of seconds the two differ a lot, and the first version of the slew-aware plan, which used
the shortest tour, lost to a plain probability order. `slewAwarePlan` now tries both orders and keeps the one that covers most inside the budget (ties to the lower latency).
""")
code("""
import sys, time, pathlib
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, str(pathlib.Path.cwd() / "v0") if (pathlib.Path.cwd() / "v0").exists() else str(pathlib.Path.cwd()))
import skymapUtils as su, tilingUtils as tl, plotUtils as pu
plt.rcParams.update({"figure.dpi": 110, "font.size": 9})

day = 86400.0
tooDelay = 4.0 * 3600.0           # s. Athena target-of-opportunity response: 4 h [nandra2013athena Table 7.1, ronchini2022perspectives].
wfiArea = 0.4                     # deg^2, WFI field of view [carrera2021athenaMM Sect. 3.3.2]. The detector is 40 x 40 arcmin: a square, with sides along RA and Dec here (the roll angle is ignored).
halfSide = 0.5 * np.sqrt(wfiArea)   # deg
exposure = 1.0e4                  # s per tile [ronchini2022perspectives Sect. 3.3; the white paper has 9 ks].
slewRate = 1.0 / 60.0             # deg/s: 1 deg/min [nandra2013athena Table 7.1]. The white paper's LISA case assumes 4 deg/min.
acceleration = 0.01               # deg/s^2. Placeholder (it only rounds the start and end of a slew: 0.03 deg is the ramp).
deadTime = 1800.0                 # s per tile. NOT a mission value: the only per-tile dead time in the papers is the 30 min that [ronchini2022perspectives] Sect. 3.3 assumes "to slew from one sub-region of the mosaic to the adjacent one",
                                  # citing the ESA proposal, whose Table 7.1 lists 0.5 h only as the post-slew settling of a ToO acquisition for the X-IFU. The white paper has no dead time (4 deg/min agility). Used below only as a sensitivity.

scenarios = {"slew only (1 deg/min)": tl.Telescope(halfSide, exposure, slewRate, acceleration, square=True),
             "slew + 30 min per tile (Ronchini assumption, sensitivity)": tl.Telescope(halfSide, exposure + deadTime, slewRate, acceleration, square=True)}
maps = {"compact 10 deg²": su.exampleSkymap("compact", nside=512, area=10.0),
        "arc 10 deg²": su.exampleSkymap("banana", nside=512, area=10.0, azimuthConcentration=30.0)}
for name, probability in maps.items():
    print(f"{name}: 90% area {su.credibleArea(probability):.2f} deg², {su.credibleArea(probability) / wfiArea:.1f} WFI fields")
""")
md("## 1. The plans")
code("""
plans = {}
budget = 3.0 * day            # the plans of the curves are built for 3 days (the white paper covers 10 deg² in about 3 days)
for scenario, telescope in scenarios.items():
    for mapName, probability in maps.items():
        row = {}
        for planName, planner in (("raster scan", lambda p, t: tl.rasterPlan(p, t)),
                                  ("tilepy greedy order", lambda p, t: tl.tilepyPlan(p, t, budget, 128)),
                                  ("v0 slew-aware", lambda p, t: tl.slewAwarePlan(p, t, budget, 128))):
            start = time.perf_counter()
            centers, times, added = planner(probability, telescope)
            row[planName] = (centers, times + tooDelay, added, time.perf_counter() - start)
        plans[(scenario, mapName)] = row

fig, axes = plt.subplots(2, 3, figsize=(13, 7.5))
for axis, (mapName, probability) in zip(axes[:, 0], maps.items()):
    pu.drawMap(axis, probability, pu.extentOf(probability, 0.5, 0.999), resolution=300)
    axis.set_title(mapName)
for row, (mapName, probability) in enumerate(maps.items()):
    for column, planName in ((1, "raster scan"), (2, "v0 slew-aware")):
        centers = plans[("slew only (1 deg/min)", mapName)][planName][0]
        axis = axes[row, column]
        pu.drawMap(axis, probability, pu.extentOf(probability, 0.5, 0.999), resolution=300)
        pu.drawTour(axis, centers[:30], halfSide, circles=False)
        axis.set_title(f"{planName}: first 30 of {len(centers)} tiles")
fig.tight_layout()
""")
md("## 2. Covered probability against time after the trigger")
code("""
fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, sharey="row")
for row, mapName in enumerate(maps):
    for column, scenario in enumerate(scenarios):
        axis = axes[row, column]
        for planName, (centers, times, added, seconds) in plans[(scenario, mapName)].items():
            axis.step(np.concatenate([[0.0], times / day]), np.concatenate([[0.0], np.cumsum(added)]), where="post", label=planName)
        axis.set_title(f"{mapName}, {scenario}"); axis.set_xlim(0, 4); axis.axvline(3, color="grey", lw=0.5, ls=":")
        if row == 1: axis.set_xlabel("days after the trigger")
        if column == 0: axis.set_ylabel("covered probability")
axes[0, 0].legend(loc="lower right")
fig.tight_layout()
""")
md("""
## 3. The numbers: covered probability within a budget, time to reach a level, time to compute

The white paper covers 10 deg² "in about 3 days"; the BNS paper allows the source to be found while the afterglow is bright enough (hours to days).
""")
md("""
The slew-aware plan depends on its budget (it fills the time it is given), so for the table it is rebuilt for each budget; the raster and the probability order do not depend on it.
""")
code("""
awareByBudget = {(scenario, mapName, days): tl.slewAwarePlan(probability, telescope, days * day - tooDelay, 128)
                 for scenario, telescope in scenarios.items() for mapName, probability in maps.items() for days in (1, 2, 3)}
""")
code("""
print(f"{'case':58s} {'P(1 d)':>7s} {'P(2 d)':>7s} {'P(3 d)':>7s} {'t(50%)':>8s} {'t(80%)':>8s} {'tiles/3d':>9s} {'compute':>8s}")
for (scenario, mapName), row in plans.items():
    for planName, (centers, times, added, seconds) in row.items():
        cumulative = np.cumsum(added)
        if planName == "v0 slew-aware":
            covered = lambda days, scenario=scenario, mapName=mapName: tl.figureOfMerit(awareByBudget[(scenario, mapName, days)][1] + tooDelay, awareByBudget[(scenario, mapName, days)][2], days * day)
        else:
            covered = lambda days, times=times, added=added: tl.figureOfMerit(times, added, days * day)
        reach = lambda level: f"{times[np.searchsorted(cumulative, level)] / day:6.2f} d" if cumulative[-1] >= level else "     -  "
        print(f"{mapName + ' | ' + ('slew' if scenario.startswith('slew only') else 'slew+30min') + ' | ' + planName:58s} {covered(1):7.3f} {covered(2):7.3f} {covered(3):7.3f} {reach(0.5):>8s} {reach(0.8):>8s} {int((times <= 3 * day).sum()):9d} {seconds:7.2f}s")
""")
md("""
**Sensitivity to a per-tile overhead.** No source gives a dead time for a step of the raster, so the table above has one baseline (slew only, the ESA requirement and the white paper) and one
sensitivity at the 30 minutes that Ronchini et al. assume. The scan below varies the overhead per tile from none to one hour.
""")
code("""
probability = maps["compact 10 deg²"]
print(f"{'overhead per tile':>18s} {'raster P(3 d)':>14s} {'probability order P(3 d)':>25s} {'tiles in 3 d':>13s}")
for overhead in (0.0, 600.0, 1800.0, 3600.0):
    telescope = tl.Telescope(halfSide, exposure + overhead, slewRate, acceleration, square=True)
    raster = tl.rasterPlan(probability, telescope); ordered = tl.tilepyPlan(probability, telescope, 3 * day - tooDelay, 128)
    print(f"{overhead / 60:15.0f} min {tl.figureOfMerit(raster[1] + tooDelay, raster[2], 3 * day):14.3f} {tl.figureOfMerit(ordered[1] + tooDelay, ordered[2], 3 * day):25.3f} {int((ordered[1] + tooDelay <= 3 * day).sum()):13d}")
""")
md("""
Reading the table: the raster covers the whole region eventually, but it spends its first days on tiles in the order of the lattice, not of the probability.
With 1e4 s per tile and a slew of about 40 s (1 deg/min over about 0.6 deg), the slews are 0.4% of the time, so the **order** does not matter and the slew-aware plan
equals the probability-ordered one. A dead time per tile, whatever its value, is a constant per tile, so it does not change the order, only how many tiles fit in a given time.
What matters here is **which tiles come first**.
""")
nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}})
Path(__file__).resolve().parent.parent.joinpath("v0", "athenaWfi.ipynb").write_text(nbf.writes(nb))
