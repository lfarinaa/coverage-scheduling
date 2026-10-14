"""Builds v0/slewAwareTiling.ipynb (unexecuted). Execute it with:
    jupyter nbconvert --to notebook --execute --inplace v0/slewAwareTiling.ipynb      (and check that the exit code is 0)
The notebook source lives here as plain text so that it is reviewable; the committed notebook has no outputs (nbstripout)."""
import nbformat as nbf
from pathlib import Path

cells = []
md = lambda text: cells.append(nbf.v4.new_markdown_cell(text.strip()))
code = lambda text: cells.append(nbf.v4.new_code_cell(text.strip()))

md("""
# Slew-aware tiling against tilepy's greedy order

Everything here uses **placeholder** telescope numbers (see `PARAMETERS.md`) and synthetic sky maps. The question is how much a plan gains by
paying for the slews, and where the gain comes from: the **order** of the same tiles, or the **selection** of the tiles.
""")
code("""
import sys, time, pathlib
import numpy as np
import matplotlib.pyplot as plt
sys.path.insert(0, str(pathlib.Path.cwd() / "v0") if (pathlib.Path.cwd() / "v0").exists() else str(pathlib.Path.cwd()))
import skymapUtils as su, tilingUtils as tl, tspUtils as tsp, plotUtils as pu
plt.rcParams.update({"figure.dpi": 110, "font.size": 9})

# tilepy's LST configuration (examples/config/FollowupParameters_LST.ini): FOV = 2.5 (radius, deg), duration = 20 (min), maxRuns = 4.
lst = tl.Telescope(fieldOfViewRadius=2.5, exposure=1200.0, maxRate=4.0, acceleration=1.0)   # slew values: Placeholder
# A small field of view where the slew matters. Placeholder: not a real instrument (the Athena X-IFU is 5 arcmin across, see ROADMAP).
small = tl.Telescope(fieldOfViewRadius=0.5, exposure=60.0, maxRate=1.0, acceleration=0.1)
""")
md("## 1. The three example maps")
code("""
maps = {kind: su.exampleSkymap(kind, nside=128) for kind in ("compact", "banana", "ring")}
fig, axes = plt.subplots(1, 3, figsize=(12, 3.2))
for axis, (kind, probability) in zip(axes, maps.items()):
    pu.drawMap(axis, probability, pu.extentOf(probability, 3.0, 0.995))
    axis.set_title(f"{kind}: 90% area {su.credibleArea(probability):.0f} deg$^2$")
fig.tight_layout()
""")
md("""
## 2. Same tiles, different order (banana map, small field of view)

The tile set is tilepy's greedy selection of 40 tiles. Only the order changes. The telescope starts on the most probable tile (red dot).
""")
code("""
probability = maps["banana"]
centers, _ = tl.greedyTiles(probability, small.fieldOfViewRadius, 40, candidateNside=64)
orderings = tl.orderingsOfASet(probability, centers, small)
# tilepy 3.0.8 also reorders the tiles of space observatories (doRank in the configuration, Ranking_Space and Ranking_Space_AI). Both are re-implemented in tilingUtils.
_, addedByGreedy = tl.greedyTiles(probability, small.fieldOfViewRadius, 40, candidateNside=64)
slewOfSet = small.slew(tl.separationMatrix(centers))
for label, order in (("tilepy ranking (alpha 1, beta 0.5)", tl.tilepyRankingOrder(centers, addedByGreedy, 1.0, 0.5)), ("tilepy clustering", tl.tilepyClusterOrder(centers, addedByGreedy))):
    orderings[label] = (order, tl.timeline(slewOfSet, order, small.exposure), tl.coverageInOrder(probability, centers, small.fieldOfViewRadius, order))
fig, axes = plt.subplots(2, 3, figsize=(13, 7), sharex=True, sharey=True); axes = axes.ravel()
extent = pu.extentOf(probability, 2.0, 0.9)
for axis, (name, (order, times, added)) in zip(axes, orderings.items()):
    pu.drawMap(axis, probability, extent)
    pu.drawTour(axis, centers[order], small.fieldOfViewRadius, circles=False)
    axis.set_title(f"{name}\\n{times[-1]:.0f} s, P = {added.sum():.3f}")
fig.tight_layout()
fig, axis = plt.subplots(figsize=(5.5, 3.2))
for name, (order, times, added) in orderings.items():
    axis.step(times / 60.0, np.cumsum(added), where="post", label=name)
axis.set_xlabel("time (min)"); axis.set_ylabel("covered probability"); axis.legend(); fig.tight_layout()
""")
code("""
for name, (order, times, added) in orderings.items():
    print(f"{name:38s} slew time {times[-1] - len(order) * small.exposure:7.0f} s")
""")
md("""
All orders cover the same probability, so the only possible gain is the slew time. For the LST configuration of tilepy the tiles last 20 minutes
and the slews take seconds, so **order does not matter there** (next cell). It matters when the exposure is short against the slew and settle time.
""")
code("""
centers, _ = tl.greedyTiles(probability, lst.fieldOfViewRadius, 4, candidateNside=32)
for name, (order, times, added) in tl.orderingsOfASet(probability, centers, lst).items():
    print(f"{name:24s} total {times[-1]:7.0f} s   slew share {(times[-1] - 4 * lst.exposure) / times[-1] * 100:4.1f} %")
""")
md("""
## 3. Selection that pays for the slews

`slewAwarePlan` takes, from where the telescope stands, the tile with the best gain per second (exposure plus slew), reorders the set as a TSP
path, which frees time, and keeps filling until the budget is spent. `tilepyPlan` is tilepy's greedy order with the slews paid in the clock.
""")
code("""
budget = 3 * 3600.0
fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))
extent = pu.extentOf(probability, 2.0, 0.95)
results = {}
for name, planner in (("tilepy greedy", tl.tilepyPlan), ("slew-aware", tl.slewAwarePlan)):
    start = time.perf_counter()
    results[name] = planner(probability, small, budget, candidateNside=64)
    results[name] += (time.perf_counter() - start,)
for axis, (name, (planCenters, times, added, seconds)) in zip(axes, results.items()):
    pu.drawMap(axis, probability, extent)
    pu.drawTour(axis, planCenters, small.fieldOfViewRadius, circles=False)
    axis.set_title(f"{name}: {len(planCenters)} tiles, P = {added.sum():.3f}\\n(computed in {seconds:.2f} s)")
for name, (planCenters, times, added, seconds) in results.items():
    axes[2].step(times / 60.0, np.cumsum(added), where="post", label=name)
axes[2].set_xlabel("time (min)"); axes[2].set_ylabel("covered probability"); axes[2].legend()
fig.tight_layout()
""")
md("""
## 4. How the gain depends on the slew speed

The slew speed and acceleration are placeholders, so the gain is scanned over them (same banana map, 3 hour budget, small field of view, acceleration scaled with the speed).
""")
code("""
rates = [0.25, 0.5, 1.0, 2.0, 4.0]
rows = []
for rate in rates:
    telescope = tl.Telescope(small.fieldOfViewRadius, small.exposure, rate, 0.1 * rate)
    rows.append([tl.tilepyPlan(probability, telescope, budget, 64)[2].sum(), tl.slewAwarePlan(probability, telescope, budget, 64)[2].sum()])
rows = np.array(rows)
fig, axis = plt.subplots(figsize=(5.5, 3.2))
axis.plot(rates, rows[:, 0], "o-", label="tilepy greedy"); axis.plot(rates, rows[:, 1], "o-", label="slew-aware")
axis.set_xscale("log"); axis.set_xlabel("slew speed (deg/s)"); axis.set_ylabel("covered probability in 3 h"); axis.legend(); fig.tight_layout()
for rate, (a, b) in zip(rates, rows):
    print(f"slew speed {rate:5.2f} deg/s   tilepy {a:.3f}   slew-aware {b:.3f}   gain {100 * (b / a - 1):+5.1f} %")
""")
md("## 5. The tour solver: against the exact optimum, and its cost")
code("""
rng = np.random.default_rng(1)
for count in (10, 13, 15):
    ratios = {0: [], 100: []}
    for _ in range(30):
        points = rng.random((count, 2)); distance = np.linalg.norm(points[:, None] - points[None], axis=2)
        best = tsp.pathLength(distance, tsp.exact(distance))
        for iterations in ratios:
            ratios[iterations].append(tsp.pathLength(distance, tsp.solve(distance, iterations)) / best)
    print(f"{count:3d} points, 30 random sets: local search worst {max(ratios[0]):.3f}, iterated (100) worst {max(ratios[100]):.3f}")
tsp.solve(np.ones((5, 5)) - np.eye(5), 10)   # compile
for count in (30, 100):
    points = rng.random((count, 2)); distance = np.linalg.norm(points[:, None] - points[None], axis=2)
    for iterations in (0, 100):
        start = time.perf_counter(); order = tsp.solve(distance, iterations); seconds = time.perf_counter() - start
        print(f"{count:3d} points, {iterations:3d} iterations: length {tsp.pathLength(distance, order):.3f}, {seconds * 1e3:6.1f} ms")
""")
nb = nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"}})
Path(__file__).resolve().parent.parent.joinpath("v0", "slewAwareTiling.ipynb").write_text(nbf.writes(nb))
