"""Export the key figures of the executed notebooks to docs/figures, for the README and docs/SUMMARY.md.

Run it from anywhere after executing the notebooks of v0/ (the figures are the notebooks' own outputs):

    python tools/exportFigures.py

This reads the working copies of the notebooks. A figure whose notebook has not been
executed is skipped with a message. Re-export and commit the figures only when the results change in a way worth showing.
"""
import base64
import json
from pathlib import Path

repositoryRoot = Path(__file__).resolve().parent.parent
outputDirectory = repositoryRoot / "docs" / "figures"

# File name, the notebook, a string that identifies the code cell that draws the figure, and which of the cell's images to take.
figureSelection = (
    ("slotChoiceRisingRegion.png", "v0/ctaComparison.ipynb", "pu.drawSlotPlan(axes[0], ringRising", 0),
    ("ctaGains.png", "v0/ctaComparison.ipynb", "fig, (scatterAxis, histogramAxis)", 0),
    ("slewLimitedTracks.png", "v0/tspAddendum.ipynb", "shownMethods = (", 0),
    ("slewAwareVsGreedy.png", "v0/slewAwareTiling.ipynb", "fig, axes = plt.subplots(1, 3, figsize=(14, 3.6))", 0),
    ("gainVsSlewSpeed.png", "v0/slewAwareTiling.ipynb", "axis.set_xscale(\"log\")", 0),
    ("schedulingTime.png", "v0/schedulingTime.ipynb", "fig, (wholeAxis, zoomAxis)", 0),
    ("athenaCoverage.png", "v0/athenaWfi.ipynb", "fig, axes = plt.subplots(2, 2, figsize=(11, 7)", 0),
)


def cellImages(notebookPath, marker):
    """The PNG images (bytes) of the first code cell of the notebook whose source contains marker, or an empty list."""
    notebook = json.loads(notebookPath.read_text())
    for cell in notebook["cells"]:
        if cell["cell_type"] == "code" and marker in "".join(cell["source"]):
            return [base64.b64decode(output["data"]["image/png"]) for output in cell.get("outputs", []) if "image/png" in output.get("data", {})]
    return []


def main():
    """Write every selected figure that exists in the executed notebooks, and report the ones that do not."""
    outputDirectory.mkdir(parents=True, exist_ok=True)
    for fileName, notebookName, marker, imageIndex in figureSelection:
        images = cellImages(repositoryRoot / notebookName, marker)
        if len(images) <= imageIndex:
            print(f"skipped {fileName}: no image {imageIndex} in the cell of {notebookName} (execute the notebook first)")
            continue
        (outputDirectory / fileName).write_bytes(images[imageIndex])
        print(f"wrote docs/figures/{fileName}")


if __name__ == "__main__":
    main()
