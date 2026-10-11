"""Runs tilepy itself on a synthetic map and prints its pointings, for comparison with v0/tilingUtils.py.

Needs the separate environment with tilepy (.venv, see README). Usage from the repository root:
    .venv/bin/python tools/runTilepy.py banana "2026-03-01 21:00:00" 2D
It writes the map to the scratch folder given by $TMPDIR (or /tmp) and the tilepy output under output/ (git-ignored).
"""
import datetime
import os
import sys
from pathlib import Path

import healpy as hp
import numpy as np

root = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(root / "v0"))
import skymapUtils as su

from tilepy.include.CampaignDefinition import ObservationParameters
from tilepy.include.ObservationScheduler import GetSchedule

kind, obsTime, algorithm = sys.argv[1], sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else "2D"
nside = 512
probability = su.exampleSkymap(kind, nside=nside)
mapPath = Path(os.environ.get("TMPDIR", "/tmp")) / f"synthetic_{kind}.fits"
hp.write_map(str(mapPath), probability, nest=False, column_names=["PROB"], overwrite=True, dtype=np.float64)
outDir = root / "output" / f"tilepy_{kind}"
outDir.mkdir(parents=True, exist_ok=True)

obspar = ObservationParameters()
obspar.add_parsed_args(str(mapPath), datetime.datetime.fromisoformat(obsTime), str(root / "output"), "Gladeplus.h5", str(outDir), None, None, f"synthetic_{kind}")
obspar.from_configfile(str(root / "references" / "tilepy" / "FollowupParameters_LST.ini"))
obspar.algorithm = algorithm
obspar.doPlot = False
GetSchedule(obspar)
