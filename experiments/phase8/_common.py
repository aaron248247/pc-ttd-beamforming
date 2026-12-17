"""Shared settings for Phase 8 (inverse-designed delay sections).  Values fixed in docs/phase8_criteria.md."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import datetime
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src"))
RES = ROOT / "results" / "phase8"
FIG = ROOT / "figures" / "phase8"
RES.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

import numpy as np

from pcttd import fdfd as FD
from pcttd import invdes as ID
from pcttd.io import _Enc

F0 = 0.2495                                         # Phase 4 design frequency
TAU_Q = 1.0 / (4 * F0)                              # quarter carrier cycle = lambda0/2 element TTD step at 30 deg
DTAU = [(k - 1.5) * TAU_Q for k in range(4)]        # section targets, relative to the plain W1 of equal length
F_OPT = np.linspace(0.231, 0.268, 9)                # design frequencies
F_FINE = np.round(np.linspace(0.231, 0.268, 38), 6)  # evaluation grid (df = 1e-3)
BAND = (0.231, 0.268)
RES_OPT = 20
REGION = ID.Region(x0=0.0, x1=6.0, y_half=2.2, filter_radius=0.15)
BETAS = (4, 8, 16, 32, 64)
EVALS = (40, 30, 25, 20, 20)                       # MMA evaluations per beta stage (criteria Revision 2)


def _git(*args):
    try:
        return subprocess.check_output(["git", *args], cwd=ROOT, text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return None


def provenance():
    import scipy
    return dict(timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                git_head=_git("rev-parse", "HEAD"), code_dirty=bool(_git("status", "--porcelain", "--", "src", "experiments", "tests")),
                numpy=np.__version__, scipy=scipy.__version__, solver="pcttd.fdfd (FDFD, TE Hz)")


def save_json(name, obj):
    (RES / name).write_text(json.dumps({**obj, "provenance": provenance()}, indent=1, cls=_Enc))


def load_json(name):
    return json.loads((RES / name).read_text())

# Design sets (criteria Revision 4): "nominal" = the 8B designs; "robust" = sections 0 and 3 replaced by their 8G robust re-optimization.
SET = os.environ.get("PHASE8_SET", "nominal")
SETS = {"nominal": {k: f"8b_section{k}.npz" for k in range(4)},
        "robust": {0: "8g_section0.npz", 1: "8b_section1.npz", 2: "8b_section2.npz", 3: "8g_section3.npz"}}
SFX = "" if SET == "nominal" else f"_{SET}"


def set_rhos(name=None):
    return [np.load(RES / SETS[name or SET][k])["rho"] for k in range(4)]
