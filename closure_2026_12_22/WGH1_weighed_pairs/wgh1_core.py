"""WGH1 common parts (FROZEN_CRITERIA.md, 3b75b6e59a). WGH1_TREE = the MGP1 folder of a copy of the tree with MSS1's corrected masses and AREA 2680 (MGP1 addendum A2, point 1), MGP1_SCRATCH = its store. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
After the fact (DEPARTURES.md, D4): WGH1_SHIFT = dex added to every simulated star mass, in the pairs, the model and the replay alike; needs its own MGP1_SCRATCH; output goes to scale_<shift>/. Unset, nothing changes."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); OUTD = os.path.join(REPO, "_external_data", "wgh1"); os.makedirs(OUTD, exist_ok=True); sys.path.insert(0, os.environ["WGH1_TREE"])
from mgp1_lib import np, math, cKDTree, R1, W2, RG, BOX, K2, C, FT, lone, weights, sim, simbase
assert W2.AREA == 2680. and "mss1" in os.path.realpath(os.path.join(R1.REPO, "_external_data", "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"))
ED = np.array([60., 71, 84, 100, 117, 137, 160, 186, 215, 250, 400, 630, 1000]); RC = (ED[1:] + ED[:-1]) / 2; NR_ = 11; GRP = (("near", .02, .13, 20), ("mid", .13, .20, 10), ("far", .20, .30, 10)); RECIPES = ("main", "concentration 9", "hosts only", "own mass")
SH = float(os.environ.get("WGH1_SHIFT", 0))
if SH:
    import mgp1_lib as ML; _s = ML.simbase; simbase = ML.simbase = lambda: (lambda g: dict(g, lm=g["lm"] + SH))(_s()); assert "scale" in ML.SC; OUTD += f"/scale_{SH:+.2f}"; HERE += f"/scale_{SH:+.2f}"; os.makedirs(OUTD, exist_ok=True); os.makedirs(HERE, exist_ok=True)
