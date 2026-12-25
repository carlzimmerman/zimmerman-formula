"""WBM14 tools: the close lists beside the wide ones, with WBM13's sign of a double and WBM13's way of dressing made-up skies. Skies kept in _external_data/wbm14."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); W13 = os.path.join(HERE, "..", "WBM13_without_the_double_looking_stars"); sys.path.insert(0, W13)
from wbm13_known import *
HERE = os.path.dirname(os.path.abspath(__file__)); O14 = os.path.join(ROOT, "_external_data/wbm14"); ZC = ("cU", "cR", "cN"); W.EXT["cN"] = W.EXT["N"]
STARS = np.load(os.path.join(ROOT, "_external_data/wbm11/stars.npz"))
