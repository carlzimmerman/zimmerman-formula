#!/usr/bin/env python3
"""SPL1: OCS1's linear two-halo projection ds_lin(R, z) (physical M_sun / pc^2 at physical R [Mpc], colossus planck18),
exec'd verbatim from OCS1's ocs1_grade.py text (read only; the grading part of that file is not run)."""
import os, numpy as np
from colossus.cosmology import cosmology
cosmo = cosmology.setCosmology("planck18")
_T = open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "OCS1_independent_outer_cluster_shear", "ocs1_grade.py")).read()
_i = _T.index("_LIN = {}"); _j = _T.index("def stat(", _i)
NS = {"np": np, "cosmo": cosmo}; exec(_T[_i:_j], NS)
ds_lin = NS["ds_lin"]
