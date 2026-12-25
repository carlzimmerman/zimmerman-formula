#!/usr/bin/env python3
"""WBM14, afterwards, no vote: how likely is each story, given part A? T and I (errors as in the reading) against: the other pairs show the same (KIND), nothing (LUCK).   python3 -B wbm14_level.py"""
import numpy as np
for f, T, eT, I, eI in (("canonical", -.025, .009, -.020, .009), ("alt", -.019, .008, -.022, .009)):
    e = np.hypot(eT, eI); same = -.5 * ((T - I) / e) ** 2; luck = -.5 * (I / eI) ** 2; print(f, "I against nothing %.1f errors, against T %.1f errors; KIND over LUCK %.0f to 1 (before asking how likely each was beforehand)" % (abs(I) / eI, abs(T - I) / e, np.exp(same - luck)))
