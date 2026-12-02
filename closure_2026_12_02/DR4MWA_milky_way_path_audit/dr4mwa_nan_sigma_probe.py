#!/usr/bin/env python3
"""DR4MWA probe (offline, synthetic): what MWB1's score_analysis does with one NaN sigma_stat in a curve file.
Usage: python3 -B dr4mwa_nan_sigma_probe.py <WORK>  (WORK/repo holds the scratch copy of mwb1_score.py and the sealed files)."""
import socket
class _S(socket.socket):
    def connect(self, *a, **k): raise RuntimeError("network disabled")
socket.socket = _S
import sys, os, json, math, importlib.util
W = sys.argv[1]
sp = importlib.util.spec_from_file_location("mw", os.path.join(W, "repo/closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py"))
MW = importlib.util.module_from_spec(sp); sp.loader.exec_module(MW)
S = MW.Sealed(MW.load_sealed())
A = json.load(open(os.path.join(W, "smf1_out/sb1_dr4_mwb1.json")))
base = MW.score_analysis(S, A)
A["curve"]["sigma_stat"][len(A["curve"]["sigma_stat"]) // 2] = float("nan")
nanr = MW.score_analysis(S, A)
for foot in MW.FOOTS:
    v0, v1 = base[foot]["detail"]["curve"]["P2_vector"], nanr[foot]["detail"]["curve"]["P2_vector"]
    print(f"[{foot}] finite sigmas: chi2 RMv {v0['chi2_RMv']:.2f} p {v0['p_RMv']:.3g} label {v0['label']} | one NaN sigma: chi2 RMv {v1['chi2_RMv']} p {v1['p_RMv']} s {v1['s_RMv']} label {v1['label']}")
    print(f"    labels with NaN: {nanr[foot]['labels']}")
