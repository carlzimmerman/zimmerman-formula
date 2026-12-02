#!/usr/bin/env python3
"""DR4MWV1: print MWB1's own detail numbers (chi2, slopes, scalars) for measurement files, by importing an unmodified
copy of mwb1_score.py (path given). Prints only; no network.
  python3 -B mwv1_mwb1_detail.py PATH/TO/mwb1_score.py FILE.json [FILE.json ...]"""
import importlib.util, json, socket, sys
socket.socket.connect = socket.create_connection = lambda *a, **k: (_ for _ in ()).throw(RuntimeError("no network"))
spec = importlib.util.spec_from_file_location("mw", sys.argv[1]); MW = importlib.util.module_from_spec(spec); spec.loader.exec_module(MW)
S = MW.Sealed(MW.load_sealed())
for f in sys.argv[2:]:
    A = json.load(open(f)); r = MW.score_analysis(S, A)
    print(f"== {f.split('/')[-2]}/{f.split('/')[-1]}: {A['id']}")
    for foot in MW.FOOTS:
        sc = r[foot]["detail"]["curve"]; v = sc["P2_vector"]
        print(f"  [{foot}] P2 vector N {v['N']}: chi2 RM-v {v['chi2_RMv']:.2f} (p {v['p_RMv']:.3f}, s {v['s_RMv']:.3f}), NFW {v['chi2_NFW']:.2f} (p {v['p_NFW']:.3f}), dchi2 NFW-RMv {v['dchi2_NFW_minus_RMv']:+.2f}, PD {v['chi2_PD_info']:.2f} -> {v['label']}")
        for q in ("P2_slope_15_22", "P2_slope_15_27.5", "P2_V20", "P2_Vc_R0"):
            F = S.band("RMv", foot, q)[:2]; N = S.band("NFW", foot, q)[:2]
            print(f"    {q:<17} {sc[q]['value']:.4f} +- {sc[q]['sigma']:.4f}; RM-v band {F[0]:.4f}..{F[1]:.4f}; NFW band {N[0]:.4f}..{N[1]:.4f} -> {r[foot]['labels'][q]}")
