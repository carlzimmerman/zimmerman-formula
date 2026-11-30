#!/usr/bin/env python3
"""RKB1 row 13 words (CRITERIA.md sections 2, 3, 5). Usage: python3 -I -B rkb1_words13.py <kernel used for grading> <kernel ladder result>
Reads rkb1_one1_<K>_<ft>.json and rkb1_one1_<K>_<ft>_X<share>.json, the KA-N stage files and RGK1's records; writes rkb1_words13.json / .out.
Adopts nothing. kappa = 1/2 and 5.41 FITTED."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RG = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule")
K = sys.argv[1]; KSTAR = sys.argv[2] if len(sys.argv) > 2 else "none"
FOOT = ("canonical", "alt"); SHARES = (53.64, 80.0, 10.82, 5.41); OUT = []
def P(s=""): print(s, flush=True); OUT.append(s)
def ld(n):
    fn = os.path.join(HERE, n); return json.load(open(fn)) if os.path.exists(fn) else None
A1 = json.load(open(os.path.join(RG, "rgk1_one1_A1.json"))); FZ = json.load(open(os.path.join(RG, "rgk1_one1_partial.json")))["cfg"]
ONE1REC = {53.64: ("PASS", "PASS"), 80.0: ("FAIL", "PASS"), 10.82: ("FAIL", "FAIL"), 5.41: ("FAIL", "FAIL")}   # ONE1 RESULT lines 62-66
line_in_force = "frozen line" if K == KSTAR else "KO2's line (A1 kernel)"
kn_key = "ok" if K == KSTAR else "ok_KO2_line"
def zs(r): return " / ".join(f"{x:+.3f}" for x in r["z"][:3]) + f", chi2 {r['chi2']:.2f}, type diff {r['z'][3]:+.2f}"
RES = dict(lane="RKB1", kernel=K, kernel_star=KSTAR, words={})
P(f"Row 13 words on kernel {K} (KA-N graded at the {line_in_force}). Kernel ladder result K* = {KSTAR}.")
for a, ft in enumerate(FOOT):
    M = ld(f"rkb1_one1_{K}_{ft}.json")
    if M is None: P(f"[{ft}] no main file"); continue
    C = M["cfg"]; oka = all(M["ONE1_KA"].values())
    ko2 = C[f"{ft}|Ec3_ownonly"]["ka_ok"]; ko1 = C[f"{ft}|ONE1_layout"]["ka_ok"]
    Ac = C[f"{ft}|A_c"]; kn = Ac["KA_N"]; knok = kn[kn_key]
    P(f"\n[{ft}] known answers: ONE1's own {sum(M['ONE1_KA'].values())} of {len(M['ONE1_KA'])}; KA-O2 {'PASS' if ko2 else 'FAIL'} (dev {C[ft + '|Ec3_ownonly']['max_abs_dev']:.1e}); "
      f"KA-O1 {'PASS' if ko1 else 'FAIL'} (|dR_s| {C[ft + '|ONE1_layout']['dRs']:.4f}, |dz| {C[ft + '|ONE1_layout']['dz']:.4f}); KA-N at A_c {kn['n_outside']} outside frozen line, "
      f"{kn['n_outside_KO2_line']} outside KO2's line -> {'PASS' if knok else 'FAIL'} at the {line_in_force}")
    if K == "A1" and ft == "alt":
        dv = max(abs(x - y) for x, y in zip(Ac["z"], A1["cfg"]["alt|A_c"]["z"])); P(f"[{ft}] KA-A1: alt A_c z against RGK1's A1 record, max |dev| {dv:.1e} -> {'PASS' if dv <= 1e-6 else 'FAIL'}"); knok = knok and dv <= 1e-6
    ok = oka and ko2 and ko1 and knok
    W = dict(A_c=dict(status=Ac["status"], z=Ac["z"], chi2=Ac["chi2"], k1=Ac["k1"]["status"], KO1R=Ac["gate_KO1R"]["status"], ka_ok=ok))
    P(f"[{ft}] A_c: gate {Ac['status']} {Ac['failing']}: z all / late / early {zs(Ac)}; KO1R {Ac['gate_KO1R']['status']}; k = 1 {Ac['k1']['status']} "
      f"({Ac['k1']['all']['z']:+.2f} / {Ac['k1']['late']['z']:+.2f} / {Ac['k1']['early']['z']:+.2f})")
    # (a) R_3 brackets
    br = {}
    if ft == "alt":
        for v in ("m", "p"):
            r = C.get(f"alt|A_{v}")
            if r: br[v] = r["status"]; P(f"[alt] A_{v} (R_3 at M_b {'-' if v == 'm' else '+'}0.2 dex): gate {r['status']} {r['failing']}: z {zs(r)}")
        wa = ("R_3 BRACKETS HOLD (alt)" if all(s == Ac["status"] for s in br.values()) else "R_3 BRACKET FLIPS (alt): " + ", ".join(f"A_{v}" for v, s in br.items() if s != Ac["status"])) if len(br) == 2 and ok else "NO VERDICT"
        W["a"] = dict(brackets=br, word=wa); P(f"[alt] (a) -> {wa}")
    else:
        br = {"m": FZ["canonical|A_m"]["status"], "p": FZ["canonical|A_p"]["status"]}; P(f"[canonical] R_3 brackets cited from RGK1's frozen run (coarse kernel): A_m {br['m']}, A_p {br['p']}")
    # (b) shares
    sh = {}
    for X in SHARES:
        S = ld(f"rkb1_one1_{K}_{ft}_X{X:g}.json")
        if S is None: P(f"[{ft}] share {X}: not run"); continue
        r = S["cfg"][f"{ft}|A_c"]; kx = r["KA_N"]; kok = kx[kn_key]; lay = S["KA_layout"]
        st = r["status"] if (kok and all(lay.values()) and all(S["ONE1_KA"].values())) else "NO VERDICT"
        sh[X] = dict(status=st, gate=r["status"], z=r["z"], chi2=r["chi2"], KA_N_outside=kx["n_outside"], KA_N_outside_KO2=kx["n_outside_KO2_line"], layout_KA=lay)
        P(f"[{ft}] share X {X:g}: gate {r['status']} {r['failing']}: z {zs(r)}; KA-N {kx['n_outside']} / {kx['n_outside_KO2_line']} outside (frozen / KO2 line); layout KA {lay} "
          f"-> {st}; ONE1's own halo read {ONE1REC[X][a]}")
    if 53.64 in sh and 80.0 in sh and ok:
        fl = [f"X {X:g}" for X in (53.64, 80.0) if sh[X]["status"] != Ac["status"]]
        wb = "SHARE BRACKETS HOLD" if not fl else "SHARE BRACKET FLIPS: " + ", ".join(fl)
    else: wb = "NO VERDICT"
    W["b"] = dict(shares={str(k): v for k, v in sh.items()}, word=wb); P(f"[{ft}] (b) -> {wb} (10.82 and 5.41 reported, not bracketing)")
    # (d)
    if K == KSTAR and ok:
        lab = "KiDS host-free: PASSES" if Ac["status"] == "PASS" else f"KiDS host-free: FAILS ({', '.join(Ac['failing'])})"
        wd = "READING UNCHANGED" if Ac["status"] == "PASS" else "READING CHANGED"
        flips = [n for n, s in [("k = 1", Ac["k1"]["status"]), ("KO1R", Ac["gate_KO1R"]["status"])] + [(f"R_3 {v}", s) for v, s in br.items()] if s != Ac["status"]]
        if flips: wd += f", FRAGILE ({'; '.join(flips)})"
        W["d"] = dict(label=lab, word=wd + " (POST HOC by construction)")
    else:
        W["d"] = dict(label=None, word="NO PASSING KERNEL IN THE LADDER: no re-grade" if KSTAR == "none" else "NO VERDICT")
    P(f"[{ft}] (d) -> {W['d']['label'] or ''} {W['d']['word']}")
    RES["words"][ft] = W
P("Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED.")
json.dump(RES, open(os.path.join(HERE, "rkb1_words13.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rkb1_words13.out"), "w").write("\n".join(OUT) + "\n")
