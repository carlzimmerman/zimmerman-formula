"""GWP15, matter level (JNT2's route as CCF1 runs it; line 4), with K2, K3, K4 and sabotage 2. python3 -W ignore -B gwp15_matter.py canonical|alt -> gwp15_matter_<foot>.json / .out"""
import os, sys, json; FOOT = sys.argv[1]
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
os.environ["HLF1_FOOT"] = FOOT; os.environ.pop("HLF1_MUTATE", None)
import numpy as np, gwp15_lib as G
C, X, XL = G.C, G.X, G.XL; XL.install(); Z = X.rec(); L = Z["L"]; layout, CUR, KK = Z["layout"], Z["CUR"], Z["KK"]; LG = []
def P(s): print(s, flush=True); LG.append(s)
SRC = os.path.join(C.REPO, "closure_2026_11_10", "FRZ1_forest_redistribution_at_z", "frz1_forest.py"); code = open(SRC).read(); N = {"__file__": SRC, "__name__": "frz1_forest_lib"}; exec(compile(code[:code.index('FZ = json.load(open(os.path.join(HERE, "frz1_hm.json")))')], SRC, "exec"), N)
spec = lambda fn: L["spectra_ta"](L["U_set"](fn)[0])[0]; CS = ["Ec3"] + list(G.CASES); R = {k: {} for k in CS}
for z in C.ZB:
    Z["set_z"](z); CUR[0] = 0.; Pstd = L["spectra_std"](L["U_std"]())[0]; PL = spec(lambda hb: layout(hb, FOOT, mode="L")); PR = spec(C.reference(FOOT, z))
    for nm in CS: PS = spec(C.make("Ec3", FOOT, z) if nm == "Ec3" else G.halo(nm, FOOT, z)); CUR[0] = 0.; R[nm][str(z)] = ((1 + (PS - PL) / Pstd) / (1 + (PR - PL) / Pstd)).tolist()
OUT = dict(cases={}); 
for nm in CS:
    r = N["forest_eval"](N["FD"], N["BGB"], N["Rkz_z"](R[nm])); at = lambda zz: "/".join("%.4f" % np.interp(k, KK, R[nm][zz]) for k in (1., 3., 5., 10.)); OUT["cases"][nm] = dict(D=float(r["dchi2"]), R=R[nm])
    P("%-9s %-5s matter level %10.3f (line 4); power over the reference at k 1/3/5/10 h/Mpc: z 2.2 %s, z 3.0 %s, z 4.4 %s" % (FOOT, nm, r["dchi2"], at("2.2"), at("3.0"), at("4.4")))
D = lambda nm: OUT["cases"][nm]["D"]; st = {"canonical": 2.87212, "alt": 6.36842}[FOOT]; tot = max(v[0] for k, v in G.INFO.items()); fall = min(v[1] for k, v in G.INFO.items())
K = dict(K2=abs(D("ONE")) < 1e-9, K3=tot < 1e-9 and fall >= 0, K4=abs(D("Ec3") / st - 1) < .01, S2=D("PT") > 4); OUT.update(K)
P("K2 no change gives the reference back: %.1e -> %s" % (D("ONE"), "PASS" if K["K2"] else "FAIL")); P("K3 whole mass at turnaround kept to %.1e, smallest step outward of the cold mass %.1e -> %s" % (tot, fall, "PASS" if K["K3"] else "FAIL")); P("K4 the adopted form: %.4f against %.4f -> %s" % (D("Ec3"), st, "PASS" if K["K4"] else "FAIL")); P("Sabotage 2, all cold mass inside r200c at the centre: %.0f -> %s" % (D("PT"), "refused" if K["S2"] else "DOES NOT BITE")); P(G.END)
json.dump(OUT, open(G.HERE + "/gwp15_matter_%s.json" % FOOT, "w")); open(G.HERE + "/gwp15_matter_%s.out" % FOOT, "w").write("\n".join(LG) + "\n")
