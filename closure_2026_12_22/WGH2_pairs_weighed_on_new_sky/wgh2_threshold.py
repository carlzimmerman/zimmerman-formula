"""WGH2, after the reading, for information: OPR11's threshold clock (own halo, own push) scored again with the weight of both skies. Its pair runs are repeated with its own program, unchanged; only the weight differs.
NPROC=4 python3 -W ignore -B wgh2_threshold.py -> wgh2_threshold.out/.json. Known answer: OPR11's printed pair scores with the old weights."""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); O = UP + "/OPR11_two_more_clocks"; EXT = os.path.join(os.path.dirname(UP), "_external_data")
os.environ.setdefault("MGP1_SCRATCH", EXT + "/ktp1/sc"); os.environ.setdefault("WGH1_TREE", EXT + "/kwh1/tree/closure_2026_12_22/MGP1_many_galaxy_pairs"); sys.argv = ["x", "own"]; sys.path.insert(0, O); import opr11_pairs as Q
YS = (.10, .13, .16); FT = Q.FT; KP = Q.KP; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
if __name__ == "__main__":
    from concurrent.futures import ProcessPoolExecutor; J = [(f, n, ("own", y), 1.) for y in (.13, .10, .16) for f in FT for n in Q.WS.FR] + [(f, "main", ("own", y), al) for _, al, _e in Q.ALPHA for f in FT for y in YS] + [("canonical", "main", None, al) for _, al, _e in Q.ALPHA]
    SV = EXT + "/wgh2/threshold_runs.json"
    if not os.path.exists(SV):
        with ProcessPoolExecutor(int(os.environ.get("NPROC", 3))) as ex: json.dump(list(ex.map(Q.job, J)), open(SV, "w"))
    R0 = dict(zip(J, json.load(open(SV))))
    R = {(f, n, l, al, 0, False): v for (f, n, l, al), v in R0.items()}; old = json.load(open(O + "/opr11_pairs_own.json")); li = json.load(open(O + "/opr11_light_real.json"))["light"]; CL = dict(canonical=2.94, alt=2.41); W0 = list(KP.ALPHA); al1 = W0[0][1]; word = lambda t: "OPEN" if t < 3 else "ONLY STRAINED" if t < 5 else "SHUT"
    d = max(abs(KP.grade(R, f, ("own", y), 0)[0][0] - old[f"{f}|{y}"]) for f in FT for y in YS); P(f"known answer: OPR11's printed pair scores with its weights {[(round(a, 3), e) for _, a, e in W0]} come back; largest difference {d:.3f}"); out = {}
    # the row 'halos times alpha' keeps its run at the first weight, 0.876; the new weights are 0.878 and 0.874
    for lab, a, e in (("OPR11 as printed", None, None), ("both skies, 0.878 +- 0.111", .878, .111), ("both skies, blind programs, 0.874 +- 0.098", .874, .098)):
        P(f"== {lab}")
        for f in FT:
            for y in YS:
                if a is None: KP.ALPHA = W0; s = KP.grade(R, f, ("own", y), 0)[0]
                else:
                    KP.ALPHA = [("both skies", a, e)]; k = {(g, n, l, a if x == al1 else x, t, u): v for (g, n, l, x, t, u), v in R.items()}; s = KP.grade(k, f, ("own", y), 0)[0]
                l = li[f][f"{y:g}"][0]; t = math.hypot(l, s[0]); c = math.hypot(t, CL[f]); out[f"{lab}|{f}|{y}"] = dict(light=l, pairs=s[0], together=t, clusters=c, row=s[1]); P(f"  {f:9s} y0 {y:.2f}: light {l:.2f}, pairs {s[0]:.2f} ({s[1]}); together {t:.2f} {word(t)}; with standing clusters {c:.2f} {word(c)}")
    P("At y0 0.16 more than 5 per cent of SPARC's galaxies lie beyond the let-go radius (OPR11). WGH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); json.dump(out, open(HERE + "/wgh2_threshold.json", "w"), indent=0); open(HERE + "/wgh2_threshold.out", "w").write("\n".join(LG) + "\n")
