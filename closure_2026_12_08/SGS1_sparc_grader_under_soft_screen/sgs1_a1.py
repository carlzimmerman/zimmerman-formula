#!/usr/bin/env python3
"""SGS1 addendum A1: the 16-population read of the pooled estimator at the rows of TSS1's map that meet the lines.
Criteria SGS1_A1_CRITERIA.md (committed alone first). TSS1's preamble and its gpool block are exec'd from the pinned
source text; only the checkpoint path is moved into this folder. Nothing is written into TSS1's folder.

    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1_a1.py            -> sgs1_a1.out / .json   (controls, then the read, once)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B sgs1_a1.py --mutate   -> sgs1_a1_MUTATE.out / .json (planted Newton)

kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, hashlib, resource
sys.dont_write_bytecode = True
import numpy as np
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
TD = os.path.join(REPO, "closure_2026_12_08/TSS1_smooth_tidal_screen")
MUT = "--mutate" in sys.argv[1:]; TAG = "sgs1_a1_MUTATE" if MUT else "sgs1_a1"
if not MUT and os.path.exists(os.path.join(HERE, "sgs1_a1.json")): sys.exit("sgs1_a1.json exists: the read has run once; not run again")
PINS = {"tss1.py": "18b8067c0ed3fea0b083924b4cbf5207b3cb2d07af45947a4624d26c53b34b88", "tss1_sun.json": "8773bea5d85993d2b88a69ee1a621aa04efcdde90540a704b2a901ac631e578d",
        "tss1_grade.json": "0001a850e7cd24bdd82b6f9e44772aac9acafb5dfefef8fdf50f2be9d2cf2e0b", "tss1_ext.json": "5895d4dc3bbc72474f1ddac8f7db33246315f13671cafb210e6407368d7fe879"}
for p_, h in PINS.items():
    if hashlib.sha256(open(os.path.join(TD, p_), "rb").read()).hexdigest() != h: sys.exit(f"pin {p_} MISMATCH; stop")
LOG = []
def say(s=""): print(s, flush=True); LOG.append(str(s))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
say(f"SGS1 A1{' MUTATE (planted all-Newtonian screen)' if MUT else ''}; kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing")
say("pins: tss1.py, tss1_sun.json, tss1_grade.json, tss1_ext.json OK")

# ------------------------------------------------------------------ TSS1's preamble and gpool block, exec'd from the pinned text
src = open(os.path.join(TD, "tss1.py")).read()
pre = src[:src.index('\nif MODE == "sun":')]
blk = src[src.index('\nif MODE in ("g2", "ext"):'):src.index('\n    if MODE == "ext":')]
old = 'CK = os.path.join(HERE, f"tss1_{MODE}_ckpt.json")'
assert blk.count(old) == 1
blk = blk.replace(old, 'CK = os.path.join(A1_DIR, "sgs1_a1_ckpt.json")')
NS = {"__file__": os.path.join(TD, "tss1.py"), "__name__": "tss1_prefix_sgs1_a1", "A1_DIR": HERE}
_argv = sys.argv; sys.argv = [NS["__file__"], "ext"]
try:
    exec(compile(pre + "\n" + blk + "\n", "tss1.py:preamble+gpool", "exec"), NS)
finally:
    sys.argv = _argv
gpool, BAND, FOOT, TSTAR = NS["gpool"], NS["BAND"], NS["FOOT"], NS["TSTAR"]
kc_ok = len(NS["FAILS"]) == 0
say(f"KC {'PASS' if kc_ok else 'FAIL'}: TWR1's pipeline checks run by the exec'd block; failed {NS['FAILS']}; band {dict(BAND)}")
try: NICE = os.nice(0)
except Exception: NICE = None

RES = dict(lane="SGS1", addendum="A1", mutate=MUT, pins=PINS, band={f: list(BAND[f]) for f in FOOT})
def stats(f, n, T):
    m4, e4 = gpool(f, n, T); me, each = gpool(f, n, T, "EXT")
    sd = float(np.std(each)); se = float(np.std(each, ddof=1) / math.sqrt(len(each))); lo, hi = BAND[f]
    return dict(S4=m4, S4_each=e4, EXT=me, EXT_each=each, EXT_spread=sd, EXT_se=se, S4_in=bool(lo <= m4 <= hi), EXT_in=bool(lo <= me <= hi),
                edge_dist=float(min(me - lo, hi - me)), edge_dist_se=float(min(me - lo, hi - me) / se) if se > 0 else None)

if MUT:
    ok = True; out = {}
    for f in FOOT:
        s = stats(f, "zero", TSTAR[f]); out[f] = s; good = (not s["S4_in"]) and (not s["EXT_in"]); ok &= good
        say(f"[{f}] planted Newton: S4 {s['S4']:.4f}, EXT {s['EXT']:.4f} +- {s['EXT_spread']:.4f} (band {BAND[f]}) -> {'OUTSIDE THE BAND on both sets' if good else 'IN BAND: the read does not discriminate'}")
    RES.update(MUTATE=out, bites=bool(ok and kc_ok), peak_gb=peak_gb(), wall_s=time.time() - T0)
    say(f"MUTATE -> {'BITES' if RES['bites'] else 'DOES NOT BITE'}; wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.2f} GB")
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0)

# ------------------------------------------------------------------ controls KA, KB
TJ = json.load(open(os.path.join(TD, "tss1_grade.json"))); EJ = json.load(open(os.path.join(TD, "tss1_ext.json")))
S2 = json.load(open(os.path.join(HERE, "sgs1_stage2.json")))
ka = 0.0; seen = set()
for lab, e in EJ["ext"].items():
    f = lab.split("|")[0]; kk = (f, e["n"], e["T"])
    if kk in seen: continue
    seen.add(kk); s = stats(f, float(e["n"]), e["T"]); d = max(abs(s["S4"] - e["S4"]), abs(s["EXT"] - e["EXT"])); ka = max(ka, d)
    say(f"KA [{lab}] n {e['n']} T* {e['T']:.4e}: S4 {s['S4']:.6f} (stored {e['S4']:.6f}), EXT {s['EXT']:.8f} (stored {e['EXT']:.8f}), |d| {d:.1e}")
ka_ok = ka <= 1e-12 and len(seen) == 4
say(f"KA {'PASS' if ka_ok else 'FAIL'}: TSS1's stored ext values reproduced at {len(seen)} distinct points, max |d| {ka:.1e} (line 1e-12)")

def parse(k): f_, n_, t_ = k.split("|"); return f_, float(n_), float(t_)
SP = {}                                                          # SPARC's grader from SGS1's stored result, by key
for f in FOOT:
    for o in S2["footings"][f]["points"] + S2["footings"][f]["information"]: SP[o["key"]] = bool(o["readings"]["T_A"]["holds"])
ROWS = {f: {1.0: [], 0.5: []} for f in FOOT}
for f in FOOT:
    edge = TJ["words"][f]["per_n"]["1"]["cassini_edge"]
    for k, r in TJ["rows"].items():
        f_, n_, t_ = parse(k)
        if f_ == f and n_ == 1.0 and r["bins_ok"] and r["cas_ok"] and r["pl_ok"] and 1e-26 * (1 - 1e-9) <= t_ <= edge * (1 + 1e-12): ROWS[f][1.0].append(k)
    ROWS[f][0.5] = [o["key"] for o in S2["footings"][f]["points"] if o["window"]]
    for n_ in (1.0, 0.5): ROWS[f][n_].sort(key=lambda k: parse(k)[2])
    say(f"[{f}] rows to read: n 1: {len(ROWS[f][1.0])} (T* {', '.join('%.4e' % parse(k)[2] for k in ROWS[f][1.0])}); n 1/2: {len(ROWS[f][0.5])}")
missing = [k for f in FOOT for n_ in (1.0, 0.5) for k in ROWS[f][n_] if k not in SP]
sp_all = all(SP.get(k, False) for f in FOOT for n_ in (1.0, 0.5) for k in ROWS[f][n_])
say(f"SPARC's grader at these rows (SGS1's stored result, by key): missing {len(missing)}; holds at every row: {sp_all}")

# ------------------------------------------------------------------ the read (once)
kb = 0.0; OUTR = {f: {} for f in FOOT}; WORDS = {f: {} for f in FOOT}; LEAN = {f: {} for f in FOOT}
for f in FOOT:
    for n_ in (1.0, 0.5):
        rows = []
        for k in ROWS[f][n_]:
            r = TJ["rows"][k]; _, _, t_ = parse(k); s = stats(f, n_, t_); kb = max(kb, abs(s["S4"] - r["gamma"]))
            s.update(key=k, n=n_, Tstar=t_, chi2=r["chi2"], p=r["p"], hees=r["hees"], park=r["park"], park_ok=bool(r["park_ok"]), bins_ok=bool(r["bins_ok"]), pl_ok=bool(r["pl_ok"]),
                     sparc_holds=SP.get(k), at_edge=bool(s["edge_dist_se"] is not None and abs(s["edge_dist_se"]) < 1.0))
            rows.append(s)
            say(f"   [{f}] n {n_:g} T* {t_:.4e}: S4 {s['S4']:.4f} ({'in' if s['S4_in'] else 'out'}), EXT {s['EXT']:.4f} +- {s['EXT_spread']:.4f} (se {s['EXT_se']:.4f}) ({'in' if s['EXT_in'] else 'out'}; "
                f"{s['edge_dist_se']:+.1f} se from the nearer edge{'; AT THE EDGE' if s['at_edge'] else ''}) | chi2 {r['chi2']:.2f} p {r['p']:.3f} hees {r['hees']:.3f} park {r['park']:.3f} ({'ok' if r['park_ok'] else 'over'})  [{time.time() - T0:.0f} s]")
        both = [s for s in rows if s["S4_in"] and s["EXT_in"]]; ext = [s for s in rows if s["EXT_in"]]
        if both: w, earn = "THE BAND HOLDS ON BOTH SETS", both
        elif ext: w, earn = "THE BAND SHIFTS BETWEEN THE SETS", ext
        else: w, earn = "FOUR POPULATIONS ONLY", []
        if n_ == 1.0 and earn: w += " (PARK'S LINE MET)" if any(s["park_ok"] for s in earn) else " (HEES ONLY)"
        OUTR[f][f"{n_:g}"] = rows; WORDS[f][f"{n_:g}"] = dict(word=w, both=[s["key"] for s in both], ext_in=[s["key"] for s in ext], s4_in=[s["key"] for s in rows if s["S4_in"]])
        say(f"[{f}] n {n_:g} WORD: {w}; in band on both sets at T* {', '.join('%.4e' % s['Tstar'] for s in both) or 'none'}; on the 16 at {', '.join('%.4e' % s['Tstar'] for s in ext) or 'none'}")
        LEAN[f][f"{n_:g}"] = [dict(T=s["Tstar"], S4_dn=int(math.floor(s["S4"] * 1e6)), S4_up=int(math.ceil(s["S4"] * 1e6)), EXT_dn=int(math.floor(s["EXT"] * 1e6)), EXT_up=int(math.ceil(s["EXT"] * 1e6)),
                                     park_up=int(math.ceil(s["park"] * 1e3)), chi2_up=int(math.ceil(s["chi2"] * 1e3)), both=bool(s["S4_in"] and s["EXT_in"]), park_ok=s["park_ok"]) for s in rows]
    j = [s for s in OUTR[f]["1"] if s["bins_ok"] and s["park_ok"] and s["pl_ok"] and s["sparc_holds"] and s["S4_in"] and s["EXT_in"]]
    WORDS[f]["joined"] = "EVERY LINE INCLUDING PARK'S AND THE BAND ON BOTH SETS" if j else "(joined line not earned)"
    WORDS[f]["joined_rows"] = [s["key"] for s in j]
    say(f"[{f}] JOINED LINE (n 1): {WORDS[f]['joined']}" + (f" at T* {', '.join('%.4e' % s['Tstar'] for s in j)}" if j else ""))
kb_ok = kb <= 1e-12
say(f"KB {'PASS' if kb_ok else 'FAIL'}: four-population mean equals the map's stored gamma at every row, max |d| {kb:.1e} (line 1e-12)")
kr_ok = peak_gb() < 3.5 and (NICE is None or NICE >= 15)
say(f"KR {'PASS' if kr_ok else 'FAIL'}: one thread, niceness {NICE}, peak RSS {peak_gb():.2f} GB (line 3.5)")
ok = ka_ok and kb_ok and kc_ok and kr_ok and not missing and sp_all
first = "SGS1 A1 " + ("" if ok else "NOT EVALUABLE (a control failed); as read: ") + "; ".join(f"{f}: n 1 {WORDS[f]['1']['word']}; n 1/2 {WORDS[f]['0.5']['word']}; {WORDS[f]['joined']}" for f in FOOT)
say("\nFIRST LINE: " + first)
RES.update(controls=dict(KA=ka_ok, KA_max=ka, KB=kb_ok, KB_max=kb, KC=kc_ok, KR=kr_ok, sparc_missing=missing, sparc_all=sp_all), evaluable=bool(ok), rows=OUTR, words=WORDS, lean_ints=LEAN,
           first_line=first, peak_gb=peak_gb(), wall_s=time.time() - T0)
say(f"wall {time.time() - T0:.0f} s; peak RSS {peak_gb():.2f} GB")
ck = os.path.join(HERE, "sgs1_a1_ckpt.json")
if os.path.exists(ck): os.remove(ck)
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n")
