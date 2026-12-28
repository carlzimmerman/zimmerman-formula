"""GIC2 (FROZEN_CRITERIA.md): CLS1's test A with one line of the law changed: only calm charge breaks calm charge.   python3 -W ignore -B gic2.py check | run N | grade
CLS1's program is read, not written; built and stored in _external_data/gic2. Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True
ME = os.path.dirname(os.path.abspath(__file__)); TOP = os.path.dirname(os.path.dirname(ME)); C1 = TOP + "/closure_2026_12_25/CLS1_one_set_of_rules_for_clusters"; OFF = os.environ.get("GIC2_OLD_RULE") == "1"; SUB = "gic2/old" if OFF else "gic2/a"; os.makedirs(TOP + "/_external_data/" + SUB, exist_ok=True)
S_ = open(C1 + "/cls1_a.py").read()
def ch(a, b, n=1):
    global S_; assert S_.count(a) == n, (a, S_.count(a)); S_ = S_.replace(a, b)
ch("H0_ = os.path.dirname(os.path.abspath(__file__))", "H0_ = C1"); ch('def job(a): t = time.time();', 'def job(a): t = time.time(); assert BIG.endswith("/%s") and where(a[4] if a[0] == "c" else a[1]) == BIG;' % SUB); ch("""'cls1/a"'""", "'%s\"'" % SUB); ch('BIG.endswith("/cls1/a")', 'BIG.endswith("/%s")' % SUB); ch('END = "CLS1;', 'END = "GIC2;'); ch('H0_ + "/cls1_a.out"', 'ME + "/gic2.out"'); ch('H0_ + "/cls1_a.json"', 'ME + "/gic2.json"'); ch('assert "ALL PASS" in open(H0_ + "/cls1_a_check.out").read()', 'assert "ALL PASS" in open(ME + "/gic2_check.out").read()'); ch('P_("Test A. Clusters:', 'P_("GIC2: only calm charge breaks calm charge. CLS1 test A. Clusters:')
if not OFF: ch('MORE["shell.c"] += [("seed,q,hold', 'MORE["meet.h"].append(("if(slow&&!(ci&&cj))continue;\\\\n      int both", "if(!(ci&&cj))continue;\\\\n      int both"))\nMORE["shell.c"] += [("seed,q,hold')
NAME_ = __name__; CHECK = NAME_ == "__main__" and sys.argv[1] in ("check", "old")
__name__ = "gic2_part" if CHECK else NAME_; exec(compile(S_, "cls1_a(gic2)", "exec"), globals()); __name__ = NAME_       # __file__ stays this file: helper processes load it (DEPARTURES.md D1)
def three():
    """two clusters and a group of CLS1's vote, made anew: pull, ledger"""
    r = {}
    for k, f, e, v in (("XCOP", "canonical", .4, "NM1_c"), ("CLASH", "alt", .25, "YH1_c")): r[k] = (M.cluster(k, f, e, **M.SETTING, **VAR[v])[0], M.call.led.copy(), np.load(TOP + "/_external_data/cls1/a/cl_%s_%s_%s_%s.npz" % (v, k, f, e)))
    t, Mt = GP.body(1)[:2]; r["group"] = (M.cluster("XCOP", "alt", .4, table=t, Mt=Mt, Rb0=2000., R=GP.GRID, z=.02, **M.SETTING, **VAR["YM1_g"])[0], M.call.led.copy(), np.load(TOP + "/_external_data/cls1/a/grp_YM1_g_1_alt_0.4.npz")); return r
if CHECK:
    if sys.argv[1] == "old": print(json.dumps({k: float(np.abs(a / z["K"] - 1).max()) for k, (a, l, z) in three().items()})); sys.exit()
    import subprocess
    L = []; ok = lambda c, s: (L.append(("PASS " if c else "FAIL ") + s), print(L[-1], flush=True)); o = json.loads(subprocess.run([sys.executable, "-W", "ignore", "-B", os.path.abspath(__file__), "old"], env=dict(os.environ, GIC2_OLD_RULE="1"), capture_output=True, text=True, check=True).stdout.strip().splitlines()[-1]); ok(max(o.values()) < 1e-9, "(1) the line not changed: CLS1's stored runs come back within " + ", ".join("%.1e (%s)" % (x, k) for k, x in o.items()) + ", line 1e-9")
    r = three(); ok(all(l[5] == 0 and l[3] > 0 for a, l, z in r.values()), "(2) the line changed: breakings by broken charge / all breakings " + ", ".join("%s %d / %d (CLS1 %d / %d)" % (k, l[5], l[3], z["led"][5], z["led"][3]) for k, (a, l, z) in r.items()))
    ok("PASS (3) sabotage, nothing ever breaks, canonical: clusters" in open(C1 + "/cls1_a_check.out").read() and "PASS (3) sabotage, nothing ever breaks, alt: clusters" in open(C1 + "/cls1_a_check.out").read(), "(3) nothing ever breaks: clusters do not fit, CLS1's stored answer, both footings"); L += ["ALL PASS" if all(s.startswith("PASS") for s in L) else "FAILED", END]; print(L[-2]); open(ME + "/gic2_check.out", "w").write("\n".join(L) + "\n")
if NAME_ == "__main__" and sys.argv[1] == "grade":
    L = ["", "Beside, no vote: charge still calm at the end, share of all charge inside 100, 300, 1000 kpc, and number of breakings; CLS1's rule in brackets"]
    for f in FO:
        for k in KD:
            for e in E3:
                v = VOTE[f] + "M1_c"; q = []
                for d in ("gic2/a", "cls1/a"): z = np.load(TOP + "/_external_data/%s/cl_%s_%s_%s_%s.npz" % (d, v, k, f, e)); r_ = np.abs(z["r"]); q.append(" ".join("%.2f" % (z["m"][r_ < R] @ (z["f"][r_ < R] == 1) / max(z["m"][r_ < R].sum(), 1e-30)) for R in (100., 300., 1000.)) + ", %d" % z["led"][3])
                L.append("  %-9s %-5s %.2f: %s (%s)" % (f, k, e, *q))
    print("\n".join(L)); s = open(ME + "/gic2.out").read(); open(ME + "/gic2.out", "w").write(s.replace(END + "\n", "\n".join(L[1:]) + "\n" + END + "\n"))
