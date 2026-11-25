#!/usr/bin/env python3
"""DR4BR1 release-day branch naming (criteria FROZEN_CRITERIA.md with amendments A1-A3). It names a branch; it never
prints or changes a verdict. Run AFTER the frozen labels (dr4_outcome_map.py) and DP8's sepbins exist.

  python3 -B dr4br1_name.py --outcome outcome_map_dr4.json --sepbins sepbins_dr4.json \
        [--sepbins-nssoff sepbins_nssoff_dr4.json] [--nssoff-gamma canonical=G,alt=G] --tag "DR4 <date>"
  python3 -B dr4br1_name.py --selftest        templates named as themselves (noise-free, N 30,000), and a DR3 code-path run

The templates are read from dr4br1_results.json, refused unless its sha256 equals the value pinned in TEMPLATES_SHA below
(written when this lane was committed). kappa = 1/2 FITTED; footings never pooled; not theory closed.
"""
import hashlib, json, math, os, sys
import numpy as np
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "dr4br1_results.json")
TEMPLATES_SHA = os.environ.get("DR4BR1_TEMPLATES_SHA_OVERRIDE") or open(os.path.join(HERE, "TEMPLATES_SHA256.txt")).read().split()[0]
CEIL = {"canonical": 1.0725, "alt": 1.0900}            # Amendment 14(b)
FALS = {"canonical": 1.157, "alt": 1.174}              # Amendment 14(d)
CMAX = 0.05                                            # A3 (b)
UNDECIDED = ("UNDECIDED", "UNDECIDED_ROBUSTNESS", "UNDECIDED_GATE")


def load_templates():
    blob = open(RESULTS, "rb").read()
    if hashlib.sha256(blob).hexdigest() != TEMPLATES_SHA:
        raise SystemExit("REFUSED: dr4br1_results.json is not the committed template file")
    return json.loads(blob)["numbers"]["templates"]


def chi2_off(rb, T, sb):
    w = 1.0 / sb ** 2
    c = float(np.clip(np.sum(w * (rb - T)) / np.sum(w), -CMAX, CMAX))
    return float(np.sum(((rb - T - c) / sb) ** 2)), c


def tmpl_S(TSd, xi):
    xs = sorted(float(k) for k in TSd)
    R = np.array([TSd[f"{x:.6g}"] for x in xs]); lx = np.log(xs)
    x = float(np.clip(np.log(xi), lx[0], lx[-1]))
    return np.array([np.interp(x, lx, R[:, b]) for b in range(R.shape[1])])


def profile(TT, rb, sb):
    TSd = TT["T_S"]
    xs_all = sorted(float(k) for k in TSd)
    xs = np.exp(np.linspace(np.log(xs_all[0]), np.log(xs_all[-1]), 400))
    c = {}
    c["N"] = chi2_off(rb, np.zeros_like(rb), sb)[0]
    cs = [chi2_off(rb, tmpl_S(TSd, x), sb)[0] for x in xs]
    k = int(np.argmin(cs)); c["S"], xi_hat, c["Sfloor"] = cs[k], float(xs[k]), cs[0]
    c["L"] = chi2_off(rb, np.array(TT["T_L"]), sb)[0]
    nb = len(rb)
    p = dict(N=chi2dist.sf(c["N"], nb - 1), S=chi2dist.sf(c["S"], nb - 2), L=chi2dist.sf(c["L"], nb - 1))
    if c["S"] <= c["N"] - 9 and c["S"] <= c["L"] - 9:
        pref = "S"
    elif c["L"] - c["N"] >= 9 and c["Sfloor"] - c["N"] >= 9:
        pref = "N"
    elif c["L"] <= c["N"] - 9 and c["L"] <= c["S"] - 9:
        pref = "L"
    else:
        pref = None
    ok_xi = [x for x, v in zip(xs, cs) if v - c["N"] <= 4]
    return dict(chi2=c, p=p, xi_hat=xi_hat, preferred=pref, xi_lower=(min(ok_xi) if ok_xi else None))


def name(foot, lab, g, sfit, rb, sb, TT, rb_nssoff=None, g_nssoff=None):
    """-> (branch or None, reason)"""
    if lab == "SUB_NEWTON_NO_VERDICT":
        return None, "sub-Newtonian: no physics claim", dict(chi2={}, xi_hat=float("nan"), xi_lower=None)
    pr = profile(TT, rb, sb)
    pref = pr["preferred"]
    rejected = {"N": pr["p"]["N"] < 0.0027, "S": pr["p"]["S"] < 0.0027, "L": pr["p"]["L"] < 0.0027}
    contam_ok = None
    if rb_nssoff is not None:
        contam_ok = bool(abs(rb_nssoff[-1] - rb[-1]) <= sb[-1])
    if lab == "GUARD_ZONE":
        gate = pref == "L" and not rejected["L"] and contam_ok is True and g_nssoff is not None and bool(abs(g_nssoff - g) < sfit)
        return ("BL", "named in the guard zone (no verdict), A2", pr) if gate else (None, "guard zone: A2 conditions not all met", pr)
    if pref is None:
        if CEIL[foot] < g < FALS[foot]:
            return "BM", "the record's gap: profile unresolved, gamma-hat between the chain's ceiling and its falsification line", pr
        return None, "profile unresolved", pr
    br = {"N": "BN", "S": "BS", "L": "BL"}[pref]
    if rejected[pref]:
        return None, f"{br} DEAD: its own template is rejected (p < 0.0027)", pr
    compatible = {"BN": lab == "LAW_FIRST_EXCLUDED" or lab in UNDECIDED, "BS": g <= FALS[foot], "BL": g >= CEIL[foot]}[br]
    if not compatible:
        return None, f"gamma-hat / profile split: profile names {br}, frozen label {lab} at gamma-hat {g:.4f}", pr
    if br in ("BS", "BL") and contam_ok is not True:
        return None, f"{br} not named: contamination condition {'failed' if contam_ok is False else 'NOT EVALUATED (no NSS-off sepbins)'}", pr
    return br, "named", pr


def read_rows(path):
    d = json.load(open(path))
    rows = d["rows"]
    return np.array([r["ratio"] for r in rows]), np.array([r["sig_med"] for r in rows])


def main():
    TTall = load_templates()
    if "--selftest" in sys.argv:
        ok = True
        for foot in ("canonical", "alt"):
            TT = TTall[foot]
            sb = np.array([s * math.sqrt(n / max(fr * 30000, 1.0)) for s, n, fr in zip(TT["sig_ref"], TT["n_ref"], TT["frac_ref"])])
            floor = min(TT["T_S"], key=float)
            for want, rb, lab, g in (("BN", np.zeros(7), "LAW_FIRST_EXCLUDED", 1.0),
                                     ("BS", np.array(TT["T_S"][floor]), "SCREENED_EXCLUDED", CEIL[foot]),
                                     ("BL", np.array(TT["T_L"]), "SCREENED_EXCLUDED", 1.19)):
                br, why, _ = name(foot, lab, g, 0.02, rb, sb, TT, rb_nssoff=rb, g_nssoff=g)
                print(f"[{foot}] noise-free {want} template -> {br} ({why})"); ok &= br == want
            br, why, _ = name(foot, "LAW_FIRST_EXCLUDED", 1.0, 0.02, np.array(TT["T_L"]), sb, TT, rb_nssoff=np.array(TT["T_L"]))
            print(f"[{foot}] bare-law profile with a Newton-side label -> {br} ({why})"); ok &= br is None and "split" in why
        here = os.path.abspath(os.path.join(HERE, "..", ".."))
        sp = os.path.join(here, "dr4_push_2026_11_05/DP8_release_path_wiring/dry_run_dr3/sepbins_dr3.json")
        om = os.path.join(here, "dr4_push_2026_11_05/DP3_release_day/dry_run_dr3/outcome_map_dr3_dryrun.json")
        if os.path.exists(sp) and os.path.exists(om):
            rb, sb = read_rows(sp); O = json.load(open(om))
            for foot in ("canonical", "alt"):
                F = O["footings"][foot]
                br, why, pr = name(foot, F["label"], F["gamma"], F["sigma_fit"], rb, sb, TTall[foot])
                print(f"[{foot}] DR3 CODE PATH (NON-SCORING): label {F['label']}, gamma-hat {F['gamma']:.4f}; chi2 "
                      + ", ".join(f"{k} {v:.1f}" for k, v in pr["chi2"].items()) + f"; branch {br} ({why})")
        print("SELFTEST " + ("PASS" if ok else "FAIL")); sys.exit(0 if ok else 1)
    a = sys.argv
    O = json.load(open(a[a.index("--outcome") + 1]))
    rb, sb = read_rows(a[a.index("--sepbins") + 1])
    rbn = read_rows(a[a.index("--sepbins-nssoff") + 1])[0] if "--sepbins-nssoff" in a else None
    gn = {}
    if "--nssoff-gamma" in a:
        gn = {kv.split("=")[0]: float(kv.split("=")[1]) for kv in a[a.index("--nssoff-gamma") + 1].split(",")}
    tag = a[a.index("--tag") + 1] if "--tag" in a else "DR4"
    print(f"DR4BR1 branch naming, {tag}. A branch name is not a verdict and never a success for the framework.")
    for foot in ("canonical", "alt"):
        F = O["footings"][foot]
        br, why, pr = name(foot, F["label"], F["gamma"], F["sigma_fit"], rb, sb, TTall[foot], rbn, gn.get(foot))
        print(f"[{foot}] frozen label {F['label']}, gamma-hat {F['gamma']:.4f}: branch {br or '-'} ({why}); chi2 "
              + ", ".join(f"{k} {v:.1f}" for k, v in pr["chi2"].items()) + f"; xi-hat {pr['xi_hat']:.4g} pc; xi lower {pr['xi_lower']}")


if __name__ == "__main__":
    main()
