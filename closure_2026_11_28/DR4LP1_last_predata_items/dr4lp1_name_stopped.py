#!/usr/bin/env python3
"""DR4LP1: branch naming while the registered error term sigma_sys(b) is missing (owner decision 2026-11-28, D3).

The frozen scoring step cannot run without sigma_sys(b), so no frozen label exists. This tool does not invent one.
For each footing it takes gamma-hat and sigma_fit from the pipeline log (the scoring step's own pattern), works out
every label the registered order could print for those two numbers as sigma_sys(b) ranges over all values, and runs
the registry's naming rule once per such label. A branch is named only if every such label gives the same branch.
Both rules are imported unchanged: rows(), the guard, the gate ceilings and the anchors from dr4_outcome_map.py, and
name() from dr4br1_name.py. Nothing here prints or changes a verdict; a branch name is never a success.

  python3 -B dr4lp1_name_stopped.py --pipeline-log pipeline_dr4.log --sepbins sepbins_dr4.json \
        [--sepbins-nssoff sepbins_nssoff_dr4.json] [--nssoff-gamma canonical=G,alt=G] --tag "DR4 <date>" [--json-out F]
  python3 -B dr4lp1_name_stopped.py --selftest      synthetic cases, then a DR3 code-path run (NON-SCORING)
kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
"""
import importlib.util, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("DR4LP1_MUTATE", "")      # "1": the old draft rule (label UNDECIDED only), which the self-test must reject


def load(rel, name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


OM = load("dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py", "dr4_outcome_map")
BR = load("closure_2026_11_25/DR4BR1_outcome_branch_registry/dr4br1_name.py", "dr4br1_name")
B_GRID = np.concatenate([np.arange(0.0, 0.2, 0.00005), np.arange(0.2, 3.0001, 0.001)])   # sigma_sys(b) from 0 to 3


def possible_labels(foot, g, sfit):
    """Every label dr4_outcome_map.label() could print for (g, sfit), in its own order: guard, rows, gate, robustness."""
    if MUT == "1":
        return ["UNDECIDED"]
    if g > OM.GUARD:
        return ["GUARD_ZONE"]
    out = []
    for b in B_GRID:
        lab, _ = OM.rows(g, sfit, float(b), OM.ANCHOR[foot])
        if lab == "SUB_NEWTON_NO_VERDICT":
            new = [lab]
        elif not b < OM.GATE[foot]:
            new = ["UNDECIDED_GATE"]
        elif lab in OM.VERDICTS:
            new = [lab, "UNDECIDED_ROBUSTNESS"]      # the robustness definitions are missing too
        else:
            new = [lab]
        out += [x for x in new if x not in out]
    return out


def decide(foot, g, sfit, rb, sb, TT, rbn=None, gn=None):
    labs = possible_labels(foot, g, sfit)
    res = {lab: BR.name(foot, lab, g, sfit, rb, sb, TT, rbn, gn) for lab in labs}
    names = {lab: r[0] for lab, r in res.items()}
    distinct = set(names.values())
    if len(distinct) == 1:
        br = distinct.pop()
        word = f"branch {br}, the same for every label the missing term allows" if br else "no branch, for every label the missing term allows"
    else:
        br, word = None, "NOT NAMEABLE while the error term is missing: the name depends on the label"
    return br, word, labs, {lab: (r[0], r[1]) for lab, r in res.items()}, next(iter(res.values()))[2]


def read_fit(path):
    gam, sfit = {}, {}
    for m in OM.FIT_RE.finditer(open(path, encoding="utf-8").read()):
        f = "canonical" if m.group(1) == "canonical" else "alt"
        gam[f], sfit[f] = float(m.group(2)), float(m.group(3))
    if set(gam) != set(OM.FOOTINGS):
        raise SystemExit(f"the pipeline log lacks a footing fit line: found {sorted(gam)}")
    return gam, sfit


def report(tag, gam, sfit, rb, sb, TTall, rbn=None, gn=None):
    print(f"DR4LP1 branch naming with the error term missing, {tag}. No frozen label exists; no verdict is printed.")
    print("A branch name is not a verdict and never a success for the framework. kappa = 1/2 FITTED; footings never pooled.")
    out = {}
    for foot in OM.FOOTINGS:
        br, word, labs, per, pr = decide(foot, gam[foot], sfit[foot], rb, sb, TTall[foot], rbn, (gn or {}).get(foot))
        print(f"[{foot}] gamma-hat {gam[foot]:.4f}, sigma_fit {sfit[foot]:.4f}: {word}")
        for lab in labs:
            print(f"[{foot}]   if the label were {lab}: {per[lab][0] or '-'} ({per[lab][1]})")
        print(f"[{foot}]   profile chi2 " + ", ".join(f"{k} {v:.1f}" for k, v in pr["chi2"].items()) + f"; preferred {pr.get('preferred')}")
        out[foot] = dict(gamma=gam[foot], sigma_fit=sfit[foot], branch=br, word=word, labels=labs,
                         per_label={k: dict(branch=v[0], why=v[1]) for k, v in per.items()})
    print(f"inputs missing: NSS-off sepbins {'no' if rbn is not None else 'YES (the registry then names neither BS nor BL)'}; "
          f"NSS-off gamma-hat {'no' if gn else 'YES (the registry then names no BL in the guard zone)'}")
    return out


def selftest():
    import math
    TTall = BR.load_templates(); ok = True
    for foot in OM.FOOTINGS:
        TT = TTall[foot]
        sb = np.array([s * math.sqrt(n / max(fr * 30000, 1.0)) for s, n, fr in zip(TT["sig_ref"], TT["n_ref"], TT["frac_ref"])])
        zero, TL = np.zeros(len(TT["T_L"])), np.array(TT["T_L"])
        cases = [  # (what, gamma-hat, profile, expected branch, expected to be nameable)
            ("Newtonian profile at gamma-hat 1.000", 1.000, zero, "BN", True),
            ("bare-law profile at gamma-hat 1.19", 1.19, TL, "BL", True),
            ("Newtonian profile at gamma-hat 1.10 (Newton excluded if the error is small)", 1.10, zero, None, False),
            ("Newtonian profile at gamma-hat 1.25 (guard zone)", 1.25, zero, None, True),
            ("Newtonian profile at gamma-hat 0.80 (sub-Newtonian if the error is small)", 0.80, zero, None, False),
        ]
        for what, g, rb, want, nameable in cases:
            br, word, labs, per, _ = decide(foot, g, 0.02, rb, sb, TT, rb, g)
            good = (br == want) and (("NOT NAMEABLE" not in word) == nameable)
            print(f"[{foot}] {what}: {word}; labels {', '.join(labs)} -> {'ok' if good else 'WRONG'}"); ok &= good
    sp = os.path.join(ROOT, "dr4_push_2026_11_05/DP8_release_path_wiring/dry_run_dr3/sepbins_dr3.json")
    pl = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/dry_run_dr3/pipeline_dr3_extract_builder.log")
    if os.path.exists(sp) and os.path.exists(pl):
        rb, sb = BR.read_rows(sp); gam, sfit = read_fit(pl)
        report("DR3 CODE PATH (NON-SCORING; says nothing about DR4)", gam, sfit, rb, sb, TTall)
    print("SELFTEST " + ("PASS" if ok else "FAIL")); return 0 if ok else 1


def main():
    a = sys.argv
    if "--selftest" in a:
        return selftest()
    gam, sfit = read_fit(a[a.index("--pipeline-log") + 1])
    rb, sb = BR.read_rows(a[a.index("--sepbins") + 1])
    rbn = BR.read_rows(a[a.index("--sepbins-nssoff") + 1])[0] if "--sepbins-nssoff" in a else None
    gn = {kv.split("=")[0]: float(kv.split("=")[1]) for kv in a[a.index("--nssoff-gamma") + 1].split(",")} if "--nssoff-gamma" in a else {}
    out = report(a[a.index("--tag") + 1] if "--tag" in a else "DR4", gam, sfit, rb, sb, BR.load_templates(), rbn, gn)
    if "--json-out" in a:
        json.dump(dict(footings=out, note="error term missing; no frozen label; a branch name is not a verdict"),
                  open(a[a.index("--json-out") + 1], "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
