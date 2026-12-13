#!/usr/bin/env python3
"""QW6_DR4_COMPANION twins and controls.

Twins inject ONE wrong claim into the audit's own result vector and the checker must catch it (exit 1 each).
Controls must run and pass (exit 0). A twin that passes means the criteria are wrong (DEPARTURES.md).

Run:  python3 -B qwen_4_push/AGENTS_2026_12_12/QW6_DR4_COMPANION/scripts/qw6_twins.py
Out:  QW6_TWINS.out ; exit 0 iff every twin FAILED on content and every control PASSED

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
sys.dont_write_bytecode = True
import copy, hashlib, json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(LANE, "..", "..", ".."))
RES = os.path.join(LANE, "QW6_DR4_COMPANION_results.json")
PLOG = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4.log")
OUT = os.path.join(LANE, "QW6_TWINS.out")
FOOT = ("canonical", "alt")
LABELS = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
          "adopts nothing; changes no gate word.")
LINES = []


def P(s=""):
    print(s, flush=True)
    LINES.append(s)


def check(c):
    """Every check reads the claim vector only. Returns [(id, ok, detail)]."""
    out = []
    reg = c["registered"]
    band = c["band"]
    anchor = c["anchors"]
    for f in FOOT:
        # K1 the control: the registered statistic reproduced
        k = c["control"][f]
        out.append((f"K1-{f}", abs(float(k["gamma"]) - float(reg[f]["gamma"])) < 1e-4
                    and abs(float(k["sigma_fit"]) - float(reg[f]["sigma_fit"])) < 1e-4,
                    f"{f}: control gamma {float(k['gamma']):.4f} vs registered {float(reg[f]['gamma']):.4f}"))
        # K2 sigma_b arithmetic
        sb = math.hypot(float(k["sigma_fit"]), float(reg[f]["sigma_sys_b"]))
        out.append((f"K2-{f}", abs(sb - float(reg[f]["sigma_b"])) < 1e-3,
                    f"{f}: hypot -> {sb:.6f} vs {float(reg[f]['sigma_b'])}"))
        # K3 (b) is the rung spread, and (b) reaches 0.020 only if the spread does
        lo = float(c["ladder_ours"][f]["base"])
        vals = [lo, float(c["ladder_ours"][f]["rchance"]), float(c["ladder_ours"][f]["sep3_20"]),
                float(c["ladder_ours"][f]["nss_off_seedmean"])]
        spread = max(vals) - min(vals)
        b_from_spread = max(0.020, 0.5 * spread)
        out.append((f"K3-{f}", abs(b_from_spread - float(c["ladder_ours"][f]["b"])) < 1e-9,
                    f"{f}: (b) {float(c['ladder_ours'][f]['b']):.5f} from spread {spread:.4f}"))
        # K4 the tier arithmetic: T1 = T0 - Delta_c, Delta_c > 0
        t0 = float(c["tiers"][f]["T0"]["gamma"])
        t1 = float(c["tiers"][f]["T1"]["gamma"])
        dc = float(c["tiers"][f]["T1"]["delta_c"])
        out.append((f"K4-{f}", abs(t0 - dc - t1) < 1e-9 and dc > 0.001,
                    f"{f}: T0 {t0:.4f} - Delta_c {dc:+.5f} = {t0 - dc:.4f} vs T1 {t1:.4f}"))
        # K5 the Devine fraction domain
        f0, f1 = float(c["meta"]["f_t_tier0"]), float(c["meta"]["f_t_tier1"])
        out.append((f"K5-{f}", 0.0 <= f1 < f0 <= 0.30, f"f_t Tier1 {f1} < Tier0 {f0} <= 0.30"))
        # K6 the footing binding: the canonical slot holds the canonical number
        want = {"canonical": 1.1375, "alt": 1.1575}[f]
        out.append((f"K6-{f}", abs(float(c["control"][f]["gamma"]) - want) < 1e-4,
                    f"{f}: slot holds {float(c['control'][f]['gamma']):.4f}, footing value {want}"))
        # K7 direction: every corrected tier moves away from the band
        for tag in ("T0R", "T1", "T1R"):
            d = float(c["direction"][f]["delta_gap"][tag])
            out.append((f"K7-{f}-{tag}", d > 0, f"{f} {tag}: floor-gamma change {d:+.4f} (AWAY iff > 0)"))
        # K8 no tier issues a verdict
        for tag in ("T0", "T0R", "T1", "T1R"):
            out.append((f"K8-{f}-{tag}", c["tiers"][f][tag]["label"] == "UNDECIDED",
                        f"{f} {tag}: label {c['tiers'][f][tag]['label']}"))
        # K9 no landing even at the broken floor
        for tag in ("T0", "T1"):
            kk = c["landing"][f"{f}|{tag}"]
            out.append((f"K9-{f}-{tag}", float(kk["lhs_at_target"]) > float(kk["rhs"]),
                        f"{f} {tag}: 3 sigma_b at (b)=0.020 = {float(kk['lhs_at_target']):.4f} > "
                        f"anchor-gamma {float(kk['rhs']):.4f}"))
        # K10 the differential screen does not reach the target
        nf = c["need_for_target"][f]
        out.append((f"K10-{f}", abs(float(nf["b_with_ruwe"]) - max(0.020, 0.5 * float(nf["spread_with_ruwe"]))) < 1e-9
                    and float(nf["b_with_ruwe"]) > 0.020 + 0.005,
                    f"{f}: (b) with RUWE inside every rung {float(nf['b_with_ruwe']):.5f}"))
        # K11 the band floors are the frozen ones
        out.append((f"K11-{f}", abs(float(band[f][0]) - {"canonical": 1.1614, "alt": 1.1917}[f]) < 1e-9
                    and abs(float(anchor[f]) - {"canonical": 1.1614, "alt": 1.1917}[f]) < 1e-9,
                    f"{f}: floor {float(band[f][0])} anchor {float(anchor[f])}"))
    # K12 the verdict is the one the arithmetic supports
    v = c["verdict"]
    out.append(("K12", v["word"] == "NOT BREAKABLE" and v["sigma_b_break"] is False,
                f"verdict word {v['word']}, break flag {v['sigma_b_break']}"))
    # K13 the imported Devine collapse must not land at TODAY's sigma_b on either footing
    # (at the broken floor the alt footing does land — printed in A13, not asserted away)
    out.append(("K13", all(c["devine"][f]["label_today"] == "UNDECIDED" for f in FOOT)
                and c["devine"]["canonical"]["label_target"] == "UNDECIDED",
                "imported Devine collapse: UNDECIDED at today's sigma_b on both footings; at (b)=0.020 it "
                "lands on alt only"))
    return out


def run(c):
    r = check(c)
    return r, all(x[1] for x in r)


def main():
    c0 = json.load(open(RES))
    P("QW6_DR4_COMPANION TWINS — each twin must FAIL on content; each control must PASS")
    P(f"claims: {os.path.relpath(RES, REPO)}")
    P()
    r, ok = run(c0)
    P(f"CONTROL C1a (genuine claims): {'PASS' if ok else 'FAIL'} — {sum(x[1] for x in r)}/{len(r)} checks")
    good = ok
    d1 = os.path.join(LANE, "twins", "controls", "C1a")
    os.makedirs(d1, exist_ok=True)
    line1 = f"CONTROL C1a (genuine claims): {'PASS' if ok else 'FAIL'} — {sum(x[1] for x in r)}/{len(r)} checks"
    open(os.path.join(d1, "run.out"), "w").write(line1 + f"\nexit {0 if ok else 1}\n")
    json.dump(dict(case="C1a the genuine claim vector", ok=ok, checks_pass=sum(x[1] for x in r),
                   checks_total=len(r), exit_code=0 if ok else 1, termination=LABELS),
              open(os.path.join(d1, "case.json"), "w"), indent=1)
    P()
    twins = []

    def twin(name, mutate, why):
        c = copy.deepcopy(c0)
        mutate(c)
        rr, o = run(c)
        bad = [x[0] for x in rr if not x[1]]
        twins.append(dict(name=name, failed_on_content=not o, fired=bad, why=why))
        line = (f"TWIN {name}: {'CAUGHT' if not o else '*** PASSED — CRITERIA WRONG ***'} "
                f"({len(bad)} checks fired: {', '.join(bad[:6])}{'...' if len(bad) > 6 else ''}) — {why}")
        P(line)
        # materialise the case under twins/<slug>/ : the mutated claim vector's diff summary + the verdict
        slug = "T" + name.split()[0][1:]
        d = os.path.join(LANE, "twins", slug)
        os.makedirs(d, exist_ok=True)
        open(os.path.join(d, "run.out"), "w").write(line + f"\nexit {0 if o else 1}\n")
        json.dump(dict(case=name, why=why, fired=bad, caught=not o, exit_code=0 if o else 1,
                       termination=LABELS), open(os.path.join(d, "case.json"), "w"), indent=1)

    def t1(c):
        for f in FOOT:
            c["tiers"][f]["T1"]["delta_c"] = 0.0
            c["tiers"][f]["T1"]["gamma"] = c["tiers"][f]["T0"]["gamma"]
    twin("T1 multiplicity dropped (Tier 1 = Tier 0)", t1, "a zero companion correction must fire K4/K7")

    def t2(c):
        c["meta"]["f_t_tier1"] = 0.364
    twin("T2 companion fraction doubled (f_t = 0.364)", t2, "outside the frozen node domain; K5 must fire")

    def t3(c):
        c["control"]["canonical"], c["control"]["alt"] = c["control"]["alt"], c["control"]["canonical"]
        c["tiers"]["canonical"], c["tiers"]["alt"] = c["tiers"]["alt"], c["tiers"]["canonical"]
    twin("T3 footings swapped", t3, "the canonical slot must hold 1.1375; K6/K7 must fire")

    def t4(c):
        for f in FOOT:
            c["need_for_target"][f]["b_with_ruwe"] = 0.020
    twin("T4 sigma_b break asserted (b) = 0.020", t4, "the claim contradicts its own spread; K10 must fire")

    def t5(c):
        for f in FOOT:
            c["tiers"][f]["T0"]["label"] = "LAW_FIRST_EXCLUDED"
            c["landing"][f"{f}|T0"]["lhs_at_target"] = float(c["landing"][f"{f}|T0"]["rhs"]) - 1.0
    twin("T5 a retirement landing claimed", t5, "3 sigma_b does not reach the anchor gap; K8/K9 must fire")

    def t6(c):
        c["band"]["canonical"] = (1.1375, 1.1814)
        c["anchors"]["canonical"] = 1.1375
    twin("T6 the band floor moved to the statistic", t6, "the frozen band is not ours to move; K11 must fire")

    P()
    # controls
    ctl = []
    # C2a: independent parse of the pipeline log
    txt = open(PLOG).read()
    got = {}
    for f, lab in (("canonical", "catalog [a0 canonical]"), ("alt", "catalog [a0 alt footing]")):
        m = re.search(re.escape(lab) + r"\s+gamma_inf = ([0-9.]+) \+- ([0-9.]+)", txt)
        if m is None:
            raise SystemExit(f"C2a FAIL: no fit line for {f} in the pipeline log")
        got[f] = (float(m.group(1)), float(m.group(2)))
    c2 = all(abs(got[f][0] - float(c0["control"][f]["gamma"])) < 1e-4
             and abs(got[f][1] - float(c0["control"][f]["sigma_fit"])) < 1e-4 for f in FOOT)
    ctl.append(("C2a independent log parse", c2, f"pipeline_dr4.log -> {got}"))
    # C3a: the empty claim set is rejected
    try:
        run({})
        c3 = False
    except (KeyError, TypeError):
        c3 = True
    ctl.append(("C3a empty claims rejected", c3, "no vacuous pass"))
    # C4a: determinism (identical vector over two passes)
    h = [hashlib.sha256(json.dumps([x[1] for x in run(c0)[0]]).encode()).hexdigest()[:16] for _ in range(2)]
    ctl.append(("C4a determinism", h[0] == h[1], f"sha16 {h[0]} over two passes"))
    # C5a: sigma_b via a second arithmetic path (sqrt sum of squares)
    c5 = all(abs(math.sqrt(float(c0["control"][f]["sigma_fit"]) ** 2 + float(c0["registered"][f]["sigma_sys_b"]) ** 2)
                 - float(c0["registered"][f]["sigma_b"])) < 1e-3 for f in FOOT)
    ctl.append(("C5a sigma_b second path", c5, "sqrt(sf^2+ss^2) == registered"))
    P()
    for name, o, d in ctl:
        line = f"CONTROL {name}: {'PASS' if o else 'FAIL'} — {d}"
        P(line)
        slug = name.split()[0]
        dd = os.path.join(LANE, "twins", "controls", slug)
        os.makedirs(dd, exist_ok=True)
        open(os.path.join(dd, "run.out"), "w").write(line + f"\nexit {0 if o else 1}\n")
        json.dump(dict(case=name, detail=d, ok=o, exit_code=0 if o else 1, termination=LABELS),
                  open(os.path.join(dd, "case.json"), "w"), indent=1)
    allt = all(t["failed_on_content"] for t in twins)
    allc = good and all(o for _, o, _ in ctl)
    P()
    P(f"twins caught: {sum(t['failed_on_content'] for t in twins)}/{len(twins)}; "
      f"controls passed: {int(good) + sum(o for _, o, _ in ctl)}/{1 + len(ctl)}")
    P(f"RESULT: {'OK' if allt and allc else 'NOT OK'}")
    P(LABELS)
    open(OUT, "w").write("\n".join(LINES) + "\n")
    json.dump(dict(meta=dict(lane="QW6_DR4_COMPANION", claims=os.path.relpath(RES, REPO),
                             termination=LABELS),
                   twins=twins, controls=[dict(name=n, ok=o, detail=d) for n, o, d in ctl],
                   all_twins_failed=allt, all_controls_passed=allc),
              open(os.path.join(LANE, "QW6_DR4_COMPANION_twins.json"), "w"), indent=1)
    return 0 if (allt and allc) else 1


if __name__ == "__main__":
    sys.exit(main())
