"""DR4EA1 phase B: planted-error twins of the phase B scorer (run after `ea1b_score.py predict`, before any velocity is
joined; committed with the predictions). Each twin plants one error and must be caught ("bites"); each also runs a mutation
that must NOT pass, so a twin that cannot fail is reported as such. No velocity is read.

  TW1 footing swap      the predictions' two footings swapped (whole blocks), and the a0 values alone swapped: the scorer's
                        footing-identity check must stop both; the unswapped predictions must pass it
  TW2 NOT EVALUABLE     E cut to 999 pairs (passing stars removed pair by pair, the real star tables otherwise): every E / E1
                        word reads NOT EVALUABLE; at exactly 1,000 pairs no word reads NOT EVALUABLE
  TW3 control failure   each of phase A's P1-P4 set to FAIL in turn (in the per-control result only, the file's all-pass
                        line left true): every E / E1 word reads UNDECIDED (screen control failed); with all four PASS none does
  TW4 planted companions on 10 % of E's pairs (one star each, seed 20261219: m2 log-uniform 0.01-0.5 Msun, P log-uniform
                        0.1-1,000 yr, e uniform 0-0.8, isotropic; main-sequence light above 0.08 Msun) injected into the stars'
                        own epoch data with the detector's own code (ea1a_detect._inject_host) and its cell scales; E rebuilt by
                        the scorer's own functions; the fraction of planted pairs cut must match the injection map's predicted
                        rate (mean P_det, ea1a_h4ea.Map, FAR 3 %) within 3 binomial SE + 0.05. Mutations that must fail the
                        same test: the scorer ignoring the new flags; a pair passing when either star passes.

    python3 -B ea1b_twins.py            (EA1B_DATA / EA1B_OUT as the scorer; writes s8b_twins.json / s8b_twins.out)
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import copy, json, math, os, time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ea1b_score as S                                                           # noqa: E402
import ea1b_detect as BD                                                         # noqa: E402
import ea1a_h4ea as HA                                                           # noqa: E402

SEED_PLANT = 20261219
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def tw1(D, H):
    ok_base = True
    try:
        S.check_footing_identity(D, H)
    except S.Stop:
        ok_base = False
    Dsw = copy.deepcopy(D)
    for sn in Dsw:
        Dsw[sn]["canonical"], Dsw[sn]["alt"] = Dsw[sn]["alt"], Dsw[sn]["canonical"]
    Da0 = copy.deepcopy(D)
    for sn in Da0:
        Da0[sn]["canonical"]["a0"], Da0[sn]["alt"]["a0"] = D[sn]["alt"]["a0"], D[sn]["canonical"]["a0"]
    caught = {}
    for nm, Dx in (("blocks swapped", Dsw), ("a0 swapped", Da0)):
        try:
            S.check_footing_identity(Dx, H); caught[nm] = False
        except S.Stop:
            caught[nm] = True
    return dict(unswapped_passes=ok_base, caught=caught, bites=bool(ok_base and all(caught.values())))


def all_words(n_E, ctrl_pass, rule="NEWTONIAN IN THE SHELL"):
    return [S.final_word(rule, n_E, ctrl_pass, True, True) for _ in S.SETS for _ in S.FOOTS for _ in ("gamma", "rb")]


def tw2(c, sid, ok, passed):
    E, _, _ = S.build_sets(sid, passed, ok, c["source_id1"], c["source_id2"], c["in_C1"])
    out = {}
    for target in (999, 1000):
        p2 = passed.copy()
        drop = np.flatnonzero(E)[target:]                                 # pairs beyond the target lose their first star's pass
        p2[np.searchsorted(sid, c["source_id1"][drop])] = False
        E2, _, cnt = S.build_sets(sid, p2, ok, c["source_id1"], c["source_id2"], c["in_C1"])
        w = all_words(cnt["E"], True)
        out[str(target)] = dict(n_E=cnt["E"], all_not_evaluable=all(x == S.W_NE for x in w), any_not_evaluable=any(x == S.W_NE for x in w))
    bites = bool(out["999"]["n_E"] == 999 and out["999"]["all_not_evaluable"] and out["1000"]["n_E"] == 1000
                 and not out["1000"]["any_not_evaluable"])
    if int(E.sum()) < 1000:
        out["note"] = f"E holds {int(E.sum())} pairs here, fewer than 1,000: the 999 / 1,000 cases are built from fewer pairs (TW2 NOT RUN)"
        bites = False
    return dict(cases=out, bites=bites)


def tw3():
    base = {k: {"result": "PASS", "flagged_fraction": 0.9, "n_evaluable": 100} for k in ("P1", "P2", "P3", "P4")}
    base["all_P1_P4_pass"] = True
    cbase = S.controls_from_json(base, "planted", "-", None)
    ok_base = not any(x == S.W_CTRL for x in all_words(5000, cbase["all_P1_P4_pass"]))
    caught = {}
    for k in ("P1", "P2", "P3", "P4"):
        J = copy.deepcopy(base); J[k]["result"] = "FAIL"
        cc = S.controls_from_json(J, "planted", "-", None)
        caught[k] = all(x == S.W_CTRL for x in all_words(5000, cc["all_P1_P4_pass"]))
    J = copy.deepcopy(base); J["all_P1_P4_pass"] = False
    caught["all-pass line false"] = all(x == S.W_CTRL for x in all_words(5000, S.controls_from_json(J, "planted", "-", None)["all_P1_P4_pass"]))
    return dict(all_pass_gives_no_control_word=ok_base, caught=caught, bites=bool(ok_base and all(caught.values())))


def tw4(c, sid, ok, fl, passed):
    D = BD.D
    BD.setup()
    E, _, _ = S.build_sets(sid, passed, ok, c["source_id1"], c["source_id2"], c["in_C1"])
    T = dict(np.load(BD.PHB / "stars.npz")); F = np.load(BD.PHB / "flags.npz")
    k1, k2, k3 = F["k1"], F["k2"], F["k3"]
    rng = np.random.default_rng(SEED_PLANT)
    ep = np.flatnonzero(E)
    pick = np.sort(ep[rng.permutation(len(ep))[:max(1, int(round(0.10 * len(ep))))]])
    which = rng.integers(0, 2, len(pick))
    host_sid = np.where(which == 0, c["source_id1"][pick], c["source_id2"][pick])
    hi = np.searchsorted(sid, host_sid)
    G = T["cat_phot_g_mean_mag"][hi]; dist = 1000.0 / T["cat_parallax"][hi]
    MG = G - 5 * np.log10(dist / 10)
    M1 = np.clip(D.wbp.mass_of_MG(np.clip(MG, -5, 25)), 0.08, 5.0)
    n = len(pick)
    m2 = 10 ** rng.uniform(np.log10(0.01), np.log10(0.5), n); Pyr = 10 ** rng.uniform(-1, 3, n); e = rng.uniform(0, 0.8, n)
    inc = np.arccos(rng.uniform(-1, 1, n)); Om = rng.uniform(0, 2 * np.pi, n); om = rng.uniform(0, 2 * np.pi, n); M0 = rng.uniform(0, 2 * np.pi, n)
    lum = (m2 >= 0.08).astype(float)
    comp = D.load_compact(set(T["batch_file"][hi].tolist()))
    newflag = np.zeros(n, bool)
    t0 = time.time()
    for j in range(n):
        inj = dict(m2=m2[j:j + 1], P=Pyr[j:j + 1], e=e[j:j + 1], lum=lum[j:j + 1], inc=inc[j:j + 1], Om=Om[j:j + 1], om=om[j:j + 1],
                   M0=M0[j:j + 1], perm_seed=np.array([SEED_PLANT + j]))
        _, res = D._inject_host((int(host_sid[j]), comp[int(host_sid[j])], (k1[hi[j]], k2[hi[j]], k3[hi[j]]), float(dist[j]), float(M1[j]),
                                 float(G[j]), inj))
        newflag[j] = bool(res["flag"][D.FAR][0])
    Mp = HA.Map(BD.PHB / "inj_map.npz")
    pred = Mp(m2, Pyr, lum, G, dist)
    pr = float(np.mean(1 - (1 - 0.0) * (1 - pred)))            # hosts pass already: P(flag) = P_det of the injected companion
    fl2 = fl.copy(); fl2[hi] = fl2[hi] | newflag
    passed2 = S.star_pass(ok, fl2)
    E2, _, _ = S.build_sets(sid, passed2, ok, c["source_id1"], c["source_id2"], c["in_C1"])
    obs = float(np.mean(~E2[pick]))
    se = math.sqrt(max(pr * (1 - pr), 1e-6) / n)
    tol = 3 * se + 0.05
    ok_main = abs(obs - pr) <= tol
    # mutations: (i) the scorer ignores the new flags; (ii) a pair passes if either star passes
    E_m1, _, _ = S.build_sets(sid, passed, ok, c["source_id1"], c["source_id2"], c["in_C1"])
    obs_m1 = float(np.mean(~E_m1[pick]))

    def build_either(sid_, passed_, ok_, id1, id2):
        i1 = np.clip(np.searchsorted(sid_, id1), 0, len(sid_) - 1); i2 = np.clip(np.searchsorted(sid_, id2), 0, len(sid_) - 1)
        p1 = (sid_[i1] == id1) & passed_[i1]; p2 = (sid_[i2] == id2) & passed_[i2]
        return p1 | p2
    E_m2 = build_either(sid, passed2, ok, c["source_id1"], c["source_id2"])
    obs_m2 = float(np.mean(~E_m2[pick]))
    mut_fail = {"ignores new flags": abs(obs_m1 - pr) > tol, "either star passes": abs(obs_m2 - pr) > tol}
    return dict(n_E=int(E.sum()), n_planted=n, planted_flagged=int(newflag.sum()), observed_cut_fraction=obs, predicted_rate=pr,
                tolerance=tol, se=se, agree=bool(ok_main), mutation_observed={"ignores new flags": obs_m1, "either star passes": obs_m2},
                mutations_fail=mut_fail, bites=bool(ok_main and all(mut_fail.values())), wall_s=round(time.time() - t0, 1),
                draws=dict(seed=SEED_PLANT, m2="log-uniform 0.01-0.5 Msun", P="log-uniform 0.1-1000 yr", e="uniform 0-0.8",
                           orientation="isotropic", light="main sequence if m2 >= 0.08 Msun, else dark", fraction="10 % of E's pairs, one star each"))


def main():
    H, M, SC = S.cs1()
    t0 = time.time()
    dry = os.environ.get("EA1_DRY") == "1"
    P("DR4EA1 phase B scorer twins (planted errors; no velocity read)" + (" [DRY RUN ON MOCK EPOCH DATA]" if dry else ""))
    PRd = json.load(open(S.OUT / "s8b_predictions.json"))
    c = M.read_cols(str(S.CAT_AUG), M.NONVEL_COLS, extra=("in_C1", "ruwe_max"))
    sid, ok, fl = S.load_star_tables()
    passed = S.star_pass(ok, fl)
    res = {}
    res["TW1_footing_swap"] = tw1(PRd["derived"], H)
    P(f"TW1 footing swap: {json.dumps(res['TW1_footing_swap'])}")
    res["TW2_not_evaluable"] = tw2(c, sid, ok, passed)
    P(f"TW2 NOT EVALUABLE below 1,000 pairs: {json.dumps(res['TW2_not_evaluable'])}")
    res["TW3_control_failure"] = tw3()
    P(f"TW3 control-failure propagation: {json.dumps(res['TW3_control_failure'])}")
    res["TW4_planted_companions"] = tw4(c, sid, ok, fl, passed)
    P(f"TW4 planted companion population: {json.dumps(res['TW4_planted_companions'])}")
    res["all_caught"] = bool(all(v["bites"] for k, v in res.items() if k.startswith("TW")))
    res["dry_run"] = dry
    res["wall_s"] = round(time.time() - t0, 1)
    P(f"all twins caught: {res['all_caught']} ({res['wall_s']:.0f} s). kappa = 1/2 FITTED; footings never pooled; nothing adopted.")
    (S.OUT / "s8b_twins.json").write_text(json.dumps(res, indent=1, default=float))
    (S.OUT / "s8b_twins.out").write_text("\n".join(LINES) + "\n")
    return 0 if res["all_caught"] else 1


if __name__ == "__main__":
    sys.exit(main())
