#!/usr/bin/env python3
"""OORT4: the fourth comet run, handle H2 (comet positions at first observation), FROZEN_CRITERIA.md (in force).

Modes (run in this order, section 8):
  --gate   section 3 gate on mock catalogues (OORT3D recipe, seed 20261702, 500 mocks): E_b within 0.01 of the frozen
           -0.0043 and the null false alarm (T2 <= E_b - 3 sigma) at most 0.05. Writes oort4_gate.out / .json.
  --run    the one run on the CODE export (sha256 checked, tag sha256-code-txt). Refuses unless the gate passed.
           No V is computed. Words per footing, H2m and H3d (information), section 6 information lines.
  --twins  T-a (planted deficit w 15, p 0.6: word 2 or 3), T-b (no deficit: word 4 or 5), T-c (mutated copy refused).

Reads (read-only) the design lane's oort3d_lib.py and oort3d_forecast.json, OORT1's common/stats code, OORT1's
oort1_data_code_result.json (V, sigma and predictions of its primary reading, for section 6) and OORT1's FETCH_LOG.md
(sha256). The HTML page is never read. Information only; adopts nothing; changes no word of OORT1.
"""
import os, sys, json, re
HERE = os.path.dirname(os.path.abspath(__file__))
D3 = os.path.join(HERE, "..", "OORT3D_comet_selection_design")
O1 = os.path.join(HERE, "..", "OORT1_oort_cloud_efe_test")
sys.path.insert(0, D3); sys.path.insert(0, O1)
import numpy as np
import oort3d_lib as L
import oort1_common as C
import oort1_a2_lib as A2

E_B = {"canonical": -0.0043, "alt": -0.0043}
E_A = {"canonical": -0.4715, "alt": -0.4752}
ROW = {"canonical": [(0.1, -0.045), (0.2, -0.090), (0.3, -0.134), (0.4, -0.184), (0.5, -0.253)],
       "alt": [(0.1, -0.043), (0.2, -0.085), (0.3, -0.138), (0.4, -0.195), (0.5, -0.250)]}
FOOT = ("canonical", "alt")
SEED_POOL, SEED_GATE, SEED_TWIN = 20261701, 20261702, 20261703
BCUT, POOL_MAX = L.BCUT, L.POOL_MAX


# ---------------------------------------------------------------- reading the export (with the angular elements)
def read_rows(path=L.CODE_TXT):
    if L.sha256_file(path) != L.logged("sha256-code-txt"):
        sys.exit("REFUSED: CODE export sha256 does not match OORT1 FETCH_LOG.md")
    rows = []
    for l in open(path, encoding="utf-8", errors="replace").read().split("\n")[1:]:
        if not l.strip() or l.lstrip().startswith("#"):
            continue
        t = l.split()
        if len(t) != 21:
            continue
        des = t[0] + " " + t[1]
        my = re.match(r"^[A-Z]/(\d{4})$", t[0])
        rows.append(dict(desig=des, n=L.norm(des), year=int(my.group(1)) if my else None, arc1=L.jd_of_ymd(t[4]),
                         T=L.jd_of_ymd(t[7]), q=float(t[8]), e=float(t[9]), w=float(t[10]), Om=float(t[11]),
                         i=float(t[12]), inva=float(t[13]), dinva=float(t[20])))
    groups = {}
    for r in rows:                                  # fragments once, as oort3d_lib.read_code_structure
        groups.setdefault(L.base_of(r["n"]), []).append(r)
    out = []
    for b, g in groups.items():
        out.append(sorted(g, key=lambda r: (r["n"] != b, r["n"]))[0])
    for r in out:
        r["cls"] = "N" if (-200 <= r["inva"] < 100 and r["dinva"] <= 20) else ("O" if (r["inva"] >= 100 and r["dinva"] <= 20) else "X")
    return out, len(rows)


def orbit_vectors(rows):
    i = np.array([r["i"] for r in rows]); O = np.array([r["Om"] for r in rows]); w = np.array([r["w"] for r in rows])
    p1 = C.perihelion_dir_ecl(i, O, w); p2 = C.perihelion_dir_ecl_rot(i, O, w)
    dmax = float(np.abs(p1 - p2).max())
    if dmax >= 1e-12:
        sys.exit("STOP: the two direction paths disagree")
    ir, Or = np.radians(i), np.radians(O)
    h = np.stack([np.sin(ir) * np.sin(Or), -np.sin(ir) * np.cos(Or), np.cos(ir)], -1)   # orbit normal, ecliptic
    t = np.cross(h, p1)                                                                  # direction of motion at perihelion
    t /= np.linalg.norm(t, axis=1)[:, None]
    g = lambda v: np.einsum("ij,kj->ik", v, C.R_ECL2GAL)
    return g(p1), g(t), dmax


# ---------------------------------------------------------------- the statistic (section 3)
def pool_index(sl, tau, rng):
    """Up to 60 first-observation offsets of other comets of each comet's pool; subset drawn in comet order."""
    n = sl["n"]
    P = np.zeros((n, POOL_MAX)); M = np.zeros((n, POOL_MAX), bool)
    for i in range(n):
        pool = sl["pools"][int(sl["strat"][i])]
        oth = pool[pool != i]
        k = min(POOL_MAX, len(oth))
        ch = rng.choice(oth, size=k, replace=False)
        P[i, :k] = tau[ch]; M[i, :k] = True
    return P, M


def stats(sl, p, t, tau, rng):
    s0 = L.sky(p, t, sl["q"], sl["T"], tau)
    P, M = pool_index(sl, tau, rng)
    sp = L.sky(p[:, None, :], t[:, None, :], sl["q"][:, None] * np.ones_like(P), sl["T"][:, None] + 0 * P, P)
    valid = M & sp["elok"]
    validm = valid & (np.abs(sp["dec"] - s0["dec"][:, None]) <= 20) & (np.abs(sp["beta"] - s0["beta"][:, None]) <= 20)
    low = np.abs(sp["b"]) < BCUT
    cen = np.cos(np.radians(sp["l"])) > 0
    low0 = np.abs(s0["b"]) < BCUT
    cen0 = np.cos(np.radians(s0["l"])) > 0
    out = {}
    for tag, V in (("H2", valid), ("H2m", validm)):
        nv = V.sum(1); use = nv > 0
        pi = np.where(use, (low & V).sum(1) / np.maximum(nv, 1), 0.0)
        O = int(np.sum(low0 & use)); E = float(pi[use].sum()); Var = float(np.sum(pi[use] * (1 - pi[use])))
        out[tag] = dict(O=O, E=E, n=int(use.sum()), T=(O - E) / E, sigma=np.sqrt(Var) / E)
        if tag == "H2":
            d = {}
            for side, cm, c0 in (("C", cen, cen0), ("A", ~cen, ~cen0)):
                ps = np.where(use, (low & cm & V).sum(1) / np.maximum(nv, 1), 0.0)
                d[side] = (int(np.sum(low0 & c0 & use)), float(ps[use].sum()), float(np.sum(ps[use] * (1 - ps[use]))))
            (OC, EC, VC), (OA, EA, VA) = d["C"], d["A"]
            out["H3d"] = dict(O_C=OC, E_C=EC, O_A=OA, E_A=EA, T=(OC - EC) / EC - (OA - EA) / EA,
                              sigma=float(np.sqrt(VC / EC ** 2 + VA / EA ** 2)))
    return out


def word(T, s, fo):
    A = T <= E_B[fo] - 3 * s
    B = T >= E_A[fo] + 3 * s
    if A and B:
        return "PARTIAL DEFICIT AT THE DISCOVERY POSITION"
    if A:
        return "DEFICIT AT THE DISCOVERY POSITION, AS LARGE AS THE MAXIMAL CELL"
    if B:
        return "NO DEFICIT OF THE MAXIMAL SIZE"
    return "UNDECIDED"


# ---------------------------------------------------------------- mocks (OORT3D recipe)
def mock_stats(sl, tr, TPL, rng):
    aph, p, t, tau = L.mock(sl, tr, TPL, rng)
    return stats(sl, p, t, tau, rng)


def templates():
    return {k: L.QTemplate(f) for k, f in (("newton", "tpl_newton.npz"), ("U_can", "tpl_unscreened_canonical.npz"),
                                           ("U_alt", "tpl_unscreened_alt.npz"))}


def gate():
    rows, _ = L.read_code_structure()[:2]
    sl = L.slots_from_rows(rows)
    TPL = templates()
    rng = np.random.default_rng(SEED_GATE)
    T = np.array([[r["H2"]["T"], r["H2"]["sigma"]] for r in (mock_stats(sl, L.truth("b"), TPL, rng) for _ in range(500))])
    Eb = float(T[:, 0].mean())
    fa = float(np.mean(T[:, 0] <= E_B["canonical"] - 3 * T[:, 1]))
    ok = abs(Eb - E_B["canonical"]) <= 0.01 and fa <= 0.05
    res = dict(mocks=500, seed=SEED_GATE, truth="(b)_ref of OORT3D (no deficit)", E_b_reproduced=Eb, E_b_frozen=E_B["canonical"],
               abs_diff=abs(Eb - E_B["canonical"]), null_false_alarm=fa, sigma_median=float(np.median(T[:, 1])),
               forced_slots=L.FORCED[0], PASS=bool(ok))
    json.dump(res, open(os.path.join(HERE, "oort4_gate.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
    print("GATE:", "PASS" if ok else "FAIL (NO WORD)")


# ---------------------------------------------------------------- section 6 (information only)
def interp_p(target, fo):
    pts = [(0.0, E_B[fo])] + ROW[fo]
    if target >= pts[0][1]:
        return 0.0
    for (p0, m0), (p1, m1) in zip(pts[:-1], pts[1:]):
        if m1 <= target <= m0:
            return p0 + (p1 - p0) * (m0 - target) / (m0 - m1)
    return 1.0


def section6(T, s):
    f3 = json.load(open(os.path.join(D3, "oort3d_forecast.json")))
    o1 = json.load(open(os.path.join(O1, "oort1_data_code_result.json")))["primary"]
    V, sV, VN = o1["V"], o1["sigma"], o1["V_newton_formB"]
    pg = np.round(np.arange(0, 1.0001, 0.05), 2)
    out = {}
    for fo in FOOT:
        php = interp_p(T - 2 * s, fo)
        vn = np.array(f3["transfer"][f"{fo} w15 M1 r_ac0.5"]["V_N"])
        if php > 0.5:
            shift, BT = None, 0.026
        else:
            shift = float(np.interp(php, pg, vn) - vn[0])
            BT = shift + 0.003
        VU = o1["predictions"]["U_can" if fo == "canonical" else "U_alt"]
        w2 = A2.word_a2(V, sV, VN, VU, BT)[0]
        out[fo] = dict(p_hi=php, transfer_shift=shift, B_T=BT, V=V, sigma_V=sV, V_minus_B_T=V - BT,
                       d_unscreened_at_V_minus_B_T=(V - BT - VU) / sV, d_newton_floor_at_V_minus_B_T=(V - BT - 0.6 * VN) / sV,
                       A2_rule_would_be_word_on_interval=w2)
    return out


def run():
    g = json.load(open(os.path.join(HERE, "oort4_gate.json")))
    if not g["PASS"]:
        sys.exit("REFUSED: the gate did not pass (NO WORD)")
    rows, nraw = read_rows()
    sl = L.slots_from_rows(rows)
    p, t, dmax = orbit_vectors(rows)
    tau = sl["tau0"]
    st = stats(sl, p, t, tau, np.random.default_rng(SEED_POOL))
    T, s = st["H2"]["T"], st["H2"]["sigma"]
    res = dict(rows=nraw, comets=sl["n"], direction_paths_maxdiff=dmax, H2=st["H2"], H2m_information=st["H2m"],
               H3d_information=st["H3d"], footings={})
    for fo in FOOT:
        res["footings"][fo] = dict(word=word(T, s, fo), d_from_E_b=(T - E_B[fo]) / s, d_from_E_a=(T - E_A[fo]) / s,
                                   E_b=E_B[fo], E_a=E_A[fo])
    res["section6_information_only"] = section6(T, s)
    json.dump(res, open(os.path.join(HERE, "oort4_result.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))
    print("No V computed in this run. Section 6 lines change no word of OORT1.")


def twins():
    rows, _ = L.read_code_structure()[:2]
    sl = L.slots_from_rows(rows)
    TPL = templates()
    rng = np.random.default_rng(SEED_TWIN)
    res = {}
    for fi, fo in enumerate(FOOT):
        a = mock_stats(sl, L.truth("a", fo, w=15.0, p=0.6, r_ac=0.5, mech="M1"), TPL, rng)["H2"]
        b = mock_stats(sl, L.truth("b"), TPL, rng)["H2"]
        wa, wb = word(a["T"], a["sigma"], fo), word(b["T"], b["sigma"], fo)
        res[fo] = {"T-a": dict(T=a["T"], sigma=a["sigma"], word=wa, PASS=wa.startswith(("PARTIAL", "DEFICIT"))),
                   "T-b": dict(T=b["T"], sigma=b["sigma"], word=wb, PASS=wb in ("NO DEFICIT OF THE MAXIMAL SIZE", "UNDECIDED"))}
    raw = open(L.CODE_TXT, "rb").read()
    k = raw.find(b" 0.9999")
    raw = raw[:k + 6] + (b"7" if raw[k + 6:k + 7] != b"7" else b"6") + raw[k + 7:]
    tmp = os.path.join(HERE, "mutated_copy_oort4.txt")
    open(tmp, "wb").write(raw)
    caught = L.sha256_file(tmp) != L.logged("sha256-code-txt")
    os.remove(tmp)
    res["T-c"] = dict(mutated_copy_refused=bool(caught), PASS=bool(caught))
    json.dump(res, open(os.path.join(HERE, "oort4_twins.json"), "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    {"--gate": gate, "--run": run, "--twins": twins}[sys.argv[1]]()
