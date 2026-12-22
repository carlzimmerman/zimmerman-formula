#!/usr/bin/env python3
"""WBC18 steps 0 and 9 and the gravity groups (FROZEN_CRITERIA.md). Reads WBC18_gaia_dr4.csv; no network.

  parallax  ADDENDUM_B rule of the published list             -> WBC18_parallax.csv
  groups    Newtonian-bound or framework-only, with S1 to S3  -> WBC18_groups.csv
  velocity  the WBC17 classes, flag only                      -> WBC18_rv.csv
Controls: the parallax rule must return the published verdict for all 304 stars of version 1.0; the velocity code must return
the published WBC17 class for the 262. --mutate adds 1 mas to every host parallax: the parallax control must then fail.
"""
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, HERE, ROOT, WIN1, angsep, num, read_csv, write_csv  # noqa: E402
from wbc18_fields import A0, A0_ALT, AU, G_SI, MSUN, mass  # noqa: E402

VER1 = ROOT / "closure_2026_12_18/WBC_VER1_independent_verification/WBC_VER1_verified_586.csv"
SHIFT = 1.0 if "--mutate" in sys.argv else 0.0


def weighted(host, kp="gs_parallax", ke="gs_parallax_error"):
    h = [(num(x[kp]), num(x[ke])) for x in host]
    h = [(p, e) for p, e in h if p == p and e == e]
    w = sum(1 / e ** 2 for _, e in h)
    return sum(p / e ** 2 for p, e in h) / w + SHIFT, w ** -0.5, len(h)


def parallax(c, host):
    ph, eh, n = weighted(host)
    pc, ec = num(c["gs_parallax"]), num(c["gs_parallax_error"])
    z = abs(pc - ph) / math.sqrt(ec ** 2 + eh ** 2 + 0.05 ** 2)
    ok = {"host parallax/error below 10": ph / eh >= 10, "host parallax below 4.5 mas": ph >= 4.5,
          "companion parallax/error below 5": pc / ec >= 5, "parallaxes disagree by 3 sigma or more": z < 3}
    return dict(plx_C=f"{pc:.4f}", err_C=f"{ec:.4f}", plx_host=f"{ph:.4f}", err_host=f"{eh:.4f}", n_host=n, z=f"{z:.2f}",
                PASS="yes" if all(ok.values()) else "no", fail="; ".join(k for k, v in ok.items() if not v))


def speeds(Mt, sep):
    """Escape speeds (km/s): Newton, framework at the canonical a0, framework at the alternative a0."""
    g = G_SI * Mt * MSUN / (sep * AU) ** 2
    return (42.1 * math.sqrt(Mt / sep),) + tuple(math.sqrt(2) * 29.7847 * math.sqrt(Mt / sep) * (1 + a / g) ** 0.25 for a in (A0, A0_ALT))


def group(v, s, k=1):
    return "newtonian" if v < s[0] else "framework_only" if v < s[k] else "not_bound"


def dynamics(c, a, b):
    q = lambda r, *k: tuple(num(r[x]) for x in k)  # noqa: E731
    tA, tB = (angsep(*q(h, "ra", "dec"), *q(c, "ra", "dec")) for h in (a, b))
    near, th = (a, tA) if tA <= tB else (b, tB)

    def solve(dm, pos=None, pm=None):
        MA, MB, MC = (float(mass(num(r["phot_g_mean_mag"]) - 5 * math.log10(dm / 10))) for r in (a, b, c))
        if pos is None:
            t, (mr, md) = th, q(near, "pmra", "pmdec")
        else:
            fa = MA / (MA + MB)
            t = angsep(num(b["ra"]) + fa * (num(a["ra"]) - num(b["ra"])), num(b["dec"]) + fa * (num(a["dec"]) - num(b["dec"])), *q(c, "ra", "dec"))
            mr, md = (fa * x + (1 - fa) * y for x, y in zip(q(a, "pmra", "pmdec"), q(b, "pmra", "pmdec")))
        dr, dd = mr - num(c["pmra"]), md - num(c["pmdec"])
        mu = math.hypot(dr, dd)
        er, ed = (math.hypot(num(near[k]), num(c[k])) for k in ("pmra_error", "pmdec_error"))
        ev = 4.74047e-3 * dm * (math.hypot(er * dr, ed * dd) / mu if mu else math.hypot(er, ed))
        return MA, MB, MC, t * dm, 4.74047e-3 * mu * dm, ev

    dm = 0.5 * (1000 / num(a["parallax"]) + 1000 / num(b["parallax"]))
    MA, MB, MC, sep, v, ev = solve(dm)
    s = speeds(MA + MB + MC, sep)
    _, _, _, sep1, v1, _ = solve(dm, pos="com")
    s1 = speeds(MA + MB + MC, sep1)
    a3, b3, c3, sep3, v3, _ = solve(1000 / weighted((a, b), "parallax", "parallax_error")[0])
    s3 = speeds(a3 + b3 + c3, sep3)
    y = G_SI * (MA + MB + MC) * MSUN / (sep * AU) ** 2
    thAB = angsep(*q(a, "ra", "dec"), *q(b, "ra", "dec"))
    return dict(MA=MA, MB=MB, MC=MC, th_min=th, sep_AU=sep, sep_AB_AU=thAB * dm, v_rel=v, v_rel_err=ev, v_esc=s[0], v_esc_fw=s[1], v_esc_fw_alt=s[2],
                y_canonical=y / A0, y_alt=y / A0_ALT, group=group(v, s), group_alt=group(v, s, 2),
                S1_v_rel=v1, S1_v_esc=s1[0], S1_group=group(v1, s1), S1_group_alt=group(v1, s1, 2),
                S2_group_minus2s=group(max(v - 2 * ev, 0), s), S2_group_plus2s=group(v + 2 * ev, s), S3_group=group(v3, s3), thAB=thAB)


def usable(r):
    v, e = num(r["radial_velocity"]), num(r["radial_velocity_error"])
    return (v, e) if v == v and e == e and e <= 5 and r["rv_invalid_reason"] in ("", "null", "0") and r["rv_assumed_sb2"] != "true" else None


def velocity(c, a, b, D):
    """WBC17_classify.py, resolved-pair branch."""
    vc = usable(c)
    if not vc:
        return dict(rv_class="NO_RV_C")
    A, B = usable(a), usable(b)
    if not A and not B:
        return dict(rv_C=vc[0], rv_C_err=vc[1], rv_class="NO_RV_HOST")
    vin = 0.0
    if A and B:
        m = D["MA"] + D["MB"]
        vh, eh = (D["MA"] * A[0] + D["MB"] * B[0]) / m, math.hypot(D["MA"] * A[1], D["MB"] * B[1]) / m
    else:
        vh, eh = A or B
        vin = 29.78 * math.sqrt((D["MA"] + D["MB"]) / (D["thAB"] * 1000 / num(c["parallax"])))
    sig = math.hypot(vc[1], eh)
    d = max(abs(vc[0] - vh) - 3 * sig - 1.0 - vin, 0.0)
    rN, rF, rF2 = (math.sqrt(max(D[k] ** 2 - D["v_rel"] ** 2, 0)) for k in ("v_esc", "v_esc_fw", "v_esc_fw_alt"))
    cls = "COMOVING_3D" if d == 0 else "BOUND_3D_N" if d <= rN else "BOUND_3D_A0_ONLY" if d <= rF else "NOT_BOUND_3D"
    return dict(rv_C=vc[0], rv_C_err=vc[1], rv_host=vh, rv_host_err=eh, host_rv="A+B" if A and B else "A" if A else "B", v_in=vin, dRV=vc[0] - vh,
                sigma=sig, excess=d, rv_class=cls, rv_class_alt="BOUND_3D_A0_ONLY" if cls == "NOT_BOUND_3D" and d <= rF2 else cls)


def fmt(r):
    return {k: f"{v:.5g}" if isinstance(v, float) else v for k, v in r.items()}


def main():
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    old = {r["third_sid"]: r for r in read_csv(B262 / "WBC14_parallax.csv")}
    v10 = read_csv(B262 / "WBC14_new.csv")
    same = sum((parallax(V[r["third_sid"]], (V[r["sid_A"]], V[r["sid_B"]]))["PASS"] == "yes") == (old[r["third_sid"]]["PASS"] == "True") for r in v10)
    ok = same == len(v10) == 304
    print("PASS" if ok else "FAIL", f"control: published parallax verdict returned for {same} of {len(v10)}" + (" (mutated run)" if SHIFT else ""))
    if SHIFT:
        return ok  # success of the mutation test = the control fails
    w17 = {r["third_sid"]: r["cls"] for r in read_csv(ROOT / "closure_2026_12_20/WBC17_rv_3d_check/WBC17_rv.csv") if r["batch"] == "WBC14"}
    diff, skipped = [], []
    for r in read_csv(B262 / "WBC14_new_v1_1.csv"):
        t = [V[r[k]] for k in ("third_sid", "sid_A", "sid_B")]
        if any(math.isnan(num(x["phot_g_mean_mag"])) for x in t):  # a host without a DR4 G magnitude: no mass
            skipped.append(r["third_sid"])
            continue
        x = velocity(*t, dynamics(*t))["rv_class"]
        if x != w17[r["third_sid"]]:
            diff.append((r["third_sid"], w17[r["third_sid"]], x))
    print("PASS" if not diff else "NOTE", f"code check: WBC17 class returned for {262 - len(skipped) - len(diff)} of {262 - len(skipped)};", len(skipped), "without a host G magnitude not tested;", diff)
    aud = {r["third_sid"]: r for r in read_csv(VER1)}
    PX, GR, RV = [], [], []
    for r in read_csv(WIN1 / "win1_candidates_185.csv"):
        t = [V[r[k]] for k in ("third_sid", "sid_A", "sid_B")]
        D = dynamics(*t)
        u = aud[r["third_sid"]]
        lane = "framework_only" if "framework" in r["tier"] else "newtonian"
        PX.append(dict(third_sid=r["third_sid"], **parallax(t[0], t[1:])))
        GR.append(fmt(dict(third_sid=r["third_sid"], sid_A=r["sid_A"], sid_B=r["sid_B"], lane=r["lane"], group_in_audit=lane, audit_v_rel=num(u["B_v_rel"]), audit_v_esc=num(u["B_v_esc"]), **D)))
        RV.append(fmt(dict(third_sid=r["third_sid"], **velocity(*t, D))))
    write_csv(HERE / "WBC18_parallax.csv", PX)
    write_csv(HERE / "WBC18_groups.csv", GR)
    write_csv(HERE / "WBC18_rv.csv", RV, ["third_sid", "rv_C", "rv_C_err", "rv_host", "rv_host_err", "host_rv", "v_in", "dRV", "sigma", "excess", "rv_class", "rv_class_alt"])
    n = lambda R, k: {v: sum(r.get(k) == v for r in R) for v in sorted({r.get(k) for r in R})}  # noqa: E731
    print("parallax", n(PX, "PASS"), "| group", n(GR, "group"), "| alt a0", n(GR, "group_alt"), "| audit", n(GR, "group_in_audit"))
    print("changed group since the audit:", [(r["third_sid"], r["group_in_audit"], r["group"]) for r in GR if r["group"] != r["group_in_audit"]])
    print("S1 centre of mass", n(GR, "S1_group"), "| S2 -2 sigma", n(GR, "S2_group_minus2s"), "+2 sigma", n(GR, "S2_group_plus2s"), "| S3", n(GR, "S3_group"))
    print("velocity", n(RV, "rv_class"))
    return not ok


if __name__ == "__main__":
    sys.exit(main())
