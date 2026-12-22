#!/usr/bin/env python3
"""WIN2: how much of a companion's relative speed is the host star's own orbit? Both published lists compare the companion with one host star. That star moves
around its partner, and the groups (Newtonian-bound, bound only on the a0 line) do not allow for it. Added after the lists were known; it moves no star.

  python3 -B win2_host_motion.py --fetch    ESA archive: the acceleration solutions of the hosts of the 98 list  -> win2_host_acceleration.csv
  python3 -B win2_host_motion.py            -> win2_host_motion.csv, win2_host_motion.out

262 list (host pairs that Gaia resolves): speed and separation against the centre of mass of the pair, with the published masses (from brightness) and the published
distance; then the published limits again. DR4 values: win2_star_values.csv. Same question as test S1 of lane WBC18.
98 list (hosts with an unseen partner): the change of the host's own velocity on the sky during the 5.5 years of Gaia DR4, |acceleration| x 5.5 yr / parallax.
"""
import csv, io, math, os, sys, time, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); W = os.path.join(ROOT, "closure_2026_12_18")
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8"))); K = 4.740470; YEARS = 5.5; A0, GSI, MSUN, AU = 9.36e-11, 6.67430e-11, 1.98892e30, 1.495978707e11
P14, P16 = rd(os.path.join(W, "WBC14_wbc13_verification/WBC14_new_v1_1.csv")), rd(os.path.join(W, "WBC16_wbc15_verification/WBC16_new.csv")); ACC = os.path.join(HERE, "win2_host_acceleration.csv")
COL = "source_id,solution_type,parallax,acceleration_ra,acceleration_ra_error,acceleration_dec,acceleration_dec_error,derivative_acceleration_ra,derivative_acceleration_dec,significance"


def write(p, R):
    with open(p, "w", newline="", encoding="utf-8") as h: w = csv.DictWriter(h, list(R[0])); w.writeheader(); w.writerows(R)


if "--fetch" in sys.argv:
    q = f"select {COL} from gaiadr4.nss_acceleration_astro where source_id in ({','.join(sorted({r['sid_A'] for r in P16}))})"
    for k in range(6):
        try: t = urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync", data=urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode(), headers={"User-Agent": "python-urllib"}), timeout=60).read().decode(); break
        except Exception as e: print("try", k + 1, e); time.sleep(8)
    else: sys.exit("the archive did not answer")
    R = sorted(csv.DictReader(io.StringIO(t)), key=lambda r: int(r["source_id"])); write(ACC, R); print(len(R), "acceleration solutions for", len({r["sid_A"] for r in P16}), "hosts"); sys.exit(0)


def unit(ra, dec): a, d = math.radians(ra), math.radians(dec); return (math.cos(d) * math.cos(a), math.cos(d) * math.sin(a), math.sin(d))


def angle(p, q):   # arcsec between two unit vectors
    c = (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]); return math.degrees(math.atan2(math.sqrt(sum(x * x for x in c)), sum(x * y for x, y in zip(p, q)))) * 3600


def limits(m, s):   # the two escape speeds of the note, km/s
    y = GSI * m * MSUN / (s * AU) ** 2 / A0; n = 42.1 * math.sqrt(m / s); return n, math.sqrt(2) * 29.7847 * math.sqrt(m / s) * (1 + 1 / y) ** 0.25


group = lambda v, l: "newtonian_bound" if v < l[0] else "a0_line_only" if v < l[1] else "neither"; TIER = {"clean_pending_simbad": "newtonian_bound", "framework_only": "a0_line_only"}
V = {r["source_id"]: r for r in rd(os.path.join(HERE, "win2_star_values.csv"))}; M = {r["third_sid"]: r for r in rd(os.path.join(W, "WBC14_wbc13_verification/WBC14_masses.csv"))}
out, log, worst = [], [], 0.0
for r in P14:
    a, b, c = ({k: float(V[r[s]][k]) for k in ("ra", "dec", "pmra", "pmdec")} for s in ("sid_A", "sid_B", "third_sid")); mA, mB, mC = (float(M[r["third_sid"]][k]) for k in ("M_A", "M_B", "M_C")); dist = float(r["sep_AU"]) / float(r["th_min"])
    u = {k: unit(x["ra"], x["dec"]) for k, x in (("a", a), ("b", b), ("c", c))}; near = a if angle(u["a"], u["c"]) <= angle(u["b"], u["c"]) else b; speed = lambda p, q: K * dist / 1000 * math.hypot(p["pmra"] - q["pmra"], p["pmdec"] - q["pmdec"])
    com = {k: (mA * a[k] + mB * b[k]) / (mA + mB) for k in ("pmra", "pmdec")}; pos = tuple((mA * x + mB * y) / (mA + mB) for x, y in zip(u["a"], u["b"])); s = angle(pos, u["c"]) * dist; v = speed(com, c); l = limits(mA + mB + mC, s)
    worst = max(worst, abs(speed(near, c) - float(r["v_rel"])))
    out.append(dict(list="262 list", dr4_source_id=r["third_sid"], host=r["sid_A"], group=TIER[r["tier"]], mass_A=f"{mA:.3f}", mass_B=f"{mB:.3f}", mass_C=f"{mC:.3f}", v_rel=f"{float(r['v_rel']):.4f}", v_esc=f"{float(r['v_esc']):.4f}", v_rel_centre_of_mass=f"{v:.4f}", v_esc_centre_of_mass=f"{l[0]:.4f}", v_a0_centre_of_mass=f"{l[1]:.4f}",
                    group_centre_of_mass=group(v, l), host_star_speed=f"{speed(near, com):.4f}", host_velocity_change="", solution=""))
assert worst < 1e-3, worst   # the published speeds come back from these values
A = {r["source_id"]: r for r in rd(ACC)}; miss = [r["sid_A"] for r in P16 if r["sid_A"] not in A]
for r in P16:
    h = A.get(r["sid_A"]); d = K * math.hypot(float(h["acceleration_ra"]), float(h["acceleration_dec"])) * YEARS / float(h["parallax"]) if h else None
    out.append(dict(list="98 list", dr4_source_id=r["third_sid"], host=r["sid_A"], group=TIER[r["tier"]], mass_A="", mass_B="", mass_C="", v_rel=f"{float(r['v_rel']):.4f}", v_esc=f"{float(r['v_esc']):.4f}", v_rel_centre_of_mass="", v_esc_centre_of_mass="", v_a0_centre_of_mass="", group_centre_of_mass="", host_star_speed="",
                    host_velocity_change="" if d is None else f"{d:.4f}", solution=h["solution_type"] if h else ""))
write(os.path.join(HERE, "win2_host_motion.csv"), out)
st = {r["dr4_source_id"]: r["status"] for r in rd(os.path.join(HERE, "win2_status.csv"))}; med = lambda x: sorted(x)[len(x) // 2]
log.append(f"262 list: the published relative speeds come back to {worst:.1e} km/s")
for name, keep in (("all 262", lambda s: True), ("new", lambda s: st[s] == "new")):
    for g in ("newtonian_bound", "a0_line_only"):
        q = [o for o in out if o["list"] == "262 list" and o["group"] == g and keep(o["dr4_source_id"])]; log.append(f"  {name}, {g}: {len(q)}; against the centre of mass " + ", ".join(f"{k} {sum(o['group_centre_of_mass'] == k for o in q)}" for k in ("newtonian_bound", "a0_line_only", "neither")) + f"; the host star's own speed: median {med([float(o['host_star_speed']) for o in q]):.2f} km/s")
log.append(f"98 list: hosts without an acceleration solution {len(miss)} {miss}; solutions " + ", ".join(f"{k} {sum(o['solution'] == k for o in out)}" for k in sorted({o["solution"] for o in out if o["solution"]})))
for name, keep in (("all 98", lambda s: True), ("new", lambda s: st[s] == "new")):
    for g in ("newtonian_bound", "a0_line_only"):
        q = [o for o in out if o["list"] == "98 list" and o["group"] == g and keep(o["dr4_source_id"]) and o["host_velocity_change"]]; x = sorted(float(o["host_velocity_change"]) for o in q); e = [float(o["v_rel"]) - float(o["v_esc"]) for o in q]
        log.append(f"  {name}, {g}: {len(q)}; the host's own velocity changed in {YEARS} years by {x[0]:.2f} to {x[-1]:.2f} km/s, median {med(x):.2f}; speed minus Newtonian limit at most {max(e):.3f} km/s")
log.append("Information only: no star changes its group or its list; adopts nothing"); print("\n".join(log)); open(os.path.join(HERE, "win2_host_motion.out"), "w", encoding="utf-8").write("\n".join(log) + "\n")
