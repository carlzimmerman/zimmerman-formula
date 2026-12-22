#!/usr/bin/env python3
"""TEN1: the checks of FROZEN_CRITERIA.md for the ten companions that the 262 list left out by mistake. Queries only, no file downloads.

The recheck's own scripts (WIN2_corrected_records/catalogue_recheck/win2_*.py) run unchanged, on another star list: this script copies them into a work
folder with the same layout, whose two "published lists" hold the ten stars and 14 controls. Parallax, centre of mass and velocities are computed here, from
the written rules, and must give the numbers on record for the controls.

  python3 -I ten1_run.py prepare WORK           star list, Gaia DR4 values, older ids (ESA archive; ids as text)
  python3 -I ten1_run.py run WORK LISTS WDS     every search, normal and shifted.  LISTS = folder with the lists that are not on VizieR and triples/;
                                                WDS = the Washington table (B/wds/wds) as saved for the recheck
  python3 -I ten1_run.py literature WORK        older numbers that were never searched, and Zenodo again by every number (the recheck's own script needs a control that our new record no longer names)
  python3 -I ten1_run.py grade WORK             controls first, then one word per star: ten1_stars.csv, ten1_controls.csv, ten1.out
Information only: publishes nothing, adopts nothing, moves no gate word. kappa = 1/2 is FITTED.
"""
import concurrent.futures as cf, csv, io, json, math, os, shutil, subprocess, sys, time, urllib.parse, urllib.request

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); K = 4.740470
R14, R16, REC, WIN1 = "closure_2026_12_18/WBC14_wbc13_verification", "closure_2026_12_18/WBC16_wbc15_verification", "closure_2026_12_21/WIN2_corrected_records/catalogue_recheck", "closure_2026_12_21/WIN1_wins_and_publishing"
TEN = """431078239638600576 1032805086248448896 1160118323608235904 1328261452818844160 1675014812826922624
         1885215631895364096 2010442137922759168 2157885341534242176 4501800177812729344 5663141154050406016""".split()
rd = lambda *p: list(csv.DictReader(open(os.path.join(*p), newline="", encoding="utf-8")))


def write(p, R, F=None):
    with open(p, "w", newline="", encoding="utf-8") as f: w = csv.DictWriter(f, F or list(R[0]), extrasaction="ignore"); w.writeheader(); w.writerows(R)


def controls():   # for each publication with a hit (alphabetical), the star with the lowest Gaia number; then the next stars by number until there are 14
    L = [r for r in rd(ROOT, REC, "win2_listings.csv") if r["grade"] != "other"]; pick = []
    for p in sorted({r["publication"] for r in L}):
        i = min((r["dr4_source_id"] for r in L if r["publication"] == p), key=int)
        if i not in pick: pick.append(i)
    for i in sorted({r["dr4_source_id"] for r in L}, key=int):
        if len(pick) < 14 and i not in pick: pick.append(i)
    return pick, len({r["publication"] for r in L})


def tap(q):
    d = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
    for k in range(6):
        try:
            t = urllib.request.urlopen(urllib.request.Request("https://gea.esac.esa.int/tap-server/tap/sync", d, {"User-Agent": "catalogue-check"}), timeout=60).read().decode()
            if not t.lstrip().startswith("<"): return list(csv.DictReader(io.StringIO(t)))
        except Exception as e: print("retry", k, str(e)[:90], flush=True)
        time.sleep(4 + 4 * k)
    sys.exit("the archive did not answer")


def prepare(work):
    pick, n = controls(); A, B = rd(ROOT, R14, "WBC14_new_v1_1.csv"), rd(ROOT, R16, "WBC16_new.csv"); F = {r["third_sid"]: r for r in rd(ROOT, R14, "WBC14_final.csv")}
    ten = [dict(F[i], name=f"TEN1 {k + 1}") for k, i in enumerate(TEN)]; a = ten + [r for r in A if r["third_sid"] in pick]; b = [r for r in B if r["third_sid"] in pick]
    assert len(a) + len(b) == 24 and not set(TEN) & {r["third_sid"] for r in A + B}
    for d in (R14, R16, REC, WIN1): os.makedirs(os.path.join(work, d), exist_ok=True)
    write(os.path.join(work, R14, "WBC14_new_v1_1.csv"), a, list(A[0])); write(os.path.join(work, R16, "WBC16_new.csv"), b, list(B[0]))
    for f in os.listdir(os.path.join(ROOT, REC)):
        if f.endswith(".py"): shutil.copy(os.path.join(ROOT, REC, f), os.path.join(work, REC, f))
    shutil.copy(os.path.join(ROOT, WIN1, "win1_duplicates_14.csv"), os.path.join(work, WIN1))
    ids = sorted({r[k] for r in a + b for k in ("third_sid", "sid_A", "sid_B") if r[k]}, key=int); lst = ",".join(ids)
    g4 = tap("SELECT source_id, phot_g_mean_mag, parallax, parallax_error, radial_velocity, radial_velocity_error, rv_assumed_sb2, rv_invalid_reason FROM gaiadr4.gaia_source WHERE source_id IN (" + lst + ")")
    pos = {r["source_id"]: r for r in tap("SELECT source_id, ra, dec, pmra, pmdec FROM gaiadr4.all_source_astrometry WHERE source_id IN (" + lst + ")")}; g4 = [dict(pos[r["source_id"]], **r) for r in g4]   # positions and motions from the table the search used
    assert sorted(r["source_id"] for r in g4) == sorted(ids) and all(r["pmra"] for r in g4)
    write(os.path.join(work, REC, "win2_star_values.csv"), [dict(r, G=r["phot_g_mean_mag"]) for r in g4], ["source_id", "ra", "dec", "pmra", "pmdec", "G"]); write(os.path.join(HERE, "ten1_gaia_dr4.csv"), sorted(g4, key=lambda r: int(r["source_id"])))
    x43 = tap("SELECT source_id,dr3_source_id,angular_distance,magnitude_difference,probable_match FROM gaiadr4.dr3_neighbourhood WHERE source_id IN (" + lst + ")"); i3 = sorted({r["dr3_source_id"] for r in x43}, key=int)
    x32 = tap("SELECT dr3_source_id,dr2_source_id,angular_distance,magnitude_difference FROM gaiadr3.dr2_neighbourhood WHERE dr3_source_id IN (" + ",".join(i3) + ")")
    g3 = tap("SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,astrometric_params_solved FROM gaiadr3.gaia_source WHERE source_id IN (" + ",".join(i3) + ")")
    os.makedirs(os.path.join(work, "esa"), exist_ok=True)
    for f, rows, done in (("x43", x43, ids), ("x32", x32, i3), ("g3", g3, i3)): json.dump(dict(rows=rows, done=done), open(os.path.join(work, "esa", f + ".json"), "w"))
    json.dump(dict(controls=pick, publications=n), open(os.path.join(work, "controls.json"), "w"))
    r = subprocess.run([sys.executable, "-B", os.path.join(work, REC, "win2_chain.py"), os.path.join(work, "esa")], capture_output=True, text=True); print(r.stdout, r.stderr[-600:]); print(f"{len(a) + len(b)} companions ({len(TEN)} + {len(pick)} controls for {n} publications), {len(ids)} stars, {len(i3)} DR3 ids")


def run(work, lists, wds):
    P = os.path.join(work, REC); J = {}
    for tail, extra in (("", []), ("_SHIFT60", ["--shift60"])):
        for f, a in (("win2_catalogues", []), ("win2_more", [lists]), ("win2_triples", [os.path.join(lists, "triples")]), ("win2_wds", [wds])): J[f + tail] = [f + ".py"] + a + extra

    def one(k):
        t = time.time(); r = subprocess.run([sys.executable, "-B", os.path.join(P, J[k][0])] + J[k][1:], capture_output=True, text=True, cwd=P); return k, r.returncode, time.time() - t, r.stdout, r.stderr
    bad = 0
    with cf.ThreadPoolExecutor(4) as ex:
        for k, c, t, o, e in ex.map(one, J): print(f"=== {k}: exit {c}, {t:.0f} s\n{o[-2600:]}{e[-900:]}", flush=True); bad += c != 0
    if bad: sys.exit(f"{bad} searches did not finish")
    J.clear(); J["win2_status"] = ["win2_status.py"]; k, c, t, o, e = one("win2_status"); print(f"=== {k}: exit {c}\n{o}{e[-900:]}")
    if c: sys.exit(1)
    J.update(win2_clusters=["win2_clusters.py"], win2_clusters_SHIFT60=["win2_clusters.py", "--shift60"], win2_merged_gap=["win2_merged_gap.py", lists])
    with cf.ThreadPoolExecutor(4) as ex:
        for k, c, t, o, e in ex.map(one, [k for k in J if k != "win2_status"]): print(f"=== {k}: exit {c}, {t:.0f} s\n{o[-3000:]}{e[-900:]}", flush=True)


def zenodo(s):   # every record, all versions, whose text holds this number
    for k in range(6):
        r = subprocess.run(["curl", "-s", "-m", "40", "-A", "catalogue-check", "https://zenodo.org/api/records?size=25&all_versions=true&q=" + urllib.parse.quote(f'"{s}"')], capture_output=True, text=True).stdout; time.sleep(0.8)
        try: return [f"{h.get('doi', '')} {h['metadata']['title'][:80]}" for h in json.loads(r)["hits"]["hits"]]
        except (json.JSONDecodeError, KeyError): time.sleep(4 * (k + 1))
    sys.exit("Zenodo did not answer")


def literature(work):
    old = {r["third_sid"]: r for r in rd(ROOT, R14, "WBC14_literature.csv")}; chain = {i: {i} for i in TEN}; c = zenodo("1533758183184133120")   # control: printed in the older versions of our own record
    for r in rd(work, REC, "win2_id_chain.csv"):
        if r["dr4_source_id"] in chain: chain[r["dr4_source_id"]].update(x for x in (r["dr3_source_id"], r["dr2_source_id"]) if x)
    if not c: sys.exit("the control is missing")
    out = [dict(dr4_source_id=i, number=s, searched_on_18_december="yes" if s in (i, old[i]["dr3_source_id"]) and (old[i]["zenodo_hits"], old[i]["openalex_hits"]) == ("0", "0") else "no", zenodo_today="; ".join(zenodo(s))) for i in TEN for s in sorted(chain[i])]
    print(f"{len(out)} numbers of {len(TEN)} stars; never searched before (an older number that differs): {sum(o['searched_on_18_december'] == 'no' for o in out)}; Zenodo today: control found in {len(c)} versions of our own record, the ten in {sum(bool(o['zenodo_today']) for o in out)} records")
    write(os.path.join(HERE, "ten1_literature.csv"), out)


fl = lambda x: float(x) if x not in ("", None) else math.nan


def parallax(G, r):   # addendum B of the 262 list
    h = [(fl(G[s]["parallax"]), fl(G[s]["parallax_error"])) for s in (r["sid_A"], r["sid_B"])]; h = [x for x in h if not math.isnan(x[0]) and not math.isnan(x[1])]; w = sum(e ** -2 for _, e in h); p, s = sum(q / e ** 2 for q, e in h) / w, w ** -0.5
    c, e = fl(G[r["third_sid"]]["parallax"]), fl(G[r["third_sid"]]["parallax_error"]); z = abs(c - p) / math.sqrt(e * e + s * s + 0.05 ** 2)
    return dict(plx_C=c, err_C=e, plx_host=p, err_host=s, z_plx=z, plx_fail=";".join(n for n, ok in (("host_snr", p / s >= 10), ("host_plx", p >= 4.5), ("comp_snr", c / e >= 5), ("disagree", z < 3)) if not ok))


def centre(G, r, M):   # speed and separation against the centre of mass of the host pair, and the two limits of the note
    A0, GN, MS, AU = 9.36e-11, 6.67430e-11, 1.98892e30, 1.495978707e11; a, b, c = (G[r[k]] for k in ("sid_A", "sid_B", "third_sid")); m = [float(M[k]) for k in ("M_A", "M_B", "M_C")]; f, d = m[0] / (m[0] + m[1]), float(r["sep_AU"]) / float(r["th_min"])
    x = {k: f * float(a[k]) + (1 - f) * float(b[k]) for k in ("ra", "dec", "pmra", "pmdec")}; s = math.hypot((float(c["ra"]) - x["ra"]) * math.cos(math.radians(float(c["dec"]))), float(c["dec"]) - x["dec"]) * 3600 * d
    v = K * d / 1000 * math.hypot(float(c["pmra"]) - x["pmra"], float(c["pmdec"]) - x["pmdec"]); y = GN * sum(m) * MS / (s * AU) ** 2 / A0; n = 42.1 * math.sqrt(sum(m) / s); l = math.sqrt(2) * 29.7847 * math.sqrt(sum(m) / s) * (1 + 1 / y) ** 0.25
    return dict(v_cm=v, v_esc_cm=n, v_a0_cm=l, group_cm="newtonian_bound" if v < n else "a0_line_only" if v < l else "neither")


def velocity(G, r, M):   # the frozen rule of WBC17
    ok = lambda s: G[s]["radial_velocity"] and G[s]["radial_velocity_error"] and float(G[s]["radial_velocity_error"]) <= 5 and float(G[s]["rv_invalid_reason"] or 0) == 0 and G[s]["rv_assumed_sb2"].lower() != "true"; g = lambda s: (float(G[s]["radial_velocity"]), float(G[s]["radial_velocity_error"]))
    if not ok(r["third_sid"]): return dict(rv_class="NO_RV_C")
    h = [s for s in (r["sid_A"], r["sid_B"]) if ok(s)]
    if not h: return dict(rv_class="NO_RV_HOST")
    a, b, vin = float(M["M_A"]), float(M["M_B"]), 0.0
    if len(h) == 2: (p, e), (q, f) = g(h[0]), g(h[1]); rh, eh = (a * p + b * q) / (a + b), math.hypot(a * e, b * f) / (a + b)
    else:
        rh, eh = g(h[0]); A, B = G[r["sid_A"]], G[r["sid_B"]]; s = math.hypot((float(A["ra"]) - float(B["ra"])) * math.cos(math.radians(float(A["dec"]))), float(A["dec"]) - float(B["dec"])) * 3.6e6 / float(r["plx"]); vin = 29.78 * math.sqrt((a + b) / s)
    c, e = g(r["third_sid"]); sig = math.hypot(e, eh); d = max(abs(c - rh) - 3 * sig - 1 - vin, 0); v2 = float(r["v_rel"]) ** 2; n, f = (math.sqrt(max(float(r[k]) ** 2 - v2, 0)) for k in ("v_esc", "v_esc_fw"))
    return dict(dRV=c - rh, sigma_RV=sig, v_in=vin, rv_class="COMOVING_3D" if d == 0 else "BOUND_3D_N" if d <= n else "BOUND_3D_A0_ONLY" if d <= f else "NOT_BOUND_3D")


def grade(work):
    P = os.path.join(work, REC); G = {r["source_id"]: r for r in rd(HERE, "ten1_gaia_dr4.csv")}; C = json.load(open(os.path.join(work, "controls.json"))); S = {r["dr4_source_id"]: r for r in rd(P, "win2_status.csv")}; S0 = {r["dr4_source_id"]: r for r in rd(ROOT, REC, "win2_status.csv")}
    M = {r["third_sid"]: r for r in rd(ROOT, R14, "WBC14_masses.csv")}; L = [r for r in rd(work, R14, "WBC14_new_v1_1.csv")]; L16 = {r["third_sid"] for r in rd(work, R16, "WBC16_new.csv")}; log, out, ctl = [], [], []
    PX, HM, RV = ({r[k]: r for r in t} for t, k in ((rd(ROOT, R14, "WBC14_parallax.csv"), "third_sid"), (rd(ROOT, REC, "win2_host_motion.csv"), "dr4_source_id"), (rd(ROOT, "closure_2026_12_20/WBC17_rv_3d_check", "WBC17_rv.csv"), "third_sid")))
    calc = {r["third_sid"]: dict(parallax(G, r), **centre(G, r, M[r["third_sid"]]), **velocity(G, r, M[r["third_sid"]])) for r in L}
    for i in C["controls"]:   # known answers
        o = dict(dr4_source_id=i, list=S0[i]["list"], status_on_record=S0[i]["status"], status_here=S[i]["status"], same_listings="yes" if S0[i]["listed_in"] == S[i]["listed_in"] else "no", listed_in=S[i]["listed_in"]); q = calc.get(i)
        if q: o.update(parallax_same="yes" if max(abs(q[k] - float(PX[i][k])) for k in ("plx_C", "err_C", "plx_host", "err_host", "z_plx")) < 1e-6 and not q["plx_fail"] else "no", centre_same="yes" if q["group_cm"] == HM[i]["group_centre_of_mass"] and abs(q["v_cm"] - float(HM[i]["v_rel_centre_of_mass"])) < 1e-3 else "no", velocity_same="yes" if q["rv_class"] == RV[i]["cls"] else "no")
        ctl.append(o)
    bad = [o["dr4_source_id"] for o in ctl if o["status_on_record"] != o["status_here"] or "no" in (o["same_listings"], o.get("parallax_same"), o.get("centre_same"), o.get("velocity_same"))]
    log.append(f"controls: {len(ctl)} stars covering {C['publications']} publications; same status, same listings and same parallax, centre-of-mass and velocity results: {len(ctl) - len(bad)}" + (f"; DIFFERENT {bad}" if bad else ""))
    shift = {f: open(os.path.join(P, f + "_SHIFT60.out"), encoding="utf-8").read() for f in ("win2_catalogues", "win2_more", "win2_triples", "win2_wds", "win2_clusters")}
    W = rd(P, "win2_wds.csv"); lit = {r["third_sid"]: [] for r in L}; gap = open(os.path.join(P, "win2_merged_gap.out"), encoding="utf-8").read(); cl = {r["dr4_source_id"]: r for r in rd(P, "win2_clusters.csv")} if os.path.exists(os.path.join(P, "win2_clusters.csv")) else {}
    for r in rd(HERE, "ten1_literature.csv"): lit[r["dr4_source_id"]].append((r["number"], r["zenodo_today"], r["searched_on_18_december"] == "no"))
    for r in L[:10]:
        i = r["third_sid"]; q, s = calc[i], S[i]; w = [x for x in W if x["dr4_source_id"] == i]; hit = [x for x in lit.get(i, []) if x[1] or x[2]]; fail = [f"parallax ({q['plx_fail']})"] * bool(q["plx_fail"]) + ["Washington catalogue"] * bool(w) + ["number in the literature"] * bool(hit)
        out.append(dict(name=r["name"], dr4_source_id=i, G=f"{float(r['G']):.2f}", plx=f"{q['plx_C']:.3f}", sep_arcsec=f"{float(r['th_min']):.2f}", sep_AU=f"{float(r['sep_AU']):.0f}", word="FAILS" if fail else "WOULD BE NEW" if s["status"] == "new" else "LISTED BEFORE", fails="; ".join(fail), listed_status=s["status"], listed_in=s["listed_in"], listed_with=s["listed_with"], other=s["other"],
                        z_plx=f"{q['z_plx']:.2f}", plx_host=f"{q['plx_host']:.3f}", v_rel=f"{float(r['v_rel']):.3f}", v_esc=f"{float(r['v_esc']):.3f}", v_centre_of_mass=f"{q['v_cm']:.3f}", v_esc_centre_of_mass=f"{q['v_esc_cm']:.3f}", group_centre_of_mass=q["group_cm"], rv_class=q["rv_class"], dRV="" if "dRV" not in q else f"{q['dRV']:.2f}", sigma_RV="" if "sigma_RV" not in q else f"{q['sigma_RV']:.2f}",
                        cluster=cl.get(i, {}).get("group", ""), separate_in_dr3=s["separate_in_dr3"], host_A=r["sid_A"], host_B=r["sid_B"], ra=r["ra"], dec=r["dec"]))
    n = lambda w: sum(o["word"] == w for o in out); log.append(f"the ten: WOULD BE NEW {n('WOULD BE NEW')}, LISTED BEFORE {n('LISTED BEFORE')} (vetted {sum(o['word'] == 'LISTED BEFORE' and o['listed_status'] == 'known' for o in out)}, candidate only {sum(o['word'] == 'LISTED BEFORE' and o['listed_status'] == 'candidate' for o in out)}), FAILS {n('FAILS')}")
    for o in out: log.append(f"  {o['name']:7s} {o['dr4_source_id']:>19s} G {o['G']} {o['sep_arcsec']}\" {o['sep_AU']} AU: {o['word']}{' ' + o['fails'] if o['fails'] else ''} | {o['listed_status']}: {o['listed_in'] or '-'} | parallax z {o['z_plx']} | centre of mass {o['v_centre_of_mass']} of {o['v_esc_centre_of_mass']} km/s {o['group_centre_of_mass']} | {o['rv_class']} {o['dRV']} +- {o['sigma_RV']} | cluster {o['cluster'] or '-'} | {o['other'] or '-'}")
    log += ["shifted positions and altered ids:"] + ["  " + f + ": " + " / ".join(x.strip() for x in t.strip().split("\n") if "list" in x or "any" in x)[:420] for f, t in shift.items()] + ["merged-list gap, this run: " + " | ".join(x for x in gap.split("\n") if x.startswith("262 list"))]
    log.append("Information only: publishes nothing, adopts nothing; no gate word moves; kappa = 1/2 FITTED")
    if not bad: write(os.path.join(HERE, "ten1_stars.csv"), out)
    write(os.path.join(HERE, "ten1_controls.csv"), ctl, list(max(ctl, key=len))); print("\n".join(log)); open(os.path.join(HERE, "ten1.out"), "w", encoding="utf-8").write("\n".join(log) + "\n"); sys.exit(1 if bad else 0)


if __name__ == "__main__": dict(prepare=prepare, run=run, literature=literature, grade=grade)[sys.argv[1]](*sys.argv[2:])
