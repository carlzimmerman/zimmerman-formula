import json, subprocess, sys, csv, io, concurrent.futures as cf
W = sys.argv[1]; ids = sorted({i for v in json.load(open(W + "/data/gaia_ids.json")).values() for i in v}); print(len(ids), "Gaia numbers")
def q(sql):
    r = subprocess.run(["curl", "-s", "-m", "110", "-A", "catalogue-check", "https://gea.esac.esa.int/tap-server/tap/sync", "--data-urlencode", "REQUEST=doQuery", "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + sql], capture_output=True, text=True); t = r.stdout
    if t.lstrip().startswith("<") or not t: raise RuntimeError(t[:400] or r.stderr[:200])
    return list(csv.DictReader(io.StringIO(t)))
B = [ids[i:i + 480] for i in range(0, len(ids), 480)]; S = lambda b: "(" + ",".join(map(str, b)) + ")"
C = "source_id,solution_type,period,period_error,eccentricity,inclination,semi_major_axis,semi_major_axis_error,a_thiele_innes,b_thiele_innes,f_thiele_innes,g_thiele_innes,semi_amplitude_primary,mass_function,significance,mass_ratio"
jobs = [("orb", f"select {C} from gaiadr4.nss_two_body_orbit where source_id in {S(b)}") for b in B] + [("orb_supp", f"select {C} from gaiadr4.nss_two_body_orbit_supp where source_id in {S(b)}") for b in B] + [("src", f"select source_id,ra,dec,parallax,parallax_error,phot_g_mean_mag,ruwe from gaiadr4.gaia_source where source_id in {S(b)}") for b in B]
out = {"orb": [], "orb_supp": [], "src": []}
with cf.ThreadPoolExecutor(3) as ex:
    for (k, _), r in zip(jobs, ex.map(lambda j: q(j[1]), jobs)): out[k] += r
json.dump(out, open(W + "/data/nss.json", "w")); print({k: len(v) for k, v in out.items()}); print(out["orb"][:1])
