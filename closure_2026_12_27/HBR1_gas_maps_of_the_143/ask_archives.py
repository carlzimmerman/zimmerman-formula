"""HBR1: which of the 143 galaxies lie in public gas surveys. Lists only, no maps. Answers printed; nothing fetched to keep."""
import csv, json, math, os, io, collections, importlib.util as iu, urllib.parse, urllib.request
H = os.path.dirname(os.path.abspath(__file__)); P = H + "/../.."; Z = P + "/closure_2026_12_18/ZUD1_zhou_udg_independent_sample/zud1_table.py"
s = iu.spec_from_file_location("z", Z); m = iu.module_from_spec(s); s.loader.exec_module(m); T = {str(r["ID"]): r for r in m.load()}; pos = {}
for r in csv.DictReader(open(P + "/_external_data/hbm4/package/A.csv")): pos["A " + r["id"]] = (float(r["ra"]), float(r["dec"]), float(r["cz"]))
for r in csv.DictReader(open(P + "/_external_data/hbm4/package/C.csv")): z = T[r["id"][3:]]; pos["C " + r["id"]] = (z["RAoc"], z["DEoc"], float(r["cz"]))
def ask(u, q): d = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", MAXREC=200000, QUERY=q)).encode(); return list(csv.DictReader(io.StringIO(urllib.request.urlopen(urllib.request.Request(u + "/sync", data=d, headers={"User-Agent": "python-urllib"}), timeout=180).read().decode("utf8", "replace"))))
def sep(a, d, b, e): a, d, b, e = map(math.radians, (a, d, b, e)); return math.degrees(math.acos(max(-1, min(1, math.sin(d) * math.sin(e) + math.cos(d) * math.cos(e) * math.cos(a - b)))))
print("galaxies", len(pos)); C = "https://casda.csiro.au/casda_vo_tools/tap"
for t in ("wallaby_pdr2_hr_catalogue_v01", "wallaby_pdr2_kinematic_models_v01", "wallaby_pdr2_sourcecatalogue_v01", "wallaby_pilot_dr1_kinmodel_cat_v01", "wallaby_pilot_dr1_sourcefind_cat_v01"):
    R = ask(C, "SELECT * FROM AS102." + t); print("WALLABY", t, len(R), sorted({(k, x["name"]) for k, v in pos.items() for x in R if x.get("ra") and sep(v[0], v[1], float(x["ra"]), float(x["dec"])) < .03}))
R = [x for x in ask(C, "SELECT obs_collection, obs_id, s_ra, s_dec, quality_level, em_min, em_max FROM ivoa.obscore WHERE dataproduct_subtype='spectral.restored.3d' AND s_dec > -10") if x["s_ra"] and x["em_min"]]
for k, v in pos.items():
    h = sorted({(round(sep(v[0], v[1], float(x["s_ra"]), float(x["s_dec"])), 2), x["obs_collection"], x["obs_id"], x["quality_level"]) for x in R if float(x["em_min"]) <= .21106 * (1 + v[2] / 299792.458) <= float(x["em_max"]) and sep(v[0], v[1], float(x["s_ra"]), float(x["s_dec"])) < 3.6})
    if h: print("ASKAP field centre within 3.6 deg:", k, h[:2])
R = ask("https://vo.astron.nl/tap", "SELECT centeralpha, centerdelta, obsid, target, bandpasslo, bandpasshi, accsize FROM apertif_dr1.spectral_cubes")
for k, v in pos.items():
    lam = .21106 * (1 + v[2] / 299792.458); h = sorted((round(sep(v[0], v[1], float(x["centeralpha"]), float(x["centerdelta"])), 2), x["obsid"], x["target"], round(int(x["accsize"]) / 1e9, 1)) for x in R if abs(float(x["centerdelta"]) - v[1]) < .5 and float(x["bandpasslo"]) <= lam <= float(x["bandpasshi"]) and sep(v[0], v[1], float(x["centeralpha"]), float(x["centerdelta"])) < .5)
    if h: print("Apertif cube centre within 0.5 deg:", k, "nights", len({x[1] for x in h}), "nearest (deg, night, field, GB)", h[0])
