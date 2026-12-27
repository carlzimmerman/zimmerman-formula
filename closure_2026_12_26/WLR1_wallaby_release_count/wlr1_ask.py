"""WLR1: ask the archives what is public. Lists only, no data. python3 -I wlr1_ask.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, urllib.parse, urllib.request
H = os.path.dirname(os.path.abspath(__file__)); C = os.path.join(H, "..", "..", "_external_data", "wlr1"); os.makedirs(C, exist_ok=True); T = "https://casda.csiro.au/casda_vo_tools/tap"; D = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus"
def ask(u, q):
    d = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode(); return urllib.request.urlopen(urllib.request.Request(u + "/sync", data=d, headers={"User-Agent": "python-urllib"}), timeout=60).read().decode("utf8", "replace")
print("WALLABY tables of galaxies at CSIRO:\n" + ask(T, "SELECT table_name FROM TAP_SCHEMA.tables WHERE LOWER(table_name) LIKE '%wallaby%'"))
print("WALLABY collections at CSIRO:\n" + ask(T, "SELECT obs_collection, COUNT(*) AS n, MIN(obs_release_date) AS first_release, MAX(obs_release_date) AS last_release FROM ivoa.obscore WHERE obs_collection LIKE '%WALLABY%' GROUP BY obs_collection"))
print("observations of the full survey, by quality:\n" + ask(T, "SELECT quality_level, COUNT(DISTINCT obs_id) AS n, MAX(obs_release_date) AS last_release FROM ivoa.obscore WHERE obs_collection='WALLABY' AND dataproduct_subtype='spectral.restored.3d' GROUP BY quality_level"))
print("WALLABY at the Canadian archive (pilot):\n" + ask(D, "SELECT COUNT(*) AS n, MAX(o.lastModified) AS last_change FROM caom2.Observation AS o WHERE o.collection='WALLABY'"))
open(os.path.join(C, "sp.csv"), "w").write(ask(T, "SELECT obs_id, filename, s_ra, s_dec, s_fov, s_resolution, em_min, em_max, t_exptime, quality_level, obs_release_date, access_estsize FROM ivoa.obscore WHERE obs_collection='WALLABY' AND dataproduct_subtype='spectral.restored.3d'"))
