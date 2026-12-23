"""TNG1: galaxies of IllustrisTNG and EAGLE from FlatHub (Flatiron Institute, public, no login), saved as sent. python3 -B tng1_fetch.py -> _external_data/tng1/*.npy and MANIFEST.json. Prints numbers of rows only, no speed.
Data: Nelson et al. 2019 (TNG public release); TNG300/TNG100: Pillepich, Springel, Nelson, Naiman, Marinacci et al. 2018; EAGLE: Schaye et al. 2015, McAlpine et al. 2016. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, time, hashlib, urllib.request, numpy as np; from concurrent.futures import ThreadPoolExecutor
X = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "_external_data", "tng1"); os.makedirs(X, exist_ok=True); B = "https://flathub.flatironinstitute.org/api/{}/data/npy?"
T = ["Subhalo_id", "Subhalo_GrNr", "Subhalo_Flag", "Subhalo_MassInRadType_stars", "Subhalo_MassType_stars", "Subhalo_MassType_dm", "Subhalo_MassInRadType_dm", "Subhalo_HalfmassRadType_stars", "Subhalo_Vmax", "Subhalo_VmaxRad"] + [f"Subhalo_{a}_{c}" for a in ("Pos", "Vel") for c in "xyz"] + ["Group_FirstSub", "Group_M_Crit200", "Group_M_Crit500", "Group_R_Crit200", "Group_R_Crit500"]
E = ["Subhalo_GalaxyID", "Subhalo_GroupNumber", "Subhalo_SubGroupNumber", "Subhalo_MassType_Star", "Subhalo_MassType_DM", "Subhalo_Vmax", "Subhalo_VmaxRadius"] + [f"Subhalo_{a}_{c}" for a in ("CentreOfPotential", "Velocity") for c in "xyz"] + ["FoF_Group_M_Crit200", "FoF_Group_M_Crit500", "FoF_Group_M_Crit2500", "FoF_Group_R_Crit200", "FoF_Group_R_Crit500", "FoF_Group_R_Crit2500"]
J = [("tng", s, n, "Subhalo_MassInRadType_stars=0.1,", T) for s, n in (("TNG300-1", 84), ("TNG300-1", 99), ("TNG300-1", 78), ("TNG300-1", 85), ("TNG300-1", 79), ("TNG100-1", 84), ("TNG100-1", 99))] + [("eagle", "RefL0100N1504", 26, "Subhalo_MassType_Star=0.05,", E)]
def get(j):
    c, s, n, cut, f = j; p = f"{X}/{s}_{n}.npy"; u = B.format(c) + f"simulation={s}&snapshot={n}&type=true&{cut}&fields={','.join(f)}"; t = time.time()
    if not os.path.exists(p):
        with urllib.request.urlopen(u, timeout=580) as r, open(p + ".part", "wb") as o:
            while b := r.read(1 << 20): o.write(b)
        os.replace(p + ".part", p)
    a = np.load(p, allow_pickle=False); return dict(file=os.path.basename(p), rows=len(a), fields=list(a.dtype.names), bytes=os.path.getsize(p), sha256=hashlib.sha256(open(p, "rb").read()).hexdigest(), url=u, seconds=round(time.time() - t))
if __name__ == "__main__":
    with ThreadPoolExecutor(6) as ex: M = list(ex.map(get, J))
    json.dump(M, open(X + "/MANIFEST.json", "w"), indent=0); [print(m["file"], m["rows"], "rows", round(m["bytes"] / 1e6, 1), "MB", m["sha256"][:12], m["seconds"], "s") for m in M]
