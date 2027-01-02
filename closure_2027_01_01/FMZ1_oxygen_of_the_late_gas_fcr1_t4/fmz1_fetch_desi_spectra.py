"""FMZ1: the DESI DR1 spectra (coadds) of the fibres that lie on a galaxy at its HI speed, through NOIRLab SPARCL (anonymous,
public data). Run with a Python that has sparclclient. Writes _external_data/fmz1/desi_spectra/<targetid>_<survey>_<program>.npz."""
import os, sys, numpy as np, pandas as pd
from sparcl.client import SparclClient
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(ROOT, "_external_data", "fmz1", "desi_spectra")
os.makedirs(OUT, exist_ok=True)
R = pd.read_csv(os.path.join(ROOT, "_external_data", "fmz1", "desi_near.csv")); P = pd.read_csv(os.path.join(HERE, "fmz1_places.csv")).drop_duplicates("name").set_index("name")
R = R[(R.z * 299792.458 - P.loc[R.name, "cz"].values).abs() < 300]
ids = [int(x) for x in R.targetid.unique()]
c = SparclClient()
res = c.retrieve_by_specid(specid_list=ids, include=["specid", "data_release", "survey", "program", "redshift", "wavelength", "flux", "ivar", "mask"], dataset_list=["DESI-DR1"], limit=500)
n = 0
for r in res.records:
    fn = os.path.join(OUT, "%d_%s_%s.npz" % (r.specid, r.survey, r.program))
    np.savez_compressed(fn, wavelength=np.asarray(r.wavelength), flux=np.asarray(r.flux), ivar=np.asarray(r.ivar), mask=np.asarray(r.mask), z=r.redshift); n += 1
print("spectra", n, "for", len(ids), "targetids")
