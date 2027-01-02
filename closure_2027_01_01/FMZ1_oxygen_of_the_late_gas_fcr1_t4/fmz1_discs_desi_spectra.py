"""FMZ1 addendum 2: DESI DR1 spectra of the discs' fibres at their speed, through NOIRLab SPARCL (anonymous). Run with a Python that has sparclclient.
Writes _external_data/fmz1/discs/desi_spectra/<targetid>_<survey>_<program>.npz."""
import os, numpy as np, pandas as pd
from sparcl.client import SparclClient
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); B = os.path.join(ROOT, "_external_data", "fmz1", "discs")
OUT = os.path.join(B, "desi_spectra"); os.makedirs(OUT, exist_ok=True)
R = pd.read_csv(os.path.join(B, "desi_near.csv")); ids = [int(x) for x in R.targetid.unique()]
c = SparclClient(); n = 0
for k in range(0, len(ids), 400):
    res = c.retrieve_by_specid(specid_list=ids[k:k + 400], include=["specid", "survey", "program", "redshift", "wavelength", "flux", "ivar", "mask"], dataset_list=["DESI-DR1"], limit=2000)
    for r in res.records:
        np.savez_compressed(os.path.join(OUT, "%d_%s_%s.npz" % (r.specid, r.survey, r.program)), wavelength=np.asarray(r.wavelength), flux=np.asarray(r.flux), ivar=np.asarray(r.ivar), mask=np.asarray(r.mask), z=r.redshift); n += 1
print("spectra", n, "for", len(ids), "targetids")
