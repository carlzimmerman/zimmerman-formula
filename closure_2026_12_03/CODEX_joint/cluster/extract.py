"""Extract KT slope response coefficients and baryonic masses from X30 via RTG13."""
import os
from pathlib import Path
import json
import tempfile
import numpy as np

here = Path(__file__).resolve().parent
rtg = here.parents[1] / "RTG13_red_team_cluster_shear"
src = (rtg/"rtg13_grade.py").read_text().split("CJ = os.path.join")[0]
src = src.replace("REPO = os.path.dirname(os.path.dirname(HERE))",
                  "REPO = str(here.parents[2])")
exec(compile(src, str(rtg/"rtg13_grade.py"), "exec"))

# Capture the linear operator for slopes before the RTG13 worker exits.
capture = '''
for foot0 in FEET:
    for hk0 in HK:
        C0 = bsum(DC_[(foot0,hk0)])[I]
        op = np.zeros((2,N))
        for j in (1,2):
            inv = np.linalg.inv(X1m.T @ (C0[:,j,None]*X1m))
            op[j-1,I] = (inv @ X1m.T)[1]
        mass0, total0 = [], []
        for ii in ALLI:
            cl0 = NX['CL'][int(ii)]
            qd = (float(NX['DM'](cl0['z'], NX['HV'][hk0]))/(1+cl0['z']))/NX['DA_lcdm'](cl0['z'])
            mass0.append(cl0['Mgas500']*qd**2.5*10**.005*(1+FSTAR))
            total0.append(prep(int(ii), foot0,hk0)['Mb'][-1]/MSUNE)
        np.savez(os.path.join(os.environ["TRANSFER_EXPORT"], foot0+'_'+hk0),
                 op=op, mass=mass0, total=total0, denom=bsum(DC_[(foot0,hk0)]))
'''

if __name__ == "__main__":
    output = {}
    for fs in ("0.034","0.0615"):
        with tempfile.TemporaryDirectory(dir=here) as td:
            os.environ["TRANSFER_EXPORT"] = td
            hook = "DC_ = NX[\"DC\"]"
            gas = gasfile("BASE") + f"sub({hook!r}, {(hook + capture)!r})\n"
            run_data = run(fs, "fs", gas, SH)
            saved = json.loads((rtg/"cache_jobs"/f"BASE_{fs}.json").read_text())
            for foot in FEET2:
                for hk, rows in cellsf(run_data, foot).items():
                    for k,v in rows.items():
                        for key,value in v.items():
                            assert abs(value - saved["cells"][foot][hk][k][key]) < 1e-9
                    a = np.load(Path(td)/(foot+"_"+hk+".npz"))
                    for name in a.files:
                        output["/".join((fs,foot,hk,name))] = a[name]
    with open(sys.argv[1], "xb") as stream:
        np.savez_compressed(stream, **output)
