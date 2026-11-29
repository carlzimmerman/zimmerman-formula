"""Replay one aperture-limited seed through the unmodified TFD3 Cartesian kernel."""
import json
import sys
import tempfile
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import check

def main():
    base=json.loads((HERE/"base.json").read_text())["rows"]
    row=next(r for r in json.loads(check.REGISTRY.read_text()) if r["z"]==.3)
    ref=next(r for r in base if r["source"]==row["source"] and r["foot"]==row["foot"] and r["cohort"]=="inside")
    setup=json.loads((check.grow.CLA/"cla2_setup.json").read_text())
    initial=check.grow.load(row,setup)
    with tempfile.TemporaryDirectory(dir=HERE,prefix=".replay-") as tmp:
        native=check.compile_field(tmp)
        result=check.grow.evolve(native,row,initial,0,3.538,10)
    ours=np.asarray(ref["curve"]);theirs=np.asarray(result["curve"])
    np.testing.assert_allclose(ours[:,0],theirs[:,0],atol=1e-14)
    p=initial[-1]; rr=np.array([.25,.5,1])*p[6];target=p[2]*(np.hypot(.5,rr/np.sqrt(p[0]*p[2]/p[1]))-.5)
    label_diff=np.abs(ours[:,1:4]-theirs[:,1:4])*target/p[8]
    dump=dict(source=row["source"],foot=row["foot"],saved_samples=len(ours),
              max_aperture_difference=float(np.max(np.abs(ours[:,1:4]-theirs[:,1:4]))),
              max_count_difference_by_aperture=label_diff.max(axis=0).tolist(),
              ours_late_mean=ref["late_mean_over_target"],TFD3_late_mean=result["late_half_mean_R3"],
              ours_work=ours[-1,7],TFD3_work=theirs[-1,5],normalized_TFD3_energy_error=result["max_work_adjusted_relative_energy_error"])
    assert np.max(label_diff)<2.01 and abs(ref["late_mean_over_target"]-result["late_half_mean_R3"])<p[8]/p[7]
    print(json.dumps(dump,indent=2))

if __name__=="__main__":main()
