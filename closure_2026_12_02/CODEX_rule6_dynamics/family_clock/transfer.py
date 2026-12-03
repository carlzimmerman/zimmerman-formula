"""Test a fitted angular launch without refitting at other baryon and cold stocks."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"mixed_dbi_angular"))
from angular import DbiClock, G, run

R_FIT, ETA = 7163.851561499683, 0.8206877777696867
SCALES = (.1,.2,.25,.3,.5,1.,1.5,2.)


def evaluate(args):
    scale, cells = args
    seed = R_FIT*scale
    row = run(ETA,radius=seed,n=cells,steps=4*cells,fraction=.03)
    shot = row["records"][-1]
    clock = DbiClock("canonical",seed,4)
    apertures = {}
    for v in [shot["at10"],shot["at30"],*shot["other_apertures"]]:
        radius = v["r_kpc"]
        mb, mc = v["excess_b_Msun"], v["excess_c_Msun"]
        if mb<=0 or mc<=0:
            continue
        gb, g = G*mb/radius**2, G*(mb+mc)/radius**2
        # From g²/(a0+g)=gb, test the exact native a0 on the simulated field.
        inferred = g*(g-gb)/gb
        assert abs(g*g/(inferred+g)/gb-1)<2e-13
        law = (gb+(gb*gb+4*gb*clock.a0)**.5)/2
        assert abs(g/law/v["peculiar_g_over_law"]-1)<2e-12
        apertures[radius]=dict(r_kpc=radius,mb=mb,mc=mc,
                               g_ratio=g/law,inferred_a0_ratio=inferred/clock.a0,
                               polar_over_cold=v["polarized_Msun"]/mc,
                               cold_faces=v["cold_faces_inside"])
    matched={}
    for base in (10.,20.,30.,100.):
        hit=apertures.get(base*scale)
        if hit and row["status"]=="today" and hit["cold_faces"]>=8:
            matched[base]=hit
    return dict(size_ratio=scale,seed_kpc=seed,cells=cells,status=row["status"],
                z_end=row["z_end"],launch_peak_kms=row["launch"]["vt_peak_kms"],
                baryon_seed_solar=row["launch"]["seed_b_Msun"],
                cold_seed_solar=row["launch"]["seed_c_Msun"],
                field_residual=row["maximum_field_residual"],matched=matched,
                actual_apertures=list(apertures.values()))


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(evaluate,[(s,n) for s in SCALES for n in (384,768)]))
    assert len(rows)==16 and max(v["field_residual"] for v in rows)<2e-8
    Path(sys.argv[1]).write_text(json.dumps(rows,indent=1,allow_nan=False)+"\n")
