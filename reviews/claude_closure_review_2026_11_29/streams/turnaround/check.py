"""How much of a stationary interior can be occupied by orbits arriving from turnaround?"""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'occupancy'))
from check import target, xj
sys.path.insert(0,str(HERE.parent/'open_flow'))
from native_profile import Profile, nfw


def bound(R,T,gR,drop,stock,interior):
    # drop = Phi(T)-Phi(R) and is independent of the exterior beyond T.
    assert T>R>0 and gR>0 and drop>0 and stock>interior>0
    beta=R*gR/(2*drop)
    k=(T/R-1)*np.sqrt(max(0.,1-beta))
    # One annular leg has at least half k times the interior residence time.
    return dict(R_kpc=R,T_kpc=T,cold_target_R=interior,cold_stock_T=stock,
                RgR_over_twice_drop=beta,min_two_leg_annular_over_interior=k,
                min_total_over_stock_even_if_only_inbound_annulus=(1+k/2)*interior/stock,
                min_total_over_stock_both_annular_legs=(1+k)*interior/stock,
                min_interior_fraction_with_apocentre_below_T=max(0.,1-(stock/interior-1)/k) if k>0 else 0.)


def summary(rows):
    keys=['min_total_over_stock_even_if_only_inbound_annulus','min_total_over_stock_both_annular_legs',
          'min_interior_fraction_with_apocentre_below_T']
    return {k:dict(min=float(min(r[k] for r in rows)),median=float(np.median([r[k] for r in rows])),
                   max=float(max(r[k] for r in rows)),above_unity=sum(bool(r[k]>1) for r in rows),
                   positive=sum(bool(r[k]>0) for r in rows)) for k in keys}


def main():
    cells=json.loads((HERE.parent/'occupancy/result.json').read_bytes())['cells']
    rec=xj.X.rec()
    xj.install()
    sources=[]
    for c in cells:
        z,foot=c['z'],c['footing']
        rec['set_z'](z)
        args=c['cold_inside_turnaround_msun']/(1-rec['F']['FB']),z,foot
        psi,cold,_,R,T,S,acc=target(rec,*args)
        vR,vT=psi(np.array([R,T]))
        row=bound(R,T,-acc(R),vR-vT,S,cold(R))
        # Independent potential/force identity and the minimum of (r²)''/2.
        r=np.linspace(.001*R,R,240)
        q=2*(psi(r)-vT)+r*np.array([acc(x) for x in r])
        assert np.all(np.diff(q)<0)
        row.update({k:c[k] for k in ['group','seed','z','footing']})
        sources.append(row)
    grid=[]
    for z in (0.,2.2):
        rec['set_z'](z)
        for foot in xj.FOOTS:
            limit=xj.X.vstar(foot,z)
            model=xj.exact_fn(foot,z,limit,xj.COL_K[3])
            rows=[]
            for halo in rec['L']['HB']:
                if rec['F']['v_vir'](halo)>limit or rec['regime'](halo,foot)!='galaxy':
                    continue
                p=Profile(rec,z,foot,halo,model)
                g=p.gn*p.amp_b*nfw(p.R/p.rs)/p.R**2
                drop=p.phio(p.T)
                row=bound(p.R,p.T,g,drop,p.S,p.CR)
                row['log_compact_baryon_Msun']=np.log10(p.mb)
                rows.append(row)
            grid.append(dict(z=z,footing=foot,summary=summary(rows),rows=rows))
    assert len(sources)==28 and sum(len(s['rows']) for s in grid)==699
    print(json.dumps(dict(seven_patch_summary=summary(sources),seven_patch_cells=sources,native_grid=grid),
                     indent=1,allow_nan=False))


if __name__=='__main__':
    main()
