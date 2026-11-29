"""Check the adopted slow gate and mass target for the same fixed compact mass at each epoch."""
import ast
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[3]
FRZ=ROOT/'closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_hm.py'
FW=ROOT/'closure_2026_11_14/FWN1R_blind_split_f_ceiling/fwn1r_lib.py'
CFG=ROOT/'campaign_fresh_gravity/CFG556_halo_model_matter_power/cfg556_halo_model.py'
PD=ROOT/'closure_2026_11_09/PD1_phantom_is_dust/pd1.json'
CSD=ROOT/'closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/runs'
BUD=HERE.parents[1]/'rule6/diffuse_budget.json'


def native_functions():
    ns=dict(np=np,math=math,brentq=brentq)
    def selected(p,select):
        nodes=[n for n in ast.parse(p.read_text()).body if select(n)]
        exec(compile(ast.Module(body=nodes,type_ignores=[]),str(p),'exec'),ns)
    defined=lambda names:lambda n:isinstance(n,ast.FunctionDef) and n.name in names
    selected(CFG,lambda n:isinstance(n,ast.Assign) and any(getattr(x,'id',None) in
             ['h','om_b','Om','FB','RHO_M','G','MPC','A0','A0MPC','m_nfw'] or isinstance(x,ast.Tuple) and any(getattr(y,'id',None)=='om_b' for y in x.elts) for x in n.targets))
    selected(FRZ,defined({'Omz','dta_of','halo_basics_z','phantom','v_vir','M_L'}))
    selected(FW,lambda n:isinstance(n,ast.Assign) and any(getattr(x,'id',None) in {'A0','MPC','H0_SI','XS','OL'} for x in n.targets))
    selected(FW,defined({'vstar'}))
    return ns


def halo(ns, shares, foot, mb, z):
    h=ns['h'];fb=ns['FB']
    X=shares[foot][int(z>=1)]
    desired=mb*h*X/(1-fb)
    ns['S']=dict(z=z)
    conc=lambda m:10.14*(m/2e12)**-.081*(1+z)**-1.01
    def hb(m):return ns['halo_basics_z'](m,conc,ns['dta_of'](z),ns['Omz'](z))
    mass=brentq(lambda m:hb(m)['Mta']/desired-1,desired*.02,desired)
    base=hb(mass);vv=ns['v_vir'](base);vstar=ns['vstar'](foot,z)
    assert vv<{'canonical':265.8,'alt':288.1}[foot]
    return base,vv,vstar


def target(ns, foot, mb, z, R, base):
    h=ns['h'];fb=ns['FB']; com=R*.001*(1+z)*h
    ta=base['rta']; assert com<ta
    cap=(1-fb)*base['Mta']/h
    def ph(B,rr):return ns['phantom'](B*h,rr,ns['A0MPC'][foot]/(1+z)**2)/h
    raw=ph(mb,com); rem=max(0.,cap-ph(mb,ta))
    compact=min(raw,cap)+rem*com/ta
    bary=mb+(fb*base['Mta']/h-mb)*ns['M_L'](base,com)/base['Mta']
    all_new=min(cap,ph(bary,com))
    return dict(compact=compact,all_baryon=all_new,all_baryon_uncapped=ph(bary,com),remaining_linear_share=rem/cap,
                cap=cap,R_over_Rta=com/ta)


def main():
    ns=native_functions(); shares={f:[float(np.median([r['share_over_Mb'] for r in v['share_tables'][k]])) for k in ('z0.0','z1.0')]
                                 for f,v in json.loads(PD.read_text()).items() if f in ('canonical','alt')}
    groups=json.loads(BUD.read_text())['groups']; out={}
    for foot in ('canonical','alt'):
        for lm,suffix in [(10.,''),(10.45,''),(10.45,'_A11.3')]:
            mb=10**lm
            fi=CSD/f'csd1_{foot}_M{lm:g}_N2400{suffix}.json'
            data=json.loads(fi.read_text());cs=data['series_cols']; series=np.array(data['series']);rows=[]
            zcrit=brentq(lambda z:(lambda v:v[1]-v[2])(halo(ns,shares,foot,mb,z)),1.01,4.4)
            for cc in series[series[:,cs.index('z')]<=4.4]:
                row=dict(zip(cs,cc));z=max(0.,row['z']);R=row['R_3_kpc']
                base,vv,vs=halo(ns,shares,foot,mb,z)
                tar=target(ns,foot,mb,z,R,base)
                q=row['D_k3']*row['Claw_k3']
                rows.append(dict(z=z,age_since_start=row['t_since_start_gyr'],slow=bool(vv<=vs),R_kpc=R,ratio_soft=row['D_k3'],
                                 q=q,ratio_compact=q/tar['compact'],ratio_all=q/tar['all_baryon'],R_over_Rta=tar['R_over_Rta'],
                                 share=tar['compact']/tar['cap'],linear_share=tar['remaining_linear_share']))
            slow=[r for r in rows if r['slow']]
            assert all(r['ratio_compact']<=r['ratio_soft']*(1+1e-5) and r['ratio_all']<=r['ratio_soft']*(1+1e-5) for r in rows)
            # Reconstruct the geometry at actual stored neighboring halo masses before interpreting the continuous inversion.
            errs=[]
            for g in groups:
                if g['footing']!=foot or not g['rows'][0]['log10_compact_Msun']<=lm<=g['rows'][-1]['log10_compact_Msun']:continue
                w=min(g['rows'],key=lambda s:abs(s['log10_compact_Msun']-lm)); bb=10**w['log10_compact_Msun'];z=g['z']
                hb,vv,vs=halo(ns,shares,foot,bb,z);a=target(ns,foot,bb,z,w['R3_kpc'],hb)
                errs+=[abs(a['cap']/w['available_cold_Msun']-1),abs(a['compact']/(w['available_cold_Msun']*w['compact_cold_over_supply'])-1),
                       abs(a['all_baryon_uncapped']/(w['available_cold_Msun']*w['all_baryon_cold_over_supply'])-1),
                       abs(a['R_over_Rta']/(w['R3_kpc']/w['Rta_kpc'])-1)]
            assert max(errs)<1e-8,max(errs)
            def span(k,v=slow):return [min(r[k] for r in v),max(r[k] for r in v)]
            out[f'{foot}_M{lm:g}{suffix}']=dict(z_slow_below=zcrit,first_slow_sample_z=slow[0]['z'],N_slow=len(slow),N_all=len(rows),
                duration_sampled_slow_Gyr=slow[-1]['age_since_start']-slow[0]['age_since_start'],ratio_soft_all=span('ratio_soft',rows),
                ratio_compact_slow=span('ratio_compact'),ratio_allbaryon_slow=span('ratio_all'),R_over_Rta_slow=span('R_over_Rta'),max_native_validation_error=max(errs),
                max_residual_share=span('linear_share')[1],max_target_share=span('share')[1],times_meeting=int(sum(r['ratio_compact']>=1 for r in slow)),
                z0=rows[-1],rows=rows[::10])
    return out


if __name__=='__main__':Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+'\n')
