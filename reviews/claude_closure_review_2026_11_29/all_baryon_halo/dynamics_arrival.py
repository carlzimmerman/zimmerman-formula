"""Fastest cosmological infall permitted by a bounded baryon excess in the FLD1 smooth shell branch.

Run from any directory with python3 -B dynamics_arrival.py. Output is adjacent.
"""
import hashlib
import json
import math
from pathlib import Path
import platform

import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
BUDGET=HERE.parent/'rule6/diffuse_budget.json'
KD=ROOT/'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'
FLD=ROOT/'fable52_push/FLD1_fold_reach/fld1_shells.py'
COL=ROOT/'fable52_push/COL1_clock_collapse/col1_lib.py'
G=4.30091e-6  # kpc (km/s)^2 / solar mass as in COL1


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def cosmology(setting):
    oc=setting['omega_d']/setting['h']**2
    om=oc+setting['omega_b']/setting['h']**2
    h0=.1*setting['h']  # km/s/kpc
    return dict(oc=oc, om=om, ol=1-om, rho_cold_0=3*h0**2*oc/(8*math.pi*G))


def arrival(c, b_ratio, goal, zi, coordinates):
    """Return y_final-goal, or -goal/2 if y already reached goal/2."""
    om,ol,oc=c['om'],c['ol'],c['oc']
    ai=1/(1+zi)
    if coordinates=='comoving':
        def ode(n,state):
            w,p=state
            d=om+ol*math.exp(3*n)
            return (p,-(2-1.5*om/d)*p-.5*oc*b_ratio/(d*w*w))
        def radius(n,state):
            return state[0]
        interval=(math.log(ai),0.)
        initial=(1.,0.)
        method='DOP853'
    else:
        # Independent physical-radius formulation. Time H0*t and radius r/X.
        def time(a):
            return 2*math.asinh(math.sqrt(ol/om)*a**1.5)/(3*math.sqrt(ol))
        def scale(t):
            return (om/ol)**(1/3)*math.sinh(1.5*math.sqrt(ol)*t)**(2/3)
        def ode(t,state):
            r,v=state
            return (v,(ol-.5*om/scale(t)**3)*r-.5*oc*b_ratio/(r*r))
        def radius(t,state):
            return state[0]/scale(t)
        interval=(time(ai),time(1.))
        initial=(ai,ai*math.sqrt(om/ai**3+ol))
        method='RK45'
    def event(t,state):
        return radius(t,state)-goal/2
    event.terminal=True
    event.direction=-1
    sol=solve_ivp(ode,interval,initial,events=event,method=method,rtol=2e-9,atol=3e-11)
    assert sol.success
    return -goal/2 if len(sol.t_events[0]) else radius(sol.t[-1],sol.y[:,-1])-goal


def ratio_needed(c, goal, zi, coordinates):
    # Point-source control starts immediately and remains at full mass. Increasing
    # its mass moves the orbit monotonically inward up to the first arrival.
    return brentq(lambda b: arrival(c,b,goal,zi,coordinates),0.,10.,xtol=1e-10)


def test_group(group, c):
    report=[]
    diagnostics={}
    for name in ('compact_target','all_baryon_minimum_relocation'):
        rows=[]
        for row in group['rows']:
            share=(row['compact_cold_over_supply'] if name=='compact_target'
                   else min(1.,row['all_baryon_cold_over_supply']))
            q=row['available_cold_Msun']*share
            initial_x=(3*q/(4*math.pi*c['rho_cold_0']))**(1/3)
            goal=row['R3_kpc']/initial_x
            assert 0<goal<1
            btot=row['total_baryons_at_Rta_Msun']
            bcompact=row['compact_Msun']
            g_total=arrival(c,btot/q,goal,10,'comoving')
            g_ind=arrival(c,btot/q,goal,10,'physical')
            assert (g_total>0)==(g_ind>0) and abs(g_total-g_ind)<1e-6
            g_compact=arrival(c,bcompact/q,goal,10,'comoving')
            rows.append(dict(log10_compact_Msun=row['log10_compact_Msun'],Q_target_Msun=q,
                       R3_kpc=row['R3_kpc'],X_initial_comoving_kpc=initial_x,
                       goal_R3_over_X=goal, compact_cap_Msun=bcompact,turnaround_baryon_cap_Msun=btot,
                       unreachable_compact_cap=bool(g_compact>0),unreachable_entire_baryon_cap=bool(g_total>0),
                       envelope_gap_over_X=g_total, crosscheck_gap_difference=abs(g_total-g_ind)))
        anchors=[]
        for target in (6.5,8.,9.4,10.45):
            row=min(rows,key=lambda r:abs(r['log10_compact_Msun']-target))
            variants={}
            for zi in (5,10,20,30):
                lam=ratio_needed(c,row['goal_R3_over_X'],zi,'comoving')
                b=lam*row['Q_target_Msun']
                variants[zi]=dict(B_min_Msun=b, B_min_over_turnaround=b/row['turnaround_baryon_cap_Msun'],
                                  B_min_over_compact=b/row['compact_cap_Msun'])
                if zi==10:
                    lam2=ratio_needed(c,row['goal_R3_over_X'],zi,'physical')
                    assert abs(lam-lam2)<2e-8
                    variants[zi]['independent_relative_error']=abs(lam/lam2-1.)
            anchors.append(dict(log10_compact_Msun=row['log10_compact_Msun'],start_redshift=variants))
        count=sum(r['unreachable_entire_baryon_cap'] for r in rows)
        gap=min(abs(r['envelope_gap_over_X']) for r in rows)
        worst=max(r['crosscheck_gap_difference'] for r in rows)
        assert worst<gap/1000
        diagnostics[name]=dict(total=len(rows),unreachable_compact_cap=sum(r['unreachable_compact_cap'] for r in rows),
                               unreachable_entire_baryon_cap=count,lowest_absolute_envelope_gap=gap,
                               maximum_coordinate_disagreement=worst,anchors=anchors)
        report.append(dict(target=name,rows=rows))
    return dict(summary=diagnostics,cells=report)


def run():
    paths=[Path(__file__),BUDGET,KD,FLD,COL]
    hashes={str(p.relative_to(ROOT)):digest(p) for p in paths}
    budget=json.loads(BUDGET.read_text())
    history=json.loads(KD.read_text())['footings']
    groups={}
    for group in budget['groups']:
        if group['z']==0:
            foot=group['footing']
            groups[foot]=test_group(group,cosmology(history[foot]['setting']))
    assert all(digest(ROOT/key)==value for key,value in hashes.items())
    return dict(assertion_tested='Necessary arrival by a=1 of a homogeneous-start rank shell carrying the z=0 R3 cumulative charge, under the maximally attractive constant point-baryon envelope, the two native calibrations and z_i=10. The fastest envelope omits a nonnegative force in the overdense polarity branch. Additional early starts tested at four representative masses.',
                scope='FLD1 long-wavelength Newtonian mu=0, gamma=0 background-subtracted force on the regular branch; initially homogeneous and Hubble-comoving, conserved enclosing rank, nonnegative excess baryon source with a B_ex nondecreasing at fixed comoving radius; no other force, external influx, torque or impulses. The finite expanding background is the native flat dust+Lambda. Actual baryon evolution and post-fold, rank-changing dynamics are not solved.',
                output_convention='The endpoint envelope_gap_over_X is x_final/X-R3/X. Negative values are capped at -R3/(2X) when the fastest orbit already crossed that smaller threshold, safely before the point singularity. Positive gaps rule out a necessary arrival. No finite time after a=1 is tested.',
                input_hashes_before_and_after=hashes,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),footings=groups)


if __name__=='__main__':
    result=run()
    (HERE/'dynamics_arrival.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for foot, data in result['footings'].items():
        for key, summary in data['summary'].items():
            print(foot,key,summary['unreachable_entire_baryon_cap'],summary['total'])
