"""Coupled scalar harmonic and ordinary dust across a closed-clock turnaround."""
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

from check import F1A, HERE, KR1, ROOT, SPEED, XBAR, derivatives, test


MPC_PER_MYR = SPEED * 365.25 * 86400 * 1e6 / 3.085677581491367e19


def eos(i, r, cosm, kind):
    if kind.startswith("concave"):
        return derivatives(i,r,cosm,"concave")
    if kind.startswith("repair"):
        return derivatives(i, r, cosm, "perspective")
    if kind == "GR":
        return i, 1., 0., 0., 0., 0., 0.
    lam, mu = cosm["lambda_D"], cosm["mu"]
    x = i/(2*mu**2)
    s = math.hypot(1, x*math.sqrt(lam))
    return i+i*x/(1+s), 1+x/s, 0., 1/(2*mu**2*s**3), 0., 0., 0.


class Background:
    def __init__(self, cosm, kind, span, tolerance):
        self.cosm, self.kind = cosm, kind
        self.i0 = 149.85*cosm["I0"]
        l, i = cosm["Lambda"], self.i0
        den = 2*l+2*(1+1/XBAR)*i
        root = lambda u: u*den-2*l-2*eos(i,u*den,cosm,kind)[0]-2*i/XBAR
        self.r0 = den*brentq(root,.96,1.04,xtol=1e-15)

        def derivative(t, state):
            a, h = state
            i, r = self.i0/a**3, self.r0/a**2
            _, q, er, *_ = eos(i,r,cosm,kind)
            return [h*a, r*(1-2*er)/6-i*q/2-i/(2*XBAR)]

        self.solution = solve_ivp(derivative, [0,span], [1.,0.], method="DOP853",
                                  rtol=tolerance, atol=tolerance*1e-5, dense_output=True)
        assert self.solution.success

    def state(self, t):
        a, h = self.solution.sol(abs(t))
        if t < 0:
            h = -h
        return a, h, self.i0/a**3, self.r0/a**2

    def residual(self, t):
        _, h, i, r = self.state(t)
        e = eos(i,r,self.cosm,self.kind)[0]
        return abs(6*h**2+r-2*self.cosm["Lambda"]-2*e-2*i/XBAR)/r


class Harmonic:
    def __init__(self, bg, wavelength_kpc):
        self.bg = bg
        nominal = 2*math.pi/(wavelength_kpc/1000)
        self.ell = round(math.sqrt(1+nominal**2/(bg.r0/6))-1)
        assert self.ell >= 2

    def coeffs(self, t):
        a, h, i, r = self.bg.state(t)
        e, q, er, ai, b, _, schur = eos(i,r,self.bg.cosm,self.bg.kind)
        k2 = r/6*self.ell*(self.ell+2)
        curv = 4*k2-2*r              # delta R3 / z
        tensor = 1-2*er
        shear = tensor if self.bg.kind.endswith("_shear") else 1.
        dw = 2*(1-shear)/3 + r*shear/(3*k2)
        g = 4/dw-6
        gb = i/(2*XBAR)              # 4 pi G rho_b
        mix = tensor+2*q*b/ai
        qmass = q*q/ai+2*k2
        # R-2 Lambda+2(IQ-E). Using the homogeneous constraint avoids loss of digits.
        pot = 2*q*i+4*gb-6*h*h
        avel = np.array([[g,-h*g],[-h*g,h*h*g+qmass]])
        cross = np.array([[-18*h,4*gb/dw],[(12*gb+mix*curv)/2,-4*h*gb/dw]])
        pos = np.diag([-27*h*h+4.5*pot+tensor*(2*k2-4*r)-schur*curv**2,
                       4*gb**2/dw-2*gb*k2])
        return avel, cross, pos, (a,h,i,r,k2,curv,tensor,dw,g,gb,mix,qmass,ai,b,q)

    def initial(self, t, cold_contrast=0., growth_rate=0., total_charge=False):
        aa, cross, _, data = self.coeffs(t)
        a,h,i,_,k2,curv,tensor,dw,_,gb,_,_,ai,b,q = data
        di = cold_contrast*i
        theta = -growth_rate
        if total_charge:
            dr = (4*gb-4*h*theta+2*q*di)/tensor
            alpha = -q*(ai*di+b*dr)/(q**2+2*k2*ai)
        else:
            dr = (4*gb-4*h*theta+2*q*di+4*k2*ai*di/q)/(tensor-4*k2*b/q)
            alpha = -(ai*di+b*dr)/q
        x = np.array([dr/curv, 0.])
        vel = np.array([theta/(3-2/dw)+h*alpha, alpha])
        return np.r_[x, a**3*(aa@vel+cross@x)]

    def rhs(self, t, y):
        aa, cross, pos, data = self.coeffs(t)
        volume = data[0]**3
        x = y[:2]
        vel = np.linalg.solve(aa, y[2:]/volume-cross@x)
        return np.r_[vel, volume*(cross.T@vel+pos@x)]

    def observable(self, t, y):
        aa, cross, _, data = self.coeffs(t)
        a,h,i,_,k2,curv,tensor,dw,_,gb,mix,qmass,ai,b,q = data
        z, pi = y[:2]
        zd, alpha = np.linalg.solve(aa,y[2:]/a**3-cross@y[:2])
        theta = zd-h*alpha
        shift = -2*(theta+gb*pi)/dw
        delta_b = (12*h*theta+4*h*shift+mix*curv*z+2*qmass*alpha)/(4*gb)
        delta_i = (-q*alpha-b*curv*z)/(ai*i)
        total = delta_i-2*k2*alpha/(q*i)
        by_constraint = (12*h*theta+4*h*shift+tensor*curv*z-4*gb*delta_b)/(2*q*i)
        assert abs(total-by_constraint) < 2e-8*max(1,abs(total))
        return dict(baryon_comoving=float(delta_b+3*h*pi),
                    kinetic_clock_on_clock_leaf=float(delta_i),
                    kinetic_clock_on_baryon_proper_time=float(delta_i+3*h*pi),
                    total_clock_on_clock_leaf=float(total),
                    total_clock_on_baryon_proper_time=float(total+3*h*pi),
                    lapse=float(alpha))


def gr_growing_rate(cosm, t):
    """Proper logarithmic growth of common dust on the comparison closed-GR patch."""
    assert t < 0
    bg = Background(cosm,"GR",-t,2e-12)
    a,h,i,r = bg.state(t)
    rest = 2*bg.i0*(1+1/XBAR)
    # Factoring 1-x avoids cancellation at the closed-patch turnaround.
    def ah(x):
        return math.sqrt((1-x)*(rest/x-2*cosm["Lambda"]*(1+x))/6)
    integral = quad(lambda x: 1/ah(x)**3, 0, a, epsabs=1e-5, epsrel=2e-11)[0]
    hd = r/6-i*(1+1/XBAR)/2
    return hd/h + 1/(a*a*h*h*integral)


def evolve(cosm, kind, wavelength, start_myr, end_myr, tolerance,
           cold_contrast=0., growth_rate=0., total_charge=False):
    start, end = start_myr*MPC_PER_MYR, end_myr*MPC_PER_MYR
    bg = Background(cosm,kind,max(abs(start),abs(end)),tolerance)
    ts = np.unique([v for v in (start_myr, -100,0,1, 50,100,200,end_myr)
                    if start_myr <= v <= end_myr])
    if kind == "GR":
        # Equal initial geodesic velocities preserve the initial density offset.
        def rhs(t,y):
            _, h, i, _ = bg.state(t)
            gb, gc = i/(2*XBAR), i/2
            return [y[1], -2*h*y[1]+(gb+gc)*y[0]-gc*(1-cold_contrast)]
        sol = solve_ivp(rhs,[start,end],[1.,growth_rate],t_eval=ts*MPC_PER_MYR,method="DOP853",
                        rtol=tolerance,atol=tolerance*1e-7)
        assert sol.success
        return {str(int(t)):dict(baryon_comoving=float(y),
                                  kinetic_clock_on_baryon_proper_time=float(y-1+cold_contrast),
                                  total_clock_on_baryon_proper_time=float(y-1+cold_contrast))
                for t,y in zip(ts,sol.y[0])}

    mode = Harmonic(bg,wavelength)
    y0 = mode.initial(start,cold_contrast,growth_rate,total_charge)
    scale = np.maximum(np.abs(y0), [1e-8,1e-6,1e-6,1e-7])
    sol = solve_ivp(lambda t,w: mode.rhs(t,w*scale)/scale, [start,end], y0/scale,
                    t_eval=ts*MPC_PER_MYR,method="DOP853",rtol=tolerance,
                    atol=tolerance*1e-5,max_step=20*MPC_PER_MYR)
    assert sol.success
    sample = {str(int(t)):mode.observable(t*MPC_PER_MYR,y*scale) for t,y in zip(ts,sol.y.T)}
    assert abs(sample[str(start_myr)]["baryon_comoving"]-1) < 1e-10
    field = "total_clock_on_clock_leaf" if total_charge else "kinetic_clock_on_clock_leaf"
    assert abs(sample[str(start_myr)][field]-cold_contrast) < 1e-8
    return dict(samples=sample,ell=mode.ell, max_background_residual=max(bg.residual(t*MPC_PER_MYR) for t in ts),
                physical_wavelength_at_turnaround_kpc=1000*2*math.pi/math.sqrt(bg.r0/6*mode.ell*(mode.ell+2)))


def main(path):
    f1a,kr=(json.loads(p.read_text()) for p in (F1A,KR1))
    result={}
    controls={}
    for foot in ("canonical","alt"):
        fit=f1a[foot]["best_B2"]
        db=kr["footings"][foot]["D0"]
        unit=3*(100/SPEED)**2
        cosm=dict(I0=unit*fit["oc"],mu=db["mu"],lambda_D=db["lam"],
                  Lambda=unit*(fit["h"]**2-fit["ob"]-fit["oc"]-4.15e-5))
        rows={}
        for start,end in [(-200,200),(0,200)]:
            for wave in (117,234,468):
                for kind in ("repair","repair_shear","concave","concave_shear","D0","GR"):
                    key=f"{kind}_{wave}_{start}"
                    rows[key]=evolve(cosm,kind,wave,start,end,2e-10)
        rate=gr_growing_rate(cosm,-200*MPC_PER_MYR)
        for kind in ("repair","repair_shear","concave","concave_shear","D0","GR"):
            rows[f"{kind}_234_equal_rest"]=evolve(cosm,kind,234,-200,200,2e-10,1.,0.)
            rows[f"{kind}_234_equal_growing"]=evolve(cosm,kind,234,-200,200,2e-10,1.,rate)
            for wave in (117,234,468):
                rows[f"{kind}_{wave}_total_zero"]=evolve(cosm,kind,wave,-200,200,2e-10,0.,0.,True)
                rows[f"{kind}_{wave}_total_equal_rest"]=evolve(cosm,kind,wave,-200,200,2e-10,1.,0.,True)
                rows[f"{kind}_{wave}_total_equal_growing"]=evolve(cosm,kind,wave,-200,200,2e-10,1.,rate,True)
            rows[f"{kind}_234_total_zero_at_turn"]=evolve(cosm,kind,234,0,200,2e-10,0.,0.,True)
        rows["comparison_GR_growing_rate_per_Mpc"]=rate
        result[foot]=rows
        controls[foot]={}
        gb=149.85*cosm["I0"]/(2*XBAR)
        for kind,law in (("repair","perspective"),("repair_shear","perspective"),
                         ("concave","concave"),("concave_shear","concave"),("D0",None)):
            exact=test(cosm,law)["ordinary_Ricci_focusing_relative_GR"] if law else 1.
            after=rows[f"{kind}_234_0"]["samples"]["1"]["baryon_comoving"]
            estimate=2*(after-1)/(gb*MPC_PER_MYR**2)
            assert abs(estimate-exact) < 2e-5
            controls[foot][kind+"_Ricci"]=[exact,estimate]
            mode=Harmonic(Background(cosm,kind,MPC_PER_MYR,2e-10),234)
            _,_,_,row=mode.coeffs(0)
            _,_,i,r,k2,_,tensor,_,_,gb,_,_,ai,b,q=row
            _,_,er,_,_,cr,_=eos(i,r,cosm,kind)
            dr=4*gb/tensor
            alpha=-q*b*dr/(q*q+2*k2*ai)
            di=2*k2*alpha/q
            active=q*di-3*i*q*alpha+2*(r-2*k2)*(b*di+cr*dr)-2*k2*(1+2*er)*alpha
            exact_total=1+active/(2*gb)
            after=rows[f"{kind}_234_total_zero_at_turn"]["samples"]["1"]["baryon_comoving"]
            estimate_total=2*(after-1)/(gb*MPC_PER_MYR**2)
            assert abs(estimate_total-exact_total) < 2e-5
            controls[foot][kind+"_Ricci_total_zero"]=[exact_total,estimate_total]
    for kind in ("repair","repair_shear","concave","concave_shear","D0"):
        rerun=evolve(cosm,kind,234,-200,200,2e-12)
        ref=result["alt"][f"{kind}_234_-200"]
        error=max(abs(ref["samples"][t]["baryon_comoving"]-v["baryon_comoving"])
                  for t,v in rerun["samples"].items())
        assert error<2e-7
        controls["alt"][kind+"_tolerance_replay_max_diff"]=error
    result["controls"]=controls
    result["input_sha256"]={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest()
                            for p in (F1A,KR1,HERE/"check.py",Path(__file__).resolve())}
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for kind in ("repair","repair_shear","D0","GR"):
        row=result["canonical"][f"{kind}_234_-200"]
        print(kind,row.get("samples",row)["200"])


if __name__=="__main__":
    main(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/"run/transfer.json")
