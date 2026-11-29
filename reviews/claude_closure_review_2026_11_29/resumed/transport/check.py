"""Native growing-mode transport and a spherical dust-limit first-passage control.

Run python3 -B check.py OUTPUT.json. No other files are written.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
ARRIVAL = ROOT / "reviews/claude_closure_review_2026_11_29/all_baryon_halo/dynamics_arrival.json"
KD = ROOT / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"
G = 4.30091e-6  # kpc (km/s)^2/Msun
ZI = 10.
AMPLITUDE = .30


def cosmology(setting):
    h0 = .1*setting["h"]
    om = (setting["omega_d"]+setting["omega_b"])/setting["h"]**2
    return h0, om, 1-om, setting["omega_b"]/(setting["omega_b"]+setting["omega_d"])


def age(a, om, ol):
    if ol == 0:
        return 2*a**1.5/(3*math.sqrt(om))
    return 2*math.asinh(math.sqrt(ol/om)*a**1.5)/(3*math.sqrt(ol))


def mode(om, ol, fb, fraction, zi=49., zf=ZI):
    """Unit common seed and EdS velocity at zi. fraction = native cold self-gravity fraction."""
    def deriv(n,y):
        b, db, c, dc = y
        a = math.exp(n)
        Om = om/(om+ol*a**3)
        f = fraction(a)
        drag = 2-1.5*Om
        return [db,1.5*Om*(fb*b+(1-fb)*c)-drag*db,
                dc,1.5*Om*(fb*b+(1-fb)*f*c)-drag*dc]
    sol=solve_ivp(deriv,(-math.log1p(zi),-math.log1p(zf)),[1.,1.,1.,1.],method="DOP853",
                  rtol=3e-12,atol=3e-13)
    assert sol.success
    return sol.y[:,-1]


def turnaround_travel(turn, goal, om, ol):
    """H0 t, expanding from the common bang to goal radius <= turnaround, in units of comoving rank."""
    lam=ol*turn**3/om
    def integrand(theta):
        s2=math.sin(theta)**2
        return 2*s2/math.sqrt(1-lam*s2*(1+s2))
    u=math.asin(math.sqrt(max(0.,min(goal/turn,1.))))
    return turn**1.5/math.sqrt(om)*quad(integrand,0.,u,epsabs=3e-12,epsrel=3e-12)[0]


def dust_first_pass(goal, om, ol):
    """Exact common-bang spherical dust + Lambda orbit for inward R3 passage at a=1."""
    def arrival(turn):
        return 2*turnaround_travel(turn,turn,om,ol)-turnaround_travel(turn,goal,om,ol)
    hi=(om/(2*ol))**(1/3)*.995 if ol>0 else 2.
    turn=brentq(lambda q:arrival(q)-age(1.,om,ol),goal*(1+1e-12),hi,xtol=2e-14)
    ai=1/(1+ZI)
    y=brentq(lambda q:turnaround_travel(turn,q,om,ol)-age(ai,om,ol),1e-14,turn,xtol=2e-15)
    curvature=om/turn+ol*turn**2
    speed=math.sqrt(om/y+ol*y**2-curvature)
    h=math.sqrt(om/ai**3+ol)
    return dict(delta_i=(ai/y)**3-1,pec_over_Hr_i=speed/(h*y)-1,
                turnaround_radius_over_X=turn,turnaround_time_over_t0=turnaround_travel(turn,turn,om,ol)/age(1.,om,ol),
                initial_radius_over_X=y,initial_velocity_over_H0X=speed,
                linear_seed_per_a=3*curvature/(5*om))  # small-a series of the common-bang solution


def envelope(om,ol,fb,ratios,goals,delta,derivative,steps=640):
    """Integrate the favorable first-inward envelope in ln a for all cold ranks.

    Below one half of each target radius the force is smoothly continued by a constant
    interior denominator. While this changes late continued positions, every orbit there
    has already passed its target. Velocity remains inward in that continuation.
    """
    delta=np.broadcast_to(delta,ratios.shape); derivative=np.broadcast_to(derivative,ratios.shape)
    u=(1+delta)**(-1/3)
    vel=-u*derivative/(3*(1+delta))
    n=-math.log1p(ZI); dn=-n/steps; floor=goals/2
    def acc(n,u,v):
        Om=om/(om+ol*math.exp(3*n))
        return -(2-1.5*Om)*v-.5*(1-fb)*Om*ratios/np.maximum(u,floor)**2
    for _ in range(steps):
        a1=acc(n,u,vel)
        v2=vel+dn*a1/2; a2=acc(n+dn/2,u+dn*vel/2,v2)
        v3=vel+dn*a2/2; a3=acc(n+dn/2,u+dn*v2/2,v3)
        v4=vel+dn*a3; a4=acc(n+dn,u+dn*v3,v4)
        u=u+(dn/6)*(vel+2*v2+2*v3+v4)
        vel=vel+(dn/6)*(a1+2*a2+2*a3+a4)
        n+=dn
    return u-goals


def check_foot(foot, group, setting):
    h0,om,ol,fb=cosmology(setting)
    rows=next(item["rows"] for item in group["cells"] if item["target"]=="all_baryon_minimum_relocation")
    goals=np.array([r["goal_R3_over_X"] for r in rows])
    sizes=np.array([r["X_initial_comoving_kpc"] for r in rows])
    ratios=np.array([r["turnaround_baryon_cap_Msun"]/r["Q_target_Msun"] for r in rows])
    counts={}
    raw=envelope(om,ol,fb,ratios,goals,0.,0.)
    original=np.array([r["unreachable_entire_baryon_cap"] for r in rows])
    assert np.array_equal(raw>0,original)
    counts["zero_initial_perturbation"]=int(original.sum())
    polar=mode(om,ol,fb,lambda a:0.)
    dust=mode(om,ol,fb,lambda a:1.)
    assert max(abs(dust[0]-dust[2]),abs(dust[1]-dust[3]))<1e-12
    # True growing eigenmode of the matter-era two-component matrix in the polarized limit.
    lam=(fb+math.sqrt(fb*fb+4*fb*(1-fb)))/2
    p=(-1+math.sqrt(1+24*lam))/4
    fld={"lambda":lam,"p":p,"baryon_over_cold":lam/fb}
    modes={"common_seed_z49_polarized":polar, "common_seed_z49_dust":dust,
           "matter_growing_eigenmode_polarized":np.array([lam/fb,p*lam/fb,1.,p])}
    summary={}
    for name,y in modes.items():
        b,db,c,dc=y
        amp=AMPLITUDE/max(b,c)
        delta,deriv=amp*c,amp*dc
        val=envelope(om,ol,fb,ratios,goals,delta,deriv)
        twice=envelope(om,ol,fb,ratios,goals,delta,deriv,1280)
        assert np.array_equal(val>0,twice>0)
        summary[name]=dict(max_species_contrast_z10=AMPLITUDE,cold_contrast_z10=delta,
                           cold_logscale_derivative_z10=deriv,baryon_to_cold_z10=b/c,
                           initial_peculiar_velocity_over_Hr=-deriv/(3*(1+delta)),
                           initial_common_delta_z49=float(amp) if name.startswith("common") else None,
                           still_excluded=int((val>0).sum()),newly_allowed=int(np.sum(original&(val<=0))),
                           nearest_uncrossed_gap_over_X=float(min(val[val>0])) if any(val>0) else None)
    # At fixed growing-mode shape, solve for the minimal common adiabatic input amplitude
    # at z=49 that lets the favorable envelope pass. Stop at z=10 species contrast .3;
    # stronger seeds are outside the chosen linear diagnostic and receive no extrapolation.
    upper=AMPLITUDE/max(polar[0],polar[2])
    hi=np.full(len(rows),upper);lo=np.zeros(len(rows))
    for _ in range(29):
        mid=(lo+hi)/2
        failed=envelope(om,ol,fb,ratios,goals,mid*polar[2],mid*polar[3],320)>0
        hi=np.where(failed,hi,mid);lo=np.where(failed,mid,lo)
    native_admissible=envelope(om,ol,fb,ratios,goals,upper*polar[2],upper*polar[3])<=0
    # Test finite native coefficients at three wave conventions per conserved rank.
    diagnostics={}
    for mu in (1.,198.25,8.89e6):
        entries=[]
        for idx in (0,len(rows)//2,len(rows)-1):
            for kr in (1.,math.pi,2*math.pi):
                k=kr*1000/sizes[idx]  # comoving inverse Mpc
                y=mode(om,ol,fb,lambda a:1/(1+(k/(a*mu))**2))
                entries.append(dict(kR=kr,X_kpc=float(sizes[idx]),mu_per_Mpc=mu,k_per_Mpc=k,
                                    cold_z10_from_unit_adiabatic_z49=y[2],cold_f_z10=y[3]/y[2],baryon_over_cold_z10=y[0]/y[2]))
        diagnostics[str(mu)]=entries
    cells=[]
    for i,(row,goal) in enumerate(zip(rows,goals)):
        s=dust_first_pass(goal,om,ol)
        y,v=s["initial_radius_over_X"],s["initial_velocity_over_H0X"]
        sol=solve_ivp(lambda t,q:[q[1],-.5*om/q[0]**2+ol*q[0]],(age(1/(1+ZI),om,ol),age(1.,om,ol)),
                      [y,v],method="DOP853",rtol=1e-10,atol=1e-12)
        assert sol.success and sol.y[1,-1]<0 and abs(sol.y[0,-1]/goal-1)<3e-6
        cells.append(dict(log10_compact_Msun=row["log10_compact_Msun"],target_Q_Msun=row["Q_target_Msun"],
                          target_R3_kpc=row["R3_kpc"],X_kpc=row["X_initial_comoving_kpc"],
                          minimum_common_seed_z49_favorable_polarized=(float(hi[i]) if native_admissible[i] and original[i] else 0. if not original[i] else None),
                          dust_control=s))
    return dict(cosmology=dict(Omega_m=om,Omega_Lambda=ol,fb=fb,H0_km_s_Mpc=h0*1000),N=len(rows),
                old_excluded=counts["zero_initial_perturbation"],polarized_eigenmode=fld,first_descent=summary,finite_mu_mode_examples=diagnostics,
                dust_first_pass_ranges={key:[min(q["dust_control"][key] for q in cells),max(q["dust_control"][key] for q in cells)]
                                        for key in ("delta_i","pec_over_Hr_i","turnaround_time_over_t0","linear_seed_per_a")},cells=cells)


def main():
    checkpoints=json.loads(ARRIVAL.read_text())["footings"]
    kd=json.loads(KD.read_text())["footings"]
    # EdS common-bang collapse at a=1 has delta_L=3*(12 pi)^(2/3)/20.
    eds=dust_first_pass(1e-5,1.,0.)["linear_seed_per_a"]
    assert abs(eds-3*(12*math.pi)**(2/3)/20)<2e-6
    result=dict(assertion_tested="Linear coupled baryon/clock growing velocities; revised first-inward-envelope exclusions and dust-limit regular common-bang arrival for archived z=0 rank targets. No spectrum normalization is imposed.",
                controls=dict(EdS_collapse_linear_contrast=eds),footings={})
    for foot,group in checkpoints.items():
        result["footings"][foot]=check_foot(foot,group,kd[foot]["setting"])
    return result


if __name__=="__main__":
    Path(sys.argv[1]).write_text(json.dumps(main(),indent=2,allow_nan=False)+"\n")
