"""Hydrostatic isotropic gas on the XJ1 rotation target, with free outer pressure."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from check import C, TFD, nfw, xj

NODES, WEIGHTS = np.polynomial.legendre.leggauss(16)
GAUSS = tuple((float(x),float(w)) for x,w in zip(NODES,WEIGHTS))


def quadrature(func,left,right):
    center = (right+left)/2
    half = (right-left)/2
    return half*math.fsum(w*func(center+half*x) for x,w in GAUSS)


def gap_at_outer(q,w0,dw0,b0,w1,b1,gas_range, T, l, u, lam):
    """q carries inner P(eta), lower-to-upper propagation integral and the factor T."""
    A = (1+2*w0)*(1+w0)+dw0
    assert A>0
    Pl, source = q
    inner = ((1+w0)*b0/2+(5+w0)*Pl/2-2*lam*l*l-3*w0-2*w0**2-dw0)/A
    outer = (gas_range*b1-lam*u*u-2*w1)/(1+2*w1)
    return math.exp(T)*inner+math.expm1(T)-source-outer


def test(fields,work,l,u,lam):
    """fields yields w, dot w, b; work(x) = 2 integral from x to U of w dln r."""
    L,U = math.log(l),math.log(u)
    w0,dw0,b0 = fields(L)
    w1,_,b1 = fields(U)
    T = work(L)
    def gas(x,eta):
        tx = work(x)
        def inhom(s):
            w,_,b = fields(s)
            return math.exp(2*(x-s)+(tx-work(s))/2)*b*w
        return eta*b1*math.exp(2*(x-U)+tx/2)+quadrature(inhom,x,U)

    # Direct ODE, from the saturated outer mass bound inward, with two
    # independent affine coefficients. Use D=f-1 to resolve weak fields.
    # Pd,Dd are derivatives with respect to the scalar eta.
    def rhs(x,y):
        P,D,Pd,Dd=y
        w,_,b = fields(x)
        return [(2-w)*P-b*w,2*w*(1+D)-b-P,(2-w)*Pd,2*w*Dd-Pd]
    initial=[0.,-(2*w1+lam*u*u)/(1+2*w1),b1,b1/(1+2*w1)]
    sol=solve_ivp(rhs,(U,L),initial,method="DOP853",atol=2e-20,rtol=3e-13,max_step=.09)
    assert sol.success
    P,D,Pd,Dd=sol.y[:,-1]
    results=[]
    for eta in (0.,1.):
        Pl=gas(L,eta)
        src=quadrature(lambda x: math.exp(work(x))*(fields(x)[2]+gas(x,eta)),L,U)
        gap=gap_at_outer((Pl,src),w0,dw0,b0,w1,b1,eta,T,l,u,lam)
        A=(1+2*w0)*(1+w0)+dw0
        min_D=((1+w0)*b0/2+(5+w0)*(P+eta*Pd)/2-2*lam*l*l-3*w0-2*w0*w0-dw0)/A
        direct_gap=math.exp(T)*(min_D-D-eta*Dd)
        tol=3e-10*max(abs(w0),abs(b1)) + 1e-20
        assert abs(Pl-P-eta*Pd)<tol and abs(direct_gap-gap)<tol
        results.append((gap,abs(direct_gap-gap)))
    return results


def analytic():
    # Hydrostatic Einstein equations for constant w and b_g. This check
    # supplies both signs of the pressure forcing and exact boundary values.
    w,b,l,u,lam=.013,.026,1.,2.3,.0003
    fields=lambda x:(w,0,b)
    work=lambda x:2*w*(math.log(u)-x)
    T=work(math.log(l)); L=math.log(u/l)
    measured=test(fields,work,l,u,lam)
    gaps=[]
    for i,eta in enumerate((0.,1.)):
        pp=b*w/(2-w)
        pl=pp+(eta*b-pp)*math.exp(-(2-w)*L)
        source=(b+pp)*math.expm1(T)/(2*w)
        source+=(eta*b-pp)*(-math.expm1(-(2-3*w)*L))/(2-3*w)
        g=gap_at_outer((pl,source),w,0,b,w,b,eta,T,l,u,lam)
        assert abs(g-measured[i][0])<1e-14
        gaps.append(g)
    assert gaps[0]>0 and gaps[1]<0
    return gaps


def inspect(halo,foot,z,Z,row):
    F=Z["F"]; h=F["h"]; units=1000/((1+z)*h)
    mb=Z["Mb_fold"](halo,foot)/h; G=F["G"]*1000; a0=F["A0MPC"][foot]/1000
    rm=math.sqrt(G*mb/a0); R=row["R3_kpc"]; l=.35*R; u=.90*R
    rs=halo["rs"]*units; rt=halo["rta"]*units
    amp=(F["FB"]*halo["Mta"]/h-mb)/nfw(rt/rs)
    def fields(x):
        r=math.exp(x); y=r/rm; hh=math.hypot(.5,y)
        w=G*(mb*(.5+hh)+amp*nfw(r/rs))/(C**2*r)
        b=2*G*amp*r/(C**2*(r+rs)**2)
        return w,b/2+G*mb*y/(C**2*rm*hh)-w,b
    def primitive(x):
        return math.asinh(2*x)-(.5+math.hypot(.5,x))/x
    def work(x):
        r=math.exp(x)
        comp=a0*rm*(primitive(u/rm)-primitive(r/rm))
        diff=G*amp*(math.log1p(r/rs)/r-math.log1p(u/rs)/u)
        return 2*(comp+diff)/C**2
    # The true ordinary NFW e_b has slope -1-2*r/(r+rs). At p=e_b the
    # derivative of p/e_b outwards is that slope magnitude minus 2*w.
    # Bound w globally by the largest cumulative target divided by l. This
    # ensures eta<=1 implies p/e_b<=1 inwards, and p/e_b>=0 by its integral.
    w1=fields(math.log(u))[0]
    assert 2*w1*u/l<1
    lam=3*(.1*h/C)**2*(1-F["Om"])
    out={}
    for name,coef in (("zero",0.),("native",lam)):
        values=test(fields,work,l,u,coef)
        g0,g1=(v[0]*C**2 for v in values)
        dg=g1-g0
        root=-g0/dg if dg!=0 else None
        out[name]=dict(gap_eta0=g0,gap_eta1e4=g0+1e-4*dg,gap_eta1=g1,
                       formal_root_eta=root,dgap_deta=dg,
                       integrator_disagreement=max(k[1] for k in values)*C**2)
    return dict(logMb=row["logMb"],R3_kpc=R,**out)


def main():
    data=json.loads(TFD.read_text())["static"]
    control=analytic()
    xj.install(); Z=xj.X.rec()
    groups={}
    for z in (0,2.2,3,4.4):
        Z["set_z"](z)
        for foot in xj.FOOTS:
            key=f"{foot}_z{z:g}"
            by_mass={round(r["logMb"],9):r for r in data[key]["uncapped_cells"]}
            rows=[]
            for halo in Z["L"]["HB"]:
                if Z["F"]["v_vir"](halo)>xj.X.vstar(foot,z) or Z["regime"](halo,foot)!="galaxy":
                    continue
                lm=math.log10(Z["Mb_fold"](halo,foot)/Z["F"]["h"])
                row=by_mass.get(round(lm,9))
                if row is not None:
                    rows.append(inspect(halo,foot,z,Z,row))
            assert len(rows)==len(by_mass)
            groups[key]=rows
            for name in ("zero","native"):
                out=[r[name] for r in rows]
                roots=[r["formal_root_eta"] for r in out if r["dgap_deta"]<0]
                print(key,name,len(rows),"excluded",
                      [sum(r[col]>0 for r in out) for col in ("gap_eta0","gap_eta1e4","gap_eta1")],
                      "eta0 min",min(r["gap_eta0"] for r in out),
                      "hot min",min(r["gap_eta1e4"] for r in out),
                      "threshold min/max",min(roots),max(roots),"negative slopes",len(roots),
                      "ODE disagreement",max(r["integrator_disagreement"] for r in out))
    assert sum(map(len,groups.values()))==1173
    Path(sys.argv[1]).write_text(json.dumps(dict(analytic_gaps=control,groups=groups),indent=1,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
