import os, sys, math
import mpmath as mp, sympy as sp
mp.mp.dps = 320
MUT = os.environ.get("FLX_MUTATE") == "1"
bad = 0
def check(name, ok):
    global bad; bad += (not ok); print(("PASS " if ok else "FAIL ")+name)
c,G,hb,eV,pi = 2.99792458e8,6.6743e-11,1.054571817e-34,1.602176634e-19,math.pi
FOOT = {"canonical":(1.8721e-10,9.3603e-11,1.0),"alt":(2.2624e-10,1.1312e-10,0.685)}
share = 0.685

print("== (a) energy of a flux of rank p as space grows; k = space legs of the conserved form")
for p in range(5):
    out=[]
    if p<=3: out.append(("no time leg",p))
    if p>=1: out.append(("time leg",4-p))
    for n,k in out: print(f"rank {p} {n:12s} rho ~ a^-{2*k}  w = {-1+2*k/3:+.3f}  rho(z=1)/rho(0) = {4**k}")
print("constant only for k = 0: rank 4, or rank 0 (a plain number)")

print("\n== (b) one flux: linear or square")
q,m,C,x,Z = sp.symbols("q mu C x Z", positive=True)
# test vacuum eps = C + b q^2/2 + d q^4/4, and the general envelope identity
e=sp.Function("e"); Q=sp.Function("Q")
Lam=e(Q(m))-m*Q(m)
d=sp.simplify(sp.diff(Lam,m).subs(sp.Derivative(e(Q(m)),Q(m)),m).doit())
expr=sp.diff(Lam,m)
# replace e'(Q) by mu
expr=expr.replace(lambda t:isinstance(t,sp.Subs),lambda t:m)
expr=sp.simplify(expr.subs(sp.diff(e(Q(m)),m),m*sp.diff(Q(m),m)))
check("dLambda/dmu = -q for every eps(q)", sp.simplify(expr+Q(m))==0)
def lam_of(mu,C0,b=-1.0,dd=2.0):
    f=lambda q:b*q+dd*q**3-mu
    qq=mp.findroot(f,1.3); return C0+b*qq**2/2+dd*qq**4/4-mu*qq, qq
C0=mp.mpf("0.4")
mu0=mp.findroot(lambda u:lam_of(u,C0)[0],2.0); q0=lam_of(mu0,C0)[1]
r=[lam_of(mu0+h,C0)[0]/h for h in (mp.mpf("1e-6"),mp.mpf("1e-9"))]
check("off balance energy/push -> -q0 (linear), q0 = %.4f"%q0, abs(r[1]+q0)<1e-6)
mu1=mp.findroot(lambda u:lam_of(u,C0+mp.mpf("1e-8"))[0],mu0)
check("an added constant dC is absorbed by dmu = dC/q0: the same slope", abs((mu1-mu0)*q0/mp.mpf("1e-8")-1)<1e-6)
# mu fixed at mu0, q displaced: square
dq=mp.mpf("1e-6"); ep=lambda q:C0-q**2/2+2*q**4/4
sq=(ep(q0+dq)-mu0*(q0+dq))/dq**2; ec=(-1+6*q0**2)/2
check("balance kept, q displaced: energy = eps'' dq^2/2 (square, but q then swings)", abs(sq/ec-1)<1e-4)
# two conserved numbers
l1,a=sp.symbols("l1 a",real=True); tot=C+l1+Z*a**2/2
check("two fluxes: square in the push only if the first is set to -C", sp.expand(tot.subs(l1,-C)-Z*a**2/2)==0 and sp.diff(tot,l1)==1)

print("\n== (b2) sizes if the linear flux carries the push, a0 = (c M c/hbar)*(push/M^4)")
rhoDE = (1.8721e-10)**2/(c*c*G)
rho4 = rhoDE*c*c/eV*(hb*c/eV)**3      # eV^4
MPl=math.sqrt(hb*c/G)*c*c/eV
acc=lambda M: M*eV*c/hb
print(f"dark energy {rhoDE:.3e} kg/m3 = ({rho4**.25*1e3:.3f} meV)^4")
for n,(s,a0,o) in FOOT.items():
    print(f"{n}: Planck scale M gives a0 = {acc(MPl)*rho4/MPl**4:.1e} m/s2; to get a0 needs M = {(acc(1)*rho4/a0)**(1/3)/1e6:.0f} MeV, by hand")
print("kappa = a0/(c sqrt(G rho)) then goes as sqrt(rho): not one number")

print("\n== (e) H3: a0 inside a galaxy")
def D(y): return 2*y-4*math.log1p(y)+2*y/(1+y)
def solve(V,y):
    f=lambda a:2*V*a+a*D(y/a)-2*V
    lo,hi=1e-6,2.0
    for _ in range(200):
        mid=(lo+hi)/2
        lo,hi=(mid,hi) if f(mid)<0 else (lo,mid)
    return lo
Vs={"canonical":(8*pi/.25,8*pi/.456**2),"alt":(share*8*pi/.25,share*8*pi/.377**2)}
h3={}
for n,v in Vs.items():
    for lab,V in zip(("1/2","measured"),v):
        sh=[100*(solve(V,y)-1) for y in (.01,1,10,30)]
        h3[n,lab]=sh
        lo,hi=.01,100
        for _ in range(80):
            mid=(lo+hi)/2
            lo,hi=(mid,hi) if solve(V,mid)>.95 else (lo,mid)
        print(f"{n} kappa {lab} V={V:.1f}: a0 tied to the FIELD STRENGTH shifts by "+", ".join(f"{s:+.2f}%" for s in sh)+f" at 0.01,1,10,30 a0; 5% at {lo:.1f} a0")
check("tied to the field strength: more than 5% at 30 a0, every case", all(abs(s[3])>5 for s in h3.values()))
print("tied to the CONSERVED number (a0 dA): d(a0)=0, shift exactly 0")

print("\n== (c) tunnelling, 8 pi G = 1, energies in units of the step; B in units 1/(8 pi G)^2/step")
def B(ro,ri,t):
    T=t*mp.sqrt(mp.mpf(4)/3); eps=ro-ri; ro,ri,T=map(mp.mpf,(ro,ri,T)); eps=ro-ri
    g=T/(2 if MUT else 4)
    so,si=eps/(3*T)-g,eps/(3*T)+g
    R=1/mp.sqrt(ro/3+so**2)
    def F(r,s):
        if r==0: return -R**2/2     # limit of (cos^3-1)/r
        return ((s*R)**3-1)/r
    return 2*pi_**2*R**3*T+12*pi_**2*(F(ri,si)-F(ro,so))
pi_=mp.pi
Tc=mp.sqrt(mp.mpf(4)/3)
t=mp.mpf("1e-8")
check("known answer: light wall gives 27 pi^2 T^4/(2 step^3)", abs(B(mp.mpf("1e-30"),-1+mp.mpf("1e-30"),t)/(27*pi_**2*(t*Tc)**4/2)-1)<1e-6)
r0=mp.mpf("1e-12")
heavy=B(r0,r0-1,2)*r0/(24*pi_**2); light=B(r0,r0-1,mp.mpf(".5"))*r0/(24*pi_**2)
print(f"energy left -> 0: B/(whole de Sitter entropy) = {mp.nstr(heavy,6)} at T = 2 T_c, {mp.nstr(light,3)} at T_c/2")
check("known answer: stop at step = 6 pi G T^2 (T_c): just above it B diverges, just below not", abs(B(r0,r0-1,mp.mpf("1.001"))*r0/(24*pi_**2)-1)<1e-3 and B(r0,r0-1,mp.mpf(".999"))*r0<1e-3)
big=mp.mpf("1e12")
check("known answer: high up B = 2 pi^2 T/H^3", abs(B(big,big-1,1)/(2*pi_**2*Tc/(big/3)**1.5)-1)<1e-3)
S=24*pi_**2
print("last step, energy left = one step (inside: zero):")
for tt in ("0.01","0.1","0.5","1","2","10"): print(f"  T/T_c = {tt:5s} B/S_dS = {mp.nstr(B(1,0,mp.mpf(tt))/S,5)}")
print("so a positive leftover is never forbidden, only slow (B finite); forbidden only from zero or below")
sigma_c=math.sqrt(rhoDE*c*c/(6*pi*G)); H=math.sqrt(8*pi*G*rhoDE/3)
N=1/((8*pi)**2*(rho4/MPl**4))   # 1/(kappa8^2 rho)
print(f"T_c for step = dark energy: {sigma_c:.3f} kg/m2; S_dS = {mp.nstr(S*N,4)}; log10 of lifetime about {mp.nstr(B(1,0,1)*N/mp.log(10),3)}")
def bis(f,lo,hi):
    for _ in range(300):
        mid=(lo+hi)/2
        lo,hi=(mid,hi) if f(mid)>0 else (lo,mid)
    return lo
res={}
for lim in (1,560):
    # highest-lying energy at which a wall with T_c still lets it come down (log10 rho/step)
    y=bis(lambda y:B(mp.mpf(10)**y,mp.mpf(10)**y-1,1)*N-lim,mp.mpf(1),mp.mpf(130))
    tl=bis(lambda u:lim-B(1,0,mp.mpf(10)**u)*N,mp.mpf(-50),mp.mpf(0))
    res[lim]=(y,tl)
    print(f"B = {lim}: with T_c the way down stops at 10^{mp.nstr(y,4)} steps = ({float(rho4*mp.mpf(10)**y)**.25/1e9:.2e} GeV)^4; the last step is quick only if T < 10^{mp.nstr(tl,4)} T_c")
check("a wall at gravity's limit stops the flux more than 10^50 steps above balance", res[560][0]>50)
check("no overlap: a wall light enough to come down is >10^20 lighter than the stopping wall", res[560][1]<-20)
for lim in (560,):
    u=res[lim][1]
    for ro in ("1","1e6","1e20"): print(f"  that light wall: B at {ro} steps up = {mp.nstr(B(mp.mpf(ro),mp.mpf(ro)-1,mp.mpf(10)**u)*N,5)}")
sT=(sigma_c*c*c/eV*(hb*c/eV)**2)**(1/3)/1e6
print(f"T_c^(1/3) = {sT:.1f} MeV; limit for walls left by the hot universe about 1 MeV: too heavy by {sT**3:.0f}")
for M,l in ((MPl/math.sqrt(8*pi),"reduced Planck"),(1e12,"1 TeV")):
    print(f"step must be {rho4/M**4:.1e} of M^4 for M = {l}; bare constant -M^4: steps from zero flux {2*M**4/rho4:.1e}")
print(f"crunch inside a bubble with energy -(dark energy): {pi/H/3.156e16:.0f} Gyr")
for M in (1e12,1e15): print(f"  a body of {M:.0e} Msun weighs as much as such a wall of radius {math.sqrt(M*1.989e30/(4*pi*sigma_c))/3.0857e19:.0f} kpc")

print("\n== (d) kappa, all values")
K={}
for n,(s,a0,o) in FOOT.items():
    r=math.sqrt(o) if n=="alt" else 1
    K[n]=dict(wall_pull=math.sqrt(2*pi/3)*r, push_per_mass=math.sqrt(6*pi)*r, turning=math.sqrt(6*pi)/3*r, horizon=math.sqrt(8*pi/3)*r,
      sixteen=math.sqrt(2*pi/3*31/256)*r)
    print(n," ".join(f"{k}={v:.3f}" for k,v in K[n].items()))
    chk=2*pi*G*sigma_c/s
    check(f"{n}: wall pull in SI agrees ({2*pi*G*sigma_c:.3e} m/s2, {chk:.3f})", abs(chk/K[n]['wall_pull']-1)<3e-3)
win={"canonical":(.350,.562),"alt":(.289,.465)}
check("no named value lies in its window", all(not win[n][0]<=K[n][k]<=win[n][1] for n in K for k in ("wall_pull","push_per_mass","turning","horizon")))
print("holding asks T >= T_c: wall pull at least the value above; a larger step (energy left = part u of a step) only raises it by 1/sqrt(u)")
for n in K: print(f"{n}: to get 1/2 the push per mass needs T = {K[n]['push_per_mass']/.5:.1f} T_c, the wall pull T = {.5/K[n]['wall_pull']:.2f} T_c (does not stop the last step)")
print("\n%d failed"%bad); sys.exit(1 if bad else 0)
