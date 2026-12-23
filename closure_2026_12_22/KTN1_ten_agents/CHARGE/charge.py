#!/usr/bin/env python3
"""CHARGE, lane KTN1. Checks for RESULT.md. `python3 -B charge.py` ; control: `--mutate` must exit 1.
kappa = 1/2 is FITTED. Nothing here derives it. SI units."""
import sys, math
import sympy as sp
MUT='--mutate' in sys.argv
bad=[]
def check(name,ok):
    print(('PASS ' if ok else 'FAIL ')+name); 
    if not ok: bad.append(name)

print('== A. coarse energy of the pairs = form B W(P)')
x,p,K,a0=sp.symbols('x p K a0',positive=True)
# mean lean: pairs, height weight exp(-(f+qg)h/kT); free energy -nkT[x-ln(1+x)], n kT = L a0^2/K
L=sp.Rational(9,10) if MUT else sp.Integer(1)
F=-L*a0**2/K*(x-sp.log(1+x))
P=sp.simplify(-sp.diff(F,x)/a0)               # P = -dF/dg
print('P(x) =',P)
W=sp.simplify(F+P*a0*x)                        # Legendre
xp=sp.solve(sp.Eq(P,p/K),x)[0]                 # p = K P (an acceleration)
Wser=sp.series(sp.simplify(W.subs(x,xp)),p,0,4).removeO()
check('W = p^2/2K + p^3/(3 K a0) + ...', sp.simplify(Wser-(p**2/(2*K)+p**3/(3*K*a0)))==0)
mu=sp.simplify(1-K*P/(a0*x)); check('mu = x/(1+x)', sp.simplify(mu-x/(1+x))==0)

print('== B. blindness below the mean height l')
h,l,k=sp.symbols('h l k',positive=True)
c1=sp.integrate(sp.exp(-h/l)/l*sp.cos(k*h),(h,0,sp.oo)); s1=sp.integrate(sp.exp(-h/l)/l*sp.sin(k*h),(h,0,sp.oo))
var=sp.simplify(1-c1**2-s1**2)/k**2
check('response / (k=0 response) = 1/(1+k^2 l^2)', sp.simplify(var/l**2-1/(1+k**2*l**2))==0)
print('   so the energy gains (K/2) l^2 (div P)^2; form B has (K L*^2/4)(div P)^2, hence l = L*/sqrt2')

print('== C. R3 linear: metric + clock + pairs with inertia + matter source (c=1, unitary gauge)')
t=sp.symbols('t'); lam,Om,s,w,kk,rho=sp.symbols('lambda Omega s omega k rho',positive=True)
ph,B,z,pp,r=[sp.Function(n)(t) for n in ('ph','B','z','pp','r')]
D=lambda f:sp.diff(f,t)
Lag=(1/(4*K))*(-6*D(z)**2-9*lam*D(z)**2-(4+6*lam)*kk**2*D(z)*B-lam*kk**4*B**2+2*kk**2*z**2+4*kk**2*ph*z)\
    +kk**2*pp*ph-K*kk**2*(1+s)*pp**2/2+K*kk**2*D(pp)**2/(2*Om**2)-r*ph-D(r)*(-B)
def EL(f): return sp.expand(sp.diff(Lag,f)-D(sp.diff(Lag,D(f))))
eqs=[EL(f) for f in (ph,B,z,pp)]
amp=sp.symbols('A_ph A_B A_z A_p'); e=sp.exp(-sp.I*w*t)
sub={ph:amp[0]*e,B:amp[1]*e,z:amp[2]*e,pp:amp[3]*e,r:rho*e}
eq=[sp.simplify(q.subs(sub).doit()/e) for q in eqs]
sol=sp.solve(eq,amp,dict=True)[0]
gr=sp.simplify(sol[amp[2]].subs(w,0)); print('static z =',gr,'; static p =',sp.simplify(sol[amp[3]].subs(w,0)))
pr=sp.simplify(sol[amp[3]]); num,den=sp.fraction(sp.together(pr))
w2=sp.symbols('w2',positive=True); root=sp.solve(sp.expand(den).subs(w**4,w2**2).subs(w**2,w2),w2)
print('mode omega^2 =',[sp.factor(q) for q in root])
eq0=[q.subs(lam,0) for q in eq]; s0=sp.solve(eq0,amp,dict=True)[0]
print('lambda = 0: p =',sp.simplify(s0[amp[3]]),'at omega != 0')
check('lambda = 0: no extra weight can grow, whatever Omega (q/m)', sp.simplify(s0[amp[3]])==0)
approx=s/(1/Om**2+2*(1+sp.Rational(3,2)*lam)**2/(lam*kk**2))
for q in root:
    v=[float((q/approx).subs({s:sp.Rational(1,10),lam:sp.Rational(1,100),Om:o,kk:1})) for o in (sp.Rational(1,100),1,100)]
    print('   root / two-rate estimate at three Omega:',v)
check('two rates in a row (within 5 per cent)', any(all(abs(float((q/approx).subs({s:sp.Rational(1,10),lam:sp.Rational(1,100),Om:o,kk:1}))-1)<.05 for o in (sp.Rational(1,100),1,100)) for q in root))

print('== D. R2 scalar carrier: a0 = alpha^3 a_field')
al,gN,af=sp.symbols('alpha g_N a_f',positive=True)
y=sp.symbols('y',positive=True)
# first run took the negative root here (see charge_first_run.out)
ys=(al*gN+sp.sqrt(al**2*gN**2+4*af*al*gN))/(2*af); check('positive root', sp.simplify(ys**2*af-(1+ys)*al*gN)==0)
g=gN+al*af*ys
weak=sp.simplify(sp.limit(g/sp.sqrt(gN),gN,0)**2); strong=sp.simplify(sp.limit(g/gN,gN,sp.oo))
print('weak pull: g^2/g_N =',weak,'; strong pull: g/g_N =',strong)
check('a0 = alpha^3 a_field, G_strong = (1+alpha^2) G', sp.simplify(weak-al**3*af)==0 and sp.simplify(strong-1-al**2)==0)

print('== E. numbers, per footing (never pooled)')
G=6.6743e-11;c=2.99792458e8;Msun=1.98847e30;pc=3.0857e16;yr=3.15576e7;kap=.5
for name,a in (('canonical',9.3603e-11),('alt',1.1312e-10)):
    rhof=(a/(kap*c))**2/G; K4=4*math.pi*G; Pp=a*a/K4
    print(f'-- {name}: rho {rhof:.3e} kg/m3, P {Pp:.3e} Pa, P/(rho c^2) {Pp/rhof/c**2:.5f}, 1/16pi {1/16/math.pi:.5f}')
    ss=a/math.sqrt(K4*rhof)
    for lab,ll in (('Q=405 (MGE1)',None),('1 kpc',1e3*pc),('100 pc',100*pc),('L*/sqrt2, L*=25 pc',25*pc/math.sqrt(2)),('1 pc',pc)):
        Q=405. if ll is None else a/(K4*rhof*ll)
        ll=a/(K4*rhof*Q); Omg=ss/ll
        print(f'   {lab:22s} l {ll/pc:10.4g} pc  Q {Q:9.3g}  1/rate {1/Omg/yr:9.3g} yr  s/c {ss/c:.3f}  Sun-tide a0/l {a/ll:.2e} /s2')
    print(f'   l from Cassini tide a0/l < 5.2e-27: l > {a/5.2e-27/pc:.2f} pc (order of magnitude; O(1) factor not worked out)')
    print('   Q below 2/|ln N| for no negative-energy pair: neutron star(0.25) %.0f, white dwarf(2e-4) %.0f, Sun surface(2.1e-6) %.2g'%(2/.25,2/2e-4,2/2.1e-6))

print('== G. the Sun in a hot medium (pieces not captured): extra pull GM/(2 l^2), even in r')
GM=1.32712e20;AU=1.495979e11
for name,a in (('canonical',9.3603e-11),('alt',1.1312e-10)):
    lim=a/7e4; lmin=math.sqrt(GM/2/lim)
    print(f'-- {name}: planet line a0/7e4 = {lim:.2e} m/s2 (BREAKER board) needs l > {lmin/pc:.1f} pc, Q below {a/(4*math.pi*G*(a/(kap*c))**2/G*lmin):.2e}')
    for ll in (1,25/math.sqrt(2),100,1000): print(f'     l {ll:7.1f} pc: extra {GM/2/(ll*pc)**2:.1e} m/s2; focusing radius Q GM/s^2 = GM/(a0 l) = {GM/a/(ll*pc)/AU:.3g} AU')
print('== F. conserved pairs: how stiff must the medium be? eps = P/B')
def miss(eps):
    m=0
    for i in range(0,81):
        X=10**(-2+4*i/80); gn=X*X/(1+X)            # law at x = X
        lo,hi=1e-6,1e7
        f=lambda q:q*(1-(1+eps*(q-math.log1p(q)))/(1+q))-gn
        for _ in range(200):
            mid=math.sqrt(lo*hi)
            if f(mid)>0: hi=mid
            else: lo=mid
        m=max(m,abs(lo/X-1))
    return m
lo,hi=0,.5
for _ in range(40):
    mid=(lo+hi)/2
    if miss(mid)<.1: lo=mid
    else: hi=mid
emax=lo; print(f'   pull within 10 per cent for x 0.01 to 100: eps <= {emax:.4f}')
for name,kk1,ratio in (('canonical',.456,1.),('alt',.377,.685)):
    print(f'-- {name}: kappa <= {math.sqrt(4*math.pi*emax):.3f} x sqrt(h), h = (rho_m+p_m)/(footing density)')
    for lab,hh in (('h = 1',1.),('dark energy itself, 1+w = 0.093',.093*ratio),('dark energy itself, 1+w = 0.134',.134*ratio)):
        print(f'     {lab:36s} kappa <= {math.sqrt(4*math.pi*emax*hh):.3f}')
    for kv in (.5,kk1): print(f'     kappa {kv}: needs h >= {kv**2/4/math.pi/emax:.3f} = {kv**2/4/math.pi/emax*(.685 if name=="canonical" else 1)/.315:.2f} of all matter today')
print('   growth to today if that smooth part (constant density, taken from matter) does not gather:')
def D(sm):  # sm = smooth share of rho_crit, constant in time; total matter 0.315 today
    a_=1e-3;d=a_;v=a_;n=20000;h_=-math.log(a_)/n
    def rhs(N,d,v):
        A=math.exp(N);E=.315/A**3+.685;dl=-1.5*.315/A**3/E
        return v,-(2+dl)*v+1.5*max(.315/A**3-sm,0)/E*d
    N=math.log(a_)
    for _ in range(n):
        k1=rhs(N,d,v);k2=rhs(N+h_/2,d+h_/2*k1[0],v+h_/2*k1[1])
        d+=h_*k2[0];v+=h_*k2[1];N+=h_
    return d
D0=D(0)
for name,conv,kk1 in (('canonical',.685,.456),('alt',1.,.377)):
    for kv in (.5,kk1): 
        sm=kv**2/4/math.pi/emax*conv; print(f'     {name} kappa {kv}: smooth {sm:.3f} of rho_crit, growth {D(sm)/D0:.3f} of normal')
print('RESULT','FAILED: '+'; '.join(bad) if bad else 'all checks pass'); sys.exit(1 if bad else 0)
