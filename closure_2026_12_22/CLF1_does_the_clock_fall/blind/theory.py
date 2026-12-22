"""Symbolic checks of the free-fall symmetry of the weak-field clock system, and sizes."""
import sympy as S, numpy as np
x,y,z,t=X=S.symbols('x y z t',real=True); r=[x,y,z]
s=S.Function('s')(*X); p=S.Function('p')(*X); A=[S.Function(n)(t) for n in 'abc']; f=S.Function('f')(t)
G=lambda u:[S.diff(u,i) for i in r]; dot=lambda a,b:sum(i*j for i,j in zip(a,b)); dt=lambda u:S.diff(u,t)
Xi=lambda p,s:p-dt(s)+dot(G(s),G(s))/2
for sgn in(-1,1):
    v=[sgn*i for i in G(s)]; D=[dt(v[i])+dot(v,G(v[i])) for i in range(3)]
    print('v = %+d grad sigma: Dv/Dt + grad phi - grad Xi = 0 ?'%sgn,all(S.simplify(D[i]+S.diff(p,r[i])-S.diff(Xi(p,s),r[i]))==0 for i in range(3)))
# move to x = x' + A(t): sigma'(x',t)=sigma(x'+A,t)+Adot.x'+f ; phi'=phi+Addot.x'+fdot-Adot^2/2.
sf=S.sin(x*t)*S.exp(y)+x**2*z*t+z**3*y*t**2; pf=S.cos(x+2*y*t)*z+x*y*z*t   # generic explicit fields
sh=lambda u:u.subs({x:x+A[0],y:y+A[1],z:z+A[2]},simultaneous=True); Ad=[dt(i) for i in A]
s2=sh(sf)+dot(Ad,r)+f; p2=sh(pf)+dot([dt(i) for i in Ad],r)+dt(f)-dot(Ad,Ad)/2
print("Xi'(x',t) - Xi(x'+A,t) =",S.simplify(S.expand(Xi(p2,s2)-sh(Xi(pf,sf)))))
print("lap phi' - lap phi =",S.simplify(S.expand(sum(S.diff(p2,i,2) for i in r)-sh(sum(S.diff(pf,i,2) for i in r)))))
print("v_tau' - (v_tau - Adot) =",[S.simplify(-S.diff(s2,r[i])+sh(S.diff(sf,r[i]))+Ad[i]) for i in range(3)])
# clock charge: rho_tau grad Xi is a pure divergence for any J (Y=|grad Xi|^2) and any mu_K
Q=x**2*y+S.sin(z)*x+z*y**2; m=S.symbols('mu_K'); J=S.Function('J'); Yv=S.expand(dot(G(Q),G(Q))); w=S.symbols('w')
J=lambda Y:Y**2+3*Y+S.exp(Y/7); JY=S.diff(J(w),w).subs(w,Yv)
src=-(sum(S.diff(JY*S.diff(Q,i),i) for i in r)+m**2*Q)
for i in r:
    T=sum(S.diff(-JY*S.diff(Q,i)*S.diff(Q,j),j) for j in r)+S.diff(J(Yv)/2-m**2*Q**2/2,i)
    val=(src*S.diff(Q,i)-T).subs({x:.3,y:-.7,z:.4,m:1.3}); print('force = div(stress), residual',S.N(val,3))
# family algebra
g,L=S.symbols('g L',positive=True); F=g**2/(1+g); mu=g/(1+g); Y=(1-L)*g+L*F
print('round law: m*Y - g^2/(1+g) =',S.simplify(mu/(1-L+L*mu)*Y-F)); print('dF/dY =',S.factor(S.simplify(S.diff(F,g)/S.diff(Y,g))),'  dY/dg at g->0:',S.limit(S.diff(Y,g),g,0))
# sizes
Gk=4.30091e-6; V=150.; Rs=70.; Rd=3.5; kms2=3.0856776e19/1e6; Gyr=.9778
print('\nSizes: V 150 km/s, R_d 3.5, clock stands to 70 kpc, neighbour the same, its mass ending at 70 kpc')
for a0,n in((9.3603e-11,'canonical'),(1.1312e-10,'alt')):
    Mb=V**4/(Gk*a0*kms2); Mt=V**2*Rs/Gk; print(n,'M_b %.3g M_dyn(70) %.3g charge share of the pull %.3f ; g_int(R_d) %.3f a0, g_int(70) %.4f a0'%(Mb,Mt,1-Mb/Mt,V**2/Rd/(a0*kms2),V**2/Rs/(a0*kms2)))
R=5*Rd; a0=9.3603e-11*kms2; Mt=V**2*Rs; sh0=1-V**4/a0/Mt
print('d  | pull/a0(can) | pull/own pull at 17.5, 70 | tide/own at 17.5, 70 | uneven same-way push/pull at 7, 17.5 | clock slip km/s in min(10 Gyr, free fall), time | (Omega Rs/V)^2')
for d in(100.,200.,500.,1000.):
    gx=Mt/d**2; td=lambda r:2*Mt/d**3*r; tff=min(10.,np.pi/2*np.sqrt(d**3/(2*2*Mt))*Gyr)
    print('%5d %.5f | %.4f %.4f | %.5f %.4f | %.4f %.4f | %.1f km/s %.1f Gyr | %.4f'%(d,gx/a0,gx/(V**2/R),gx/(V**2/Rs),td(R)/(V**2/R),td(Rs)/(V**2/Rs),1.5*(7/d)**2,1.5*(R/d)**2,td(Rs)*tff/Gyr,tff,2*Rs**3/d**3))
print('share s of the pull the clock resists when the neighbour carries clock charge: (M_tau/M)(1+mu d)exp(-mu d); s*pull/a0; time for the far clock to slip 70 kpc')
for mk in(0,.1,10.,1e9):
    o=[]
    for d in(100.,200.,500.,1000.):
        k=mk*d/1000; s_=sh0*(1+k)*np.exp(-k); gg=s_*Mt/d**2; o.append('%d: %.2g, %.2g a0, %.2g Gyr'%(d,s_,gg/a0,np.sqrt(2*Rs/gg)*Gyr if gg>1e-30 else np.inf))
    print('mu_K %g /Mpc '%mk,' | '.join(o))
print('relative speed w of galaxy and far clock: edge term w^2/V^2 :',{w:round((w/V)**2,3) for w in(5,20,50,100,200)},' crossing 70 kpc in Gyr',{w:round(Rs/w*Gyr,2) for w in(5,20,50,100,200)})
print('expansion: H r at 70 kpc %.1f km/s, 0.5 H^2 r / own pull %.1e ; (V/c)^2 %.1e'%(.07*Rs,.5*.07**2*Rs/(V**2/Rs),(V/2.998e5)**2))
