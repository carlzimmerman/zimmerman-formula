"""NWT16R, after opening the lane: checks behind REVIEW.md. Inputs from the lane's own script (canonical omega_b; alt differs by 1e-3)."""
import numpy as np
from scipy.optimize import brentq
c=299792458.;Mpc=3.0856775814913673e22;H0=67.4e3/Mpc;h=.674;T0=2.3482e-4
OR=4.184e-5/h**2
def go(ft,wb,R):
    ob=wb/h**2
    x0=lambda mu:2*mu**2/(3*(H0/c*Mpc)**2*ob)
    print(f"==== {ft}")
    # radiation with g*(T): rho_r/rho_c0 = Ogam*(g/2)(T/T0)^4 ; scale factor from entropy
    Og=2.4728e-5/h**2
    def z(T,gs): return T/T0*(gs/3.909)**(1/3)
    def ymax(T,g,mu,fr=1.): # largest |start| whose stiff energy is fr of radiation
        rr=Og*g/2*(T/T0)**4; return np.sqrt(2*x0(mu)*fr*rr/ob)/z(T,g)**3
    for mu in (8.887e6,1.17e5):
        print(f" mu_K {mu:.3g}: largest start with clock energy <= radiation, in baryons")
        for nm,T,g in(("131.7 GeV",131.7e9,106.75),("1 GeV",1e9,70.),("30 MeV",3e7,10.75),("5 MeV",5e6,10.75),("1 MeV",1e6,10.75)):
            y=ymax(T,g,mu); print(f"   {nm:9s} {y:.2e}  as |dR/R| {y/R:.1e}")
    T,g,mu=131.7e9,106.75,8.887e6
    y=1e3; r=(y/ymax(T,g,mu))**2
    print(f" start of 1000 baryons at 131.7 GeV: clock energy / radiation {r:.1e}; turned to heat it raises T by {(1+r)**.25:.2e} to {131.7*(1+r)**.25:.1e} GeV: sphalerons act again")
    y=R; r=(y/ymax(T,g,mu))**2; print(f" start of {R} baryons: energy ratio {r:.1e}, T factor {(1+r)**.25:.1f}")
    frad=lambda zz,y:y*ob/(OR*(1+zz))
    take=lambda zz,mu,y=R:frad(zz,y)*(1+y*(1+zz)**3/x0(mu)/2)
    done=2e6*np.exp(.2*np.arctanh(.98))
    print(f" ramp centre so that 99% is done before z 2e6 (width 0.2): {done:.2e}")
    for lab,zz,line in (("centre at 2e6 (as used)",2e6,.01),("99% done by 2e6",done,.01),("late-formation limit 5.5e6 from memory",5.5e6,.067)):
        print(f"   smallest mu_K, {lab}, line {line}: {brentq(lambda l:take(zz,np.exp(l))-line,np.log(1e2),np.log(1e9)) and np.exp(brentq(lambda l:take(zz,np.exp(l))-line,np.log(1e2),np.log(1e9))):.3g}")
    m=2.512e4; up=brentq(lambda l:take(np.exp(l),m)-.067,np.log(3e5),np.log(1e8))
    print(f" mu_K 2.512e4 with P4 dropped (reversible ramp): window z 1.6e5 to {np.exp(up):.2e} (clock energy 0.067)")
    zd=(100*x0(8.887e6)/R)**(1/3); print(f" drag end: 1% remainder z {zd:.2e}, where |dlnR/dln z_d| = 0.03 and |dlnR/dln mu_K| = 0.02; both under 0.01 above z {zd*3**(1/3):.2e}")
    ru=brentq(lambda l:take(done,8.887e6,np.exp(l))-.01,0,10); print(f" ratios that pass P1 to P6 with the same action: 0 < R <= {np.exp(ru):.0f} (upper end set by P4 alone)")
    print(f" Z2 hits R at mu_K = {198*(R/ (OR/ob/np.sqrt(np.sqrt(OR)*H0/(c*198/Mpc))))**2:.1f} per Mpc")
    span=np.log(3798/3.58e-34)
    for nn in (10,11,90): print(f" chance, {nn} tries: {1-np.exp(-nn*.024/span):.2%} over the span, {1-np.exp(-nn*.024/np.log(100)):.1%} over two decades")
    print(" switch re-fired by hot matter today: |eps(T)-eps(0)| for the lane's own ramp shape (width 0.2)")
    for zr in (done,1e7,1.64e8):
        Tr=zr*T0/1e3
        s=lambda T:.5*(1+np.tanh(np.log(T/Tr)/.2))*R*937.2
        print(f"   ramp z {zr:.2e} ({Tr:.3g} keV): Sun centre 1.35 keV {s(1.35):.2e} MeV; 15 keV {s(15):.2e}; white dwarf burning 500 keV {s(500):.2e}; supernova core 3e4 keV {s(3e4):.2e} MeV per baryon")
    print("   compare: gravity, Sun centre to surface about 3-4e-3 MeV per baryon; neutron star about 150 MeV")
go("canonical (9.3603e-11)",.02236,5.410); go("alt (1.1312e-10)",.02234,5.412)
print("==== slices' expansion as the switch: |K/3| near a mass moving at 370 km/s in slices at rest in the CMB frame, v g/c^2, against H at the ramp")
for nm,g in(("Sun",274.),("white dwarf",3e6),("neutron star",1.5e12)): print(f"   {nm}: {3.7e5*g/c**2:.1e} per s")
for zr in(3.17e6,1e7,1.64e8): print(f"   H at z {zr:.2e}: {H0*np.sqrt(OR)*zr**2:.1e} per s")
