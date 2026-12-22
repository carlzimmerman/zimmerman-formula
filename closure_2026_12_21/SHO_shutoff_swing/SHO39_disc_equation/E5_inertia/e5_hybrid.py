"""E5 tasks 3 and 4: numbers for the Sun's reflex, equal fall, the vertical pull near the Sun and the outer gas layer of the Milky Way. Record values are quoted, not recomputed (RKZ3, DR4LIT6, ARA4). Footings separate."""
import numpy as np
from e5_mi import act94,TH,mu,F94
G=4.30091e-6; KMS2=1e6/3.0856775814913673e19; A0={"canonical":9.3603e-11,"alt":1.1312e-10}
print("== vertical pull at the Sun, K(1.1 kpc)/(2 pi G) read through Newton's law, Msun/pc^2. Newton on the baryons 40.4 to 53.2 (RKZ3, nine censuses)")
V,R,s=236.8,8.2,None; Om=V/R; ac=V*V/R
for f,a in A0.items():
    a0=a/KMS2; x=ac/a0
    for lab,KN in (("low census",40.37),("middle",46.62),("high census",53.17)):
        kz=2*np.pi*G*KN*1e6; nz2=kz/1.1; zr=1.1/np.sqrt(2); o=[]          # star that reaches 1.1 kpc, rms height 1.1/sqrt2
        M=mu(x)
        for _ in range(200): az=nz2/M*zr; M=.5*M+.5*mu(np.hypot(x,az/a0))
        o.append(("instant total pull",1/M))
        for t in TH:
            M=mu(x)
            for _ in range(200): wz=np.sqrt(nz2/M); M=.5*M+.5*mu(x*TH[t](Om/wz)+wz*wz*zr/a0)
            o.append(("2022 "+t,1/M))
        M=mu(x)
        for _ in range(100): wz2=nz2/M; M=.5*M+.5*act94([np.array([V*V/a0]),np.array([wz2*zr**2/a0])],[Om**2/a0,wz2/a0])[1][0]
        o.append(("1994 action",1/M)); print(f"{f:9s} a_circ/a0 {x:.2f} {lab:11s} {KN:5.1f} -> "+", ".join(f"{n} {KN*b:.1f} (x{b:.2f})" for n,b in o))
print("record: measured 66.4 +- 2.2 (RKZ3's P), 66.0 +- 4.5 (Khoperskov et al., DR4, in DR4LIT6); the action's exact field 71.2 to 81.3 canonical, 75.5 to 85.4 alt (RKZ3), 91.3 / 94.3 in DR4LIT6; round reading RM-v 50.6 to 65.1 / 51.7 to 66.5")
print("needed factor on Newton: 66.4/53.2 =",round(66.4/53.17,2),"to 66.4/40.4 =",round(66.4/40.37,2),"; from the radial profile (RKZ4, Bovy & Rix rows) 1.43 to 1.80")
print("== the Sun's reflex. With x/(1+x) the extra pull tends to a0 at any strong pull")
yr=3.15576e7
for f,a in A0.items():
    y=2.1e-7/a; ex=(.5+np.sqrt(.25+1/y)-1)*y*a; print(f"{f}: Sun pulled by Jupiter, extra {ex:.2e} m/s^2, limit 7e-15 (ARA4 S2): {ex/7e-15:.0f} times over")
    print("   largest gate frequency w_c if the change is cut as 1/(1+(w/w_c)^2):",", ".join(f"{n} {2*np.pi/P/yr*np.sqrt(l/a):.1e}/s" for n,P,l in (("Mars",1.881,1.4e-15),("Sun with Jupiter",11.86,7e-15),("Saturn",29.46,7e-15))),"; galaxies need w_c well above 100 km/s/kpc = 3.2e-15/s; a 10,000 au pair (1.5 Msun) has w =",f"{np.sqrt(1.327e20*1.5/(1e4*1.496e11)**3):.1e}/s")
print("== equal fall with the 1994 action (all internal motions sit in the one number S)")
for f,a in A0.items():
    a0=a/KMS2; ref=None
    for lab,vi in (("point body",0.),("Sun (moves 0.013 km/s about the centre)",.013),("Earth (30 km/s)",29.8),("Mercury (47 km/s)",47.4),("gas or star, thermal/internal 200 km/s",200.),("nucleons in any nucleus, about 0.2 c",6e4)):
        # internal frequency huge: F = 1 for that part, W2 = v^2
        M=act94([np.array([V*V/a0]),np.array([vi*vi/a0])],[Om**2/a0,1e12/a0])[0][0]; ref=M if ref is None else ref; print(f"{f:9s} {lab:42s} M on the Galactic orbit {M:.4f}   difference of pull from a point body {(ref/M-1)*ac*KMS2:+.1e} m/s^2")
print("== outer gas layer of the Milky Way at 40 kpc, half width at half maximum, baryons 6.5e10 Msun as a point, no self-gravity of the gas (it only makes the layer thinner)")
for f,a in A0.items():
    a0=a/KMS2; g=G*6.5e10/40**2; y=g/a0; n=.5+np.sqrt(.25+1/y)
    for sg in (7.,8.,10.): print(f"{f}: s {sg} km/s: parcel at rest vertically (Newton) {1.177*sg/np.sqrt(g/40):.1f} kpc, round law {1.177*sg/np.sqrt(n*g/40):.1f} kpc; measured about 2.7 (arXiv:0704.3925)")
