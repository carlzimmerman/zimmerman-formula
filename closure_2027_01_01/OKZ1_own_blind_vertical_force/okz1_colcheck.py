#!/usr/bin/env python3
"""OKZ1 side check: cold-part and baryon density profile at R0 from ODF1's table by direct Poisson (finite differences), McMillan row; column |z| < 1.1. Information only. Run: python3 -I okz1_colcheck.py <ODF1_TABLE_canonical.csv>"""
import numpy as np, pandas as pd, math, sys
G,MS,PC=6.6743e-11,1.98841e30,3.0856775814913673e16
U4=4*math.pi*G*MS/PC**3  # m/s^2 per kpc... careful
df=pd.read_csv(sys.argv[1],comment="#"); d=df[df.baryon_row=="mcmillan2017"]
Rg=np.sort(d.R_kpc.unique()); zg=np.sort(d.z_kpc.unique())
for col in ("calm_charge","newton_baryons"):
    gR=d.pivot(index="R_kpc",columns="z_kpc",values=f"gR_{col}").loc[Rg,zg].values
    gz=d.pivot(index="R_kpc",columns="z_kpc",values=f"gz_{col}").loc[Rg,zg].values
    kpc=PC*1e3
    div=np.gradient(Rg[:,None]*gR,Rg*kpc,axis=0)/Rg[:,None]+np.gradient(gz,zg*kpc,axis=1)
    rho=-div/(4*math.pi*G)  # kg/m^3
    rho_msun_pc3=rho/MS*PC**3
    prof=np.array([np.interp(8.122,Rg,rho_msun_pc3[:,j]) for j in range(len(zg))])
    print(col, "rho(z) at R0 z=0,0.1,0.2,0.3,0.5,1.0,1.5,2.0:", np.round(prof[[0,1,2,3,5,10,15,20]],4))
    m=zg<=1.1001; print("  column <1.1 direct (Msun/pc2):", round(2*np.trapz(prof[m],zg[m])*1000,1))
