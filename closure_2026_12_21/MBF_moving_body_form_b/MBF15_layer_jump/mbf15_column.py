"""MBF15 addendum (estimate, not a theorem): can a steady flow of the host's charge through D's edge supply MBF4's layer?
Needed: the layer's peak surface density Sigma_need = 3 (1 - mu_e) g_ext / (4 pi G).
Available: the host's held charge density at the body, rho_G (MBF5's record value: the law's phantom density at R_GC,
mbf5_systems.json), times a layer thickness l. l is taken as R = r_t,law (point-mass estimate), the most generous
thickness, and as R/10. Ratio = Sigma_need / (rho_G l); a stream must be compressed by at least this factor.
Density gain a collisionless stream gets from the body: about 1 + (v_M / w)^2 (gravitational focusing; v_M is MBF5's
internal speed scale, w the orbital speed). Also printed: the isothermal shortcut 3 R_GC / l.
mu_K = 0; information only; footings never pooled."""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
G = 6.674e-11; Msun = 1.989e30; PC = 3.0857e16; AU = 1.496e11
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
d = json.load(open(os.path.join(HERE, '..', 'MBF5_hosted_numerics', 'mbf5_systems.json')))['systems']
print("system|footing   x_e     g_ext      rho_G(Msun/pc3)  R=r_t,law   Sigma_need(Msun/pc2)  ratio(l=R)  ratio(l=R/10)  3R_GC/R   (v_M/w)^2")
rows = []
for key in ['WB|canonical', 'WB|alt', 'Pal4|canonical', 'Pal4|alt', 'Pal3|canonical', 'Pal3|alt', 'Draco|canonical', 'Draco|alt']:
    v = d[key]; fp = key.split('|')[1]; a0 = A0[fp]
    xes = v['xe_list'] if 'xe_list' in v else [v['xe']]
    for xe in xes:
        g = xe*a0; mue = xe/(1+xe)
        M = v['M']*Msun
        R = math.sqrt(G*M/(g*mue))               # isolated law field = g_ext (point mass)
        Sig = 3*(1-mue)*g/(4*math.pi*G)          # kg/m^2
        rho = v['rhoG_kgm3']
        ratio = Sig/(rho*R)
        iso = 3*v['RGC']*1e3*PC/R
        comp = (v['v_M_kms']/v['w_kms'])**2
        Rs = f"{R/AU:.0f} AU" if R < 0.5*PC else f"{R/PC:.1f} pc"
        print(f"{key:16s} {xe:.4f}  {g:.3e}  {v['rhoG_Msun_pc3']:.3e}      {Rs:>10s}  {Sig*PC**2/Msun:.3e}          {ratio:.3e}   {10*ratio:.3e}     {iso:.2e}  {comp:.2e}")
        rows.append(dict(system=key, x_e=xe, g_ext=g, rho_G=rho, R_m=R, Sigma_need=Sig, ratio_l_R=ratio, ratio_l_R10=10*ratio,
                         iso_3d_over_l=iso, compression=comp, after_focusing=ratio/(1+comp), closed=bool(ratio/(1+comp) > 100)))
print("\nfocusing raises a passing stream's density by about 1 + (v_M/w)^2; closed by this estimate when needed / available"
      " still exceeds 100 after it (a margin for the order-unity factors of the estimate): "
      + ", ".join(f"{r['system']} {'YES' if r['closed'] else 'no'}" for r in rows))
json.dump(rows, open(os.path.join(HERE, 'mbf15_column.json'), 'w'), indent=1)
