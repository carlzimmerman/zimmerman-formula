"""Evaluate the two published Lyman-alpha summary coordinates at their common physical pivot."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'even_frame/einstein/spectra'))
import run as spectra

Z = 3.
C = 299792.458
MASS = 3e-19
KP_VEL = 0.009
MEAN = np.array([0.310, -2.340])
SCALE = np.array([0.020, 0.006])
RHO = 0.512


def evaluate(work, scratch, foot, wave, resolution):
    group = json.loads(spectra.GROW.read_text())['footings'][foot]['inputs']
    nuclear = json.loads(spectra.BBN.read_text())['footings'][foot]
    fit = group['fit']
    mode = 'wave' if wave else 'dust'
    folder = scratch / f'{foot}_{mode}_{resolution}'
    folder.mkdir()
    env = {k: v for k, v in os.environ.items() if not k.startswith('EVEN_')}
    env.update(OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', VECLIB_MAXIMUM_THREADS='1')
    oc = fit['oc']
    he = nuclear['zero']['Y4']
    if wave:
        x = group['I0'] / (2*group['mu']**2)
        oc *= 1 + x / (1+math.hypot(1, math.sqrt(group['lambda_D'])*x))
        he = nuclear['masses'][str(MASS)]['network']['Y4']
        env.update(EVEN_M=str(MASS/spectra.EV), EVEN_ZHI='3400', EVEN_I0=str(group['I0']),
                   EVEN_MU=str(group['mu']), EVEN_LAMBDA=str(group['lambda_D']))
    cfg = dict(output='mPk', gauge='newtonian', h=fit['h'], omega_b=fit['ob'], omega_cdm=oc,
               A_s=math.exp(fit['lnA'])*1e-10, n_s=fit['ns'], tau_reio=fit['tau'],
               N_ur=3.046, T_cmb=2.7255, YHe=he, root=str(folder/'p_'), headers='yes',
               z_pk=Z, k_per_decade_for_pk=resolution, tol_perturbations_integration=2e-7)
    cfg.update({'P_k_max_1/Mpc': 2.5, 'write background': 'yes'})
    ini = folder/'input.ini'
    ini.write_text(''.join(f'{k} = {v}\n' for k,v in cfg.items()))
    binary = work / ('class' if wave else 'class_native')
    proc = subprocess.run([binary, ini], cwd=folder, env=env, capture_output=True, text=True)
    if proc.returncode:
        raise RuntimeError(proc.stdout+proc.stderr)
    bgfile = next(folder.glob('*background.dat'))
    header = next(s for s in bgfile.open() if 'H [1/Mpc]' in s)
    cols = {s:int(i)-1 for i,s in re.findall(r'(\d+):([^\s]+(?: \[1/Mpc\])?)',header)}
    bg = np.loadtxt(bgfile)[::-1]
    hz = C * CubicSpline(bg[:,cols['z']],bg[:,cols['H [1/Mpc]']])(Z)
    pivot = KP_VEL * hz / (1+Z)
    pk = np.loadtxt(next(folder.glob('*pk.dat')))
    k, power = pk[:,0]*fit['h'], pk[:,1]/fit['h']**3
    spline = CubicSpline(np.log(k), np.log(power))
    u = math.log(pivot)
    amp = pivot**3 * math.exp(spline(u)) / (2*math.pi**2)
    slope = float(spline(u,1))
    widths = [0.005,0.01,0.02,0.04,0.08]
    secants = {str(w):float((spline(u+w)-spline(u-w))/(2*w)) for w in widths}
    secant = secants['0.02']
    d = (np.array([amp,slope])-MEAN)/SCALE
    chi = float((d[0]**2-2*RHO*np.prod(d)+d[1]**2)/(1-RHO**2))
    covariance = np.array([[1.,RHO],[RHO,1.]])
    assert math.isclose(chi, float(d @ np.linalg.solve(covariance,d)), rel_tol=2e-14)
    ds = (np.array([amp,secant])-MEAN)/SCALE
    chi_secant = float(ds @ np.linalg.solve(covariance,ds))
    return dict(H_kms_Mpc=float(hz), pivot_Mpc_inverse=float(pivot), amplitude=amp, slope=slope,
                secants=secants, secant_chisq=chi_secant, compressed_chisq=chi, priya_marginal_residuals=[(amp-.302)/(.024 if amp>.302 else .027),
                (slope+2.264)/(.026 if slope> -2.264 else .018)], binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('work',type=Path,help='directory containing CLASS and its native control from the spectra build')
    p.add_argument('--out',type=Path,default=HERE/'results.json')
    a=p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        jobs=[(foot, wave, n) for foot in ('canonical','alt') for wave in (False,True) for n in (100,200,400)]
        def go(j):
            foot,wave,n=j
            tag=f"{foot}_{'wave' if wave else 'dust'}_{n}"
            return tag,evaluate(a.work.resolve(),Path(tmp),*j)
        with ThreadPoolExecutor(4) as pool:
            results=dict(pool.map(go,jobs))
    for foot in ('canonical','alt'):
        for mode in ('wave','dust'):
            x,y=[results[f'{foot}_{mode}_{n}'] for n in (200,400)]
            assert abs(x['amplitude']-y['amplitude'])<0.0001
            assert abs(x['secants']['0.02']-y['secants']['0.02'])<0.001
    a.out.write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__ == '__main__':
    main()
