"""Apply the strict isotropic, low-frequency frame to a private patched CLASS tree."""
import argparse
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
WAVE = HERE.parents[4]
PREVIOUS = WAVE / 'even_frame/einstein/spectra'
spec = importlib.util.spec_from_file_location('old_spectra', PREVIOUS / 'run.py')
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)


def change(source, old_text, new_text):
    if source.count(old_text) != 1:
        raise ValueError(f'Expected one occurrence of {old_text!r}')
    return source.replace(old_text, new_text)


def build(work):
    shutil.copytree(old.SRC, work)
    subprocess.run(['patch','-p1','-i',str(PREVIOUS/'class.patch')],cwd=work,check=True,
                   stdout=subprocess.DEVNULL)
    path = work/'include/even_wave.h'
    text = path.read_text()
    defs = """
/* G_m defines the incoming physical CLASS densities and the wave controls. */
#define STRICT_H 1.e-8
#define STRICT_C2 1.e-8
#define STRICT_B (1.-STRICT_H/2.)
#define STRICT_X (STRICT_B/(1.+1.5*STRICT_C2))
#define STRICT_GAMMA (STRICT_C2/(2.+3.*STRICT_C2))
"""
    path.write_text(change(text, '#include "background.h"', '#include "background.h"'+defs))
    path = work/'source/background.c'
    text = path.read_text()
    # Flat model. Absorb the tiny density-independent piece in Lambda to keep H0.
    text = change(text, 'sqrt(rho_tot-pba->K/a/a)', 'sqrt(STRICT_X*rho_tot+(1.-STRICT_X)*pba->H0*pba->H0-pba->K/a/a)')
    text = change(text, '- (3./2.) * (rho_tot + p_tot) * a', '- (3./2.) * STRICT_X * (rho_tot + p_tot) * a')
    path.write_text(text)
    path = work/'source/perturbations.c'
    text = path.read_text()
    text = change(text, 'ppw->pvecmetric[ppw->index_mt_psi] = y[ppw->pv->index_pt_phi] - 4.5 * (a2/k2) * ppw->rho_plus_p_shear;',
                        'ppw->pvecmetric[ppw->index_mt_psi] = y[ppw->pv->index_pt_phi] - 4.5 * STRICT_B * (a2/k2) * ppw->rho_plus_p_shear;')
    text = change(text, ' + 1.5 * (a2/k2) * ppw->rho_plus_p_theta;',
                    ' + 1.5 * STRICT_X * (a2/k2) * ppw->rho_plus_p_theta + STRICT_GAMMA*y[ppw->pv->index_pt_even_x];')
    ic = 'ppw->pv->y[ppw->pv->index_pt_theta_cdm] = k*k*alpha;'
    text = change(text, ic, ic + '''
        if (pba->even_on) {
          ppw->pv->y[ppw->pv->index_pt_even_x] = k*k*alpha;
          ppw->pv->y[ppw->pv->index_pt_even_relative_theta] = 0.;
        }''')
    text = change(text,'y[ppw->pv->index_pt_even_x],a_prime_over_a,k);','0.,a_prime_over_a,k);')
    start = text.index('          double x=y[pv->index_pt_even_x],rel=')
    end = text.index('\n        }',start)
    text = text[:start]+'''          double v=y[pv->index_pt_even_x],acc=y[pv->index_pt_even_relative_theta];
          double pi=even_pi(f,delta,theta,0.,a_prime_over_a,k), hw=1.+f.w;
          double Bc=pvecmetric[ppw->index_mt_phi_prime] + a_prime_over_a*pvecmetric[ppw->index_mt_psi];
          double a2hdot=a*pvecback[pba->index_bg_H_prime];
          double gap=3.*STRICT_B/STRICT_H*a*a*pvecback[pba->index_bg_rho_cdm]*hw*f.d;
          dy[pv->index_pt_delta_cdm]=-hw*(theta-f.d*(v-theta)+metric_continuity)-3.*a_prime_over_a*(pi-f.w*delta);
          dy[pv->index_pt_theta_cdm]=-a_prime_over_a*(1.-3.*f.ca)*theta+metric_euler+k*k*pi/hw;
          dy[pv->index_pt_even_x]=acc-a_prime_over_a*v+metric_euler;
          dy[pv->index_pt_even_relative_theta]=-a_prime_over_a*acc-gap*(v-theta)
            +STRICT_C2/STRICT_H*(-k*k*(v-3.*Bc)+3.*a2hdot*v);'''+text[end:]
    # Per-species diagnostics store Noether contrast and current velocity when requested.
    for field,expression in [('delta_cdm','y[ppw->pv->index_pt_delta_cdm]/(1.+f.w)'),
        ('theta_cdm','y[ppw->pv->index_pt_theta_cdm]-f.d*(y[ppw->pv->index_pt_even_x]-y[ppw->pv->index_pt_theta_cdm])')]:
        marker='    /* '+('delta_idm' if field=='delta_cdm' else 'theta_idm')+' */'
        extra=f'''    if (pba->even_on && ppt->has_source_{field} && getenv("STRICT_CHARGE")) {{
      struct even_material f=even_at(pba,a,k);
      _set_source_(ppt->index_tp_{field}) = {expression};
    }}
'''
        text=change(text,marker,extra+marker)
    path.write_text(text)
    with (work/'build.log').open('w') as log:
        subprocess.run(['make','-j6','class'],cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True)


if __name__ == '__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('work',type=Path)
    args=ap.parse_args()
    build(args.work.resolve())
