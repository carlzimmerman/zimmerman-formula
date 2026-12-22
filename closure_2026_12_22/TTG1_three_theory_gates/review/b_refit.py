#!/usr/bin/env python3
"""b_refit.py -- reviewer B, PART 2.  C2 and C3 of G14 on the record's own likelihood, with the law's slope read at grad phi (b_selfcons.npz) instead of Newton's pull.
Uses the lane's fitting functions unchanged (ttg1_fit.fit, Gauss-Newton on six numbers + nuisances), only the lensing ratio and the lensing base are mine.
Base 'L' = linear lensing (the record's rule for graded numbers, 3732.755); base 'N' = standard non-linear lensing.
   python3 -B b_refit.py <key> <base> ...      key = <foot>_<tag> of b_selfcons.npz or b_boxes.npz      -> json in the reviewer's temporary folder"""
import os, sys, json, time, numpy as np
TMP='/private/tmp/claude-501/s/962609819237/scratchpad/revB'; os.environ['TTG1_SCRATCH']=os.path.join(TMP,'scr')
LANE=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..')); sys.path.insert(0,LANE); sys.dont_write_bytecode=True
import ttg1_fit as T, camb, math
F,PL=T.F,T.PL
class _Q(dict): pass
Q=_Q(); LB={}
for f_ in ('b_selfcons.npz','b_boxes.npz'):
    g_=os.path.join(TMP,f_)
    if os.path.exists(g_):
        z_=np.load(g_)
        for k_ in z_.files:
            if k_!='L': Q[k_]=z_[k_]; LB[k_]=z_['L']
def ratio(v):
    key=v.split('|')[0]
    if key=='std': return lambda L:1.0+0*L
    return lambda L:np.interp(np.log(np.maximum(L,1)),np.log(LB[key]),Q[key])
def theo(p,v):
    q=camb.CAMBparams(); q.set_cosmology(H0=100*p['h'],ombh2=p['ob'],omch2=p['oc'],tau=p['tau'],mnu=0.0,num_massive_neutrinos=0,nnu=3.046,TCMB=F.TCMB); q.InitPower.set_params(As=math.exp(p['lnA'])*1e-10,ns=p['ns']); q.set_for_lmax(F.LTH,lens_potential_accuracy=1)
    q.NonLinear=camb.model.NonLinear_none if v.endswith('|L') else camb.model.NonLinear_lens
    r=camb.get_results(q); x=r.get_lens_potential_cls(r.Params.max_l)[:,0]; x=x*ratio(v)(np.arange(len(x))); c=r.get_lensed_cls_with_spectrum(x,lmax=F.LTH,CMB_unit='muK'); return {'tt':c[:,0],'ee':c[:,1],'te':c[:,3],'X':x[:PL.LMAX+1]}
T.ratio=ratio; T.theo=theo
if __name__=='__main__':
    a=sys.argv[1:]
    for key,base,data in zip(a[::3],a[1::3],a[2::3]):
        f=os.path.join(TMP,f'refit_{key}_{base}_{data}.json'); t0=time.time()
        if not os.path.exists(f): json.dump(T.fit(f'{key}|{base}',data),open(f,'w'),indent=1)
        r=json.load(open(f)); print(f"{key:24s} base {base} data {data}: at standard numbers {r['at_standard']['PA']-3732.755:+.3f}, six fitted again {r['total']:.3f} (PA {r['parts']['PA']-3732.755:+.3f}) tau {r['pars']['tau']:.4f} lnA {r['pars']['lnA']:.4f} h {r['pars']['h']:.4f} PR4 amp {r['pr4_amplitude'][0]:.4f}+-{r['pr4_amplitude'][1]:.4f} chi2 {r['parts']['PR4']:.2f} {time.time()-t0:.0f}s",flush=True)
