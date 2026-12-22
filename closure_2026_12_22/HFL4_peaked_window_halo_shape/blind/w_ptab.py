"""Part 2: linear tables on 24 values of eta, full runs at three axis ratios, then f. usage: w_ptab.py m h tables | step | predict"""
from w_peak import *
import json, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../HFL3_outer_light_shape/blind'))
from w_fcore import *
m, h_, do = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]; E = EU(m); tag = f'out/m{m}_h{h_}'
def setup(B, a, b, st=.16): S = Peak(B, h_, np.log(a)-3.5, np.log(b)+3.5); return S, pick(S, a, b, round(st/h_))
if do == 'tables':
    for n in ('n4', 'n6', 'n2.5'):
        for r in ('', 'ramp_'):
            t = time.time(); r0, r2, M = light(n); B = Body(L.x, [0, 2], [r0, r2*(ramp(L.x) if r else 1)], rmax=2000., rmin=1e-4); S, ix = setup(B, .02, 6000.); np.savez(f'{tag}_{r}{n}.npz', x=S.x[ix], o=S.linear(E, np.exp(ET)*M, ix)*M, et=ET); print(n, r, round(time.time()-t), flush=True)
if do == 'step':
    R = np.array([5., 8., 15., 30.]); et = np.array([.3, 3., 30.]); r0, r2 = L.light(4); B = Body(L.x, [0, 2], [r0, r2], rmax=2000., rmin=1e-4); S, ix = setup(B, .03, 1200.); o = S.linear(E, et, ix); l4 = [L.project(r0+onto(S.x[ix], o[0, k]), r2+onto(S.x[ix], o[1, k]), R)[1:3] for k in range(3)]; g = SX > 1e-3; J = {}
    for q in (.98, .9, .68, .4):
        e = (1-q)/(1+q); B = oblate(4, 1/np.sqrt(q), q, lmax=8 if q > .5 else 12); S, ix = setup(B, .03, 1200.); own = project(SX[g], (0, 2, 4), [np.interp(np.log(SX), B.lx, v)[g]/SX[g]**3 for v in B.g[:3]], R)
        for k, a in enumerate(et): A = own[3]+project(S.x[ix], (0, 2, 4), S.full(E, a, ix), R)[3]; J[f'{q}|{a}'] = (A/l4[k][1]/(e/(1-e*e))).tolist(); print(f'm={m} q={q} eta={a}: full/linear at R/Rc 5,8,15,30', np.round(J[f'{q}|{a}'], 3), flush=True)
    json.dump(J, open(f'{tag}_lin.json', 'w'))
if do == 'predict':
    p = Pred(f'{tag}_%s.npz', f'{tag}_ramp_%s.npz', f'{tag}_lin.json'); r = lambda v: np.round(v, 4).tolist(); out = {}; print('m', m, 'h', h_, 'step beyond linear', np.round(p.lin, 3).tolist())
    for foot in A0:
        f = p.row(foot, FCOL['F']); f1 = p.row(foot); a, b = p.row(foot, FCOL['F'], prof='n2.5'), p.row(foot, FCOL['F'], prof='n6'); out[foot] = dict(f=r(f), F1=r(f1), n25=r(a), n6=r(b)); print(foot, 'f [3 columns, all red]', r(f), 'with F=1', r(f1), 'n=2.5', r(a), 'n=6', r(b), '(obs-f)/e', np.round((OBS-f)/ERR, 1).tolist(), flush=True)
    json.dump(out, open(f'{tag}_pred.json', 'w'), indent=1)
