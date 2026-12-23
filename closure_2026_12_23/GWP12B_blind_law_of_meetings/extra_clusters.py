"""GWP12B, no vote, run after the voting runs were read: clusters at history 0.4 with other steps, places, shells, no breaking. ln K/K_law at 50 .. 1000 kpc; calm inside 300, 1000 kpc, free share of all turned; soft, breaking, unequal"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import os; os.nice(10)
from model import *; from grid import setting; from multiprocessing import Pool
J=[('XCOP',f,.4,kw) for f in ('canonical',) for kw in (dict(),dict(eta=.025),dict(wid=.025),dict(n=40000,no=8000),dict(n=10000),dict(seed=3),dict(k=0.),dict(wb=1e30))]+[('CLASH','canonical',.4,kw) for kw in (dict(eta=.025),dict(n=40000,no=8000),dict(wb=1e30))]
def f(j):
    o=cluster(j[0],j[1],j[2],**setting(j[1],j[3])); return j, np.round(np.log((o[0]/Klaw(o[1])).mean(0)),2), np.round(call.eng[-1][5:8],3), call.led[2:5]
if __name__=='__main__':
    with Pool(5) as p:
        for x in p.imap(f,J): print(*x,flush=True)
