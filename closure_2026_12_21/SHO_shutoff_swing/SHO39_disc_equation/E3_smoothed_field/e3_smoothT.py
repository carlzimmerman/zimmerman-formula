"""descriptions, not equations: the action's own T with its structure inside each galaxy smoothed out (local straight line in R, Gaussian weight of W disc lengths), and what is left over. python e3_smoothT.py"""
import e3_core, numpy as np, s39_try as Y; F=Y.F
def sm(w,rest=False):
    def f(x): Q=F.smoother(x["R"]/x["Rd"],w); t=np.where(np.isfinite(x["T"]),x["T"],0)@Q.T; return x["T"]-t if rest else t
    return f
for w in (1.,2.,4.): Y.score(f"action's T smoothed over {w:g} Rd",sm(w),"E3 description only",constants=f"{w:g} disc lengths",log="E3",samples=("clean","clean inside","beyond"))
Y.score("only the structure of T below 2 Rd",sm(2.,True),"E3 description only",constants="2 disc lengths",log="E3",samples=("clean","beyond"))
