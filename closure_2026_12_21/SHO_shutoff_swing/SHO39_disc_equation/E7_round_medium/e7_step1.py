"""E7 step 1: the four round shapes of s39_round.V4, scored with the shared tool. Rerun: python3 e7_step1.py > e7_step1.out"""
import os,sys; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path.insert(0,L); os.chdir(L)
import s39_try as Y, s39_round as D
if __name__=="__main__":
    for n,f in D.V4.items(): Y.score("shape: "+n,f,"E7 shape",constants="none",log="E7",procs=1)
    f=D.V4["extra pull round"]
    print("#### no mass-to-light gradient"); Y.score("shape: extra pull round (gam=0)",f,"E7 check",log="E7",procs=1,gam=0.)
    r=Y.one("clean",f); e=sorted(r["each"].items(),key=lambda t:-t[1]); print("clean, largest gains over round",[(a,round(b,1)) for a,b in e[:4]],"largest losses",[(a,round(b,1)) for a,b in e[-4:]],"gain without the best three",round(sum(b for _,b in e[3:]),1))
