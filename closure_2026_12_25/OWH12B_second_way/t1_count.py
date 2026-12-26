"""Q1, Q6: exact count of free motions (fractions, no rounding).  Generic numbers of order one tenth, then small ones."""
from t0_known import *
angles={"along":(F(0),F(0),F(1)),"across":(F(1),F(0),F(0)),"between":(F(3,5),F(0),F(4,5))}
def kind(n,sc=F(1),P0=F(1,11),W0=F(1,37),W1=F(2,13),W2=F(5,3),rho=F(1,7),v=(0,0,0)):
    return dict(rho=rho*sc*sc,P0=P0*sc,n=n,W0=W0*sc*sc,W1=W1*sc,W2=W2,v=v)
if __name__=="__main__":
    for sc,lab in ((F(1),"order 0.1"),(F(1,10**6),"order 1e-7")):
        print("== numbers of",lab)
        o=dict(rho=F(1,9)*sc*sc)
        for form in "AB":
            for lam in (F(1,1000),F(0)):
                for a,n in angles.items():
                    show(f"form {form} lam {lam} {a}",form,lam,[kind(n,sc)],[o])
        for a,n in angles.items():
            show(f"form A lam 1/1000 {a}","A",F(1,1000),[kind(n,sc)],[o],"xi")
            show(f"form B lam 1/1000 {a}","B",F(1,1000),[kind(n,sc)],[o],"xi")
