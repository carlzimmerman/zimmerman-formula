import sys; sys.argv=[sys.argv[0],sys.argv[1],'3']; exec(open('shield.py').read().split("q=float")[0])
for kw in ({},dict(nR=170,nz=110)):
    l0=1
    for nk in (20,36): l=disc_case(1,.2,**kw); print(kw,nk,[round(shield_bend(l,R,u,12.,nk)[0],5) for u in (1.,0.) for R in (.5,1,2,3,5)],flush=True)
