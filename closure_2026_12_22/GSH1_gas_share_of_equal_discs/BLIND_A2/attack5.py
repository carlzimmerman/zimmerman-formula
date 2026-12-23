src=open("attack4.py").read().split("for var in (")[0]
exec(src)
for sd in (5,21,22,23):
    print("main seed",sd,"%.4f +- %.4f"%bias("main",150,.15,seed=sd),flush=True)
