import numpy as np, l_real as R0
U,R=R0.run(R0.m); x=(U.R/U.RJ).values; print("boundedness 10 25 50 75 per cent",np.nanpercentile(U.bp,[10,25,50,75]).round(3))
for t,k in (("bound > 0.999",U.bp>.999),("bound > 0.99, half-star radius < 0.33",(U.bp>.99)&(x<.33)),("bound < 0.9",U.bp<.9),("bound 0.9 to 0.99",(U.bp>=.9)&(U.bp<.99)),("half-star radius < 0.25",x<.25)):
    k=np.asarray(k); R0.say(t+", l",U[k],R[k]); R0.say(t+", l less b",U[k],R[k],diff=True)
