from lib import *
for s in ("near","far"):
    S=load(s); b=None
    for off in (0,1):
        r=fitD(derive(S,off)); show(s+" off%d"%off,r)
