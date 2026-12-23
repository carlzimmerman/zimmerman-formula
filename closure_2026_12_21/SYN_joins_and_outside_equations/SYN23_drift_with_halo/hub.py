"""Many live runs share each turn on the graphics chip. Every run is ordinary code in a greenlet; where it would wait for the chip it hands its arrays to the hub, which evaluates those of all runs together. The arithmetic of a run is not changed.
run([f, g, ...]) returns their results; inside a run, par([...]) runs several things side by side."""
import greenlet, mlx.core as mx, traceback
MAIN=[None]
def wait(*a):
    g=greenlet.getcurrent()
    if MAIN[0] is None or g is MAIN[0]: mx.eval(*a)
    else: MAIN[0].switch(("eval",a))
def par(fs):
    g=greenlet.getcurrent()
    if MAIN[0] is None or g is MAIN[0]: return [f() for f in fs]
    return MAIN[0].switch(("fork",fs))
class Task:
    def __init__(t,f,up=None,at=0): t.g=greenlet.greenlet(f); t.up=up; t.at=at; t.val=None; t.left=0; t.res=None; t.first=True
def run(fs,most=60):
    MAIN[0]=greenlet.getcurrent(); out=[None]*len(fs); todo=[(k,f) for k,f in enumerate(fs)]; ready=[]; live=0; asleep=[]
    while todo or ready or asleep:
        while todo and live<most: k,f=todo.pop(0); ready.append(Task(f,None,k)); live+=1
        while ready:
            t=ready.pop()
            try: r=t.g.switch() if t.first else t.g.switch(t.val)
            except Exception: traceback.print_exc(); r=None
            t.first=False
            if t.g.dead:
                if t.up is None: out[t.at]=r; live-=1
                else:
                    t.up.res[t.at]=r; t.up.left-=1; live-=1
                    if t.up.left==0: t.up.val=t.up.res; ready.append(t.up)
            elif r[0]=="eval": asleep.append((t,r[1]))
            else: t.res=[None]*len(r[1]); t.left=len(r[1]); live+=t.left; ready+=[Task(f,t,k) for k,f in enumerate(r[1])]
        if asleep: mx.eval(*[a for _,q in asleep for a in q]); ready=[t for t,_ in asleep]; asleep=[]
        for t in ready: t.val=None if t.val is None or not isinstance(t.val,list) else t.val
    MAIN[0]=None; return out
