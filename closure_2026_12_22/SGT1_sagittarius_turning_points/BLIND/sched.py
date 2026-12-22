# keeps at most 4 of my own processes alive; jobs are read from queue.txt line by line (new lines may be added), "wait FILE" holds a job until FILE exists
import subprocess,os,time,sys
W="work/"; pre=[int(x) for x in sys.argv[1:]]; ch=[]; done=0; idle=0
def alive(p):
    try: os.kill(p,0); return True
    except OSError: return False
while idle<360:
    pre=[p for p in pre if alive(p)]; ch=[c for c in ch if c.poll() is None]; L=[l.strip() for l in open(W+"queue.txt") if l.strip()]; started=open(W+"started.txt").read().split("\n") if os.path.exists(W+"started.txt") else []
    todo=[l for l in L if l not in started]; go=None
    if len(pre)+len(ch)<4:
        for l in todo:
            need,cmd=l.split("|"); 
            if all(os.path.exists(W+f) for f in need.split()): go=l; break
    if go:
        need,cmd=go.split("|"); cmd,log=cmd.split(">"); open(W+"started.txt","a").write(go+"\n"); ch.append(subprocess.Popen(["nice","-n","5","python3","-W","ignore"]+cmd.split(),stdout=open(W+log.strip(),"w"),stderr=subprocess.STDOUT,cwd=W)); idle=0
    else: time.sleep(2); idle=idle+1 if not ch and not pre else 0
