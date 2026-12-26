"""PWO1B: FDS1B's flat program with this lane's hand-over (flat_hand.h) put in. Information only; adopts nothing."""
import os, subprocess
from build import rep, H, R, E
s = open(os.path.join(R, 'closure_2026_12_24', 'FDS1B_blind_flat_disc', 'fds1b.c')).read()
s = rep(s, 'int main(int ac,char**av){', '#include "flat_hand.h"\nint main(int ac,char**av){double hand=0,dt2=.001,hmode=0;')
s = rep(s, 'O("a0",A0) if', 'O("hand",hand) O("dt2",dt2) O("hmode",hmode) O("a0",A0) if')
s = rep(s, 'double vt=st?L/r:0', 'double vt=L/r')
s = rep(s, 'if(st%400==0||st==20){', '''if(hand>0&&pushon&&t>=hand-1e-9){handover((int)hmode);double need=0;fields(t);for(int p=0;p<N;p++)if(hypot(pR[p],pz[p])<75)need-=.5*mb*(aR[p]*pR[p]+az[p]*pz[p]);
      printf("HAND t %.4f given %.4e without charge %.4e; inside 75 kpc: energy %.4e, motion before %.4e, round orbits need %.4e, ratio %.4f\\n",t,hGiven,hLost,hW8,hMot,need,hW8/need);t0=t;dt=dt2;ns=(int)llround((tend-t0)/dt);dt=(tend-t0)/ns;st=0;continue;}
    if(st%4000==0||st==20){''')
s = rep(s, 'nextG++;}', 'nextG++;}').replace('snap(fn);printf("t %.3f', 'if(st==ns)snap(fn);printf("t %.3f')
open(E + '/flat.c', 'w').write(s)
subprocess.check_call(['/usr/bin/clang', '-O3', '-mcpu=native', '-w', '-I', H, '-o', E + '/flat', E + '/flat.c', '-framework', 'Accelerate'])
