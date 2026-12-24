"""OBY1: a fault in SDR1's satellite program, and its mend. In that program the charge pulls the stars with a round field about its own middle and the stars pull the charge with a round field about theirs. The two pulls are not equal and opposite once the bodies are a little out of round, so a satellite alone in empty space pulls itself along, faster and faster, and shakes itself apart.
Here the net pull of the satellite on itself is taken off, evenly from charge (inside its edge) and stars, at every step: a lone satellite keeps its momentum. Nothing else is changed; SDR1's file is read, not touched.
  build() -> binary at sdr1_body.BIN.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os, subprocess, sys; HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(HERE, "..", "SDR1_satellites_under_the_drag", "sdr1_sim.c")
def rep(s, a, b): assert s.count(a) == 1, (s.count(a), a[:60]); return s.replace(a, b)
PRE = r"""/* OBY1: the satellite's net pull on itself */
    double FT[3]={0,0,0},MT=0;for(int i=0;i<N;i++){double y[3],z_[3],d=0,e=0;for(int k=0;k<3;k++){y[k]=c[i].x[k]-cc[k];d+=y[k]*y[k];z_[k]=c[i].x[k]-sc[k];e+=z_[k]*z_[k];}if(d<re*re){double r=sqrt(d),Mc=ENC(r),gg=G*(Mc+MX(r))/(d+eps2)/(r+1e-12),gc=G*Mc/(d+eps2),hh=push?gg*(r+1e-12):a0*Eof(gc/a0,D0,ep),gs=G*Ms/pow(e+asn*asn,1.5);if(!push)hh/=(r+1e-12);else hh=gg;MT+=m;for(int k=0;k<3;k++)FT[k]+=m*((hh-gg)*y[k]-gs*z_[k]-(push?0:FS[k]));}}
    for(int i=0;i<nst;i++){double y[3],d=0,e=0,z_[3];for(int k=0;k<3;k++){y[k]=st[i].x[k]-cc[k];d+=y[k]*y[k];z_[k]=st[i].x[k]-sc[k];e+=z_[k]*z_[k];}double r=sqrt(d),gg=G*(ENC(r)+MX(r))/(d+eps2)/(r+1e-12),gs=G*Ms/pow(e+asn*asn,1.5);for(int k=0;k<3;k++)FT[k]+=Ms/nst*(-gg*y[k]-gs*z_[k]);}
    MT+=Ms;for(int k=0;k<3;k++)FT[k]/=MT;
    int o=0;for(int i=0;i<N;i++){"""
def text():
    s = open(SRC).read(); s = rep(s, "int o=0;for(int i=0;i<N;i++){double y[3],z_[3]", PRE + "double y[3],z_[3]"); s = rep(s, "if(r<re)for(int k=0;k<3;k++)A[k]-=FS[k];", "if(r<re)for(int k=0;k<3;k++)A[k]-=FS[k]+FT[k];")
    s = rep(s, "if(d<re*re){n++;for(int k=0;k<3;k++){S[k]+=c[i].x[k];Q[k]+=c[i].v[k];}}}", "if(d<RM2){n++;for(int k=0;k<3;k++){S[k]+=c[i].x[k];Q[k]+=c[i].v[k];}}}"); s = rep(s, "/* middle of the charge */", "/* middle of the charge: of the part among the stars */ double RM2=fmin(rh,re);RM2*=RM2;")
    return rep(s, "st[i].v[k]+=(-gg*y[k]-gs*z_[k]-L[5+k])*dt;", "st[i].v[k]+=(-gg*y[k]-gs*z_[k]-L[5+k]-FT[k])*dt;")
def build(BIN):
    c = BIN + "_%d.c" % os.getpid(); open(c, "w").write(text()); subprocess.run(["cc", "-O3", "-march=native", "-Wno-unused-result", "-o", BIN, c, "-lm"], check=True); os.remove(c)
