"""First discrete five-to-seven baryon crossing, checking each integrator drift endpoint."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import check_partial as partial
from check_partial import HERE,G,L,MB,native,full

# The instrumented trajectory is the same code with two read-only endpoint diagnostics.
FOLD=r"""
double geometric_third(const Vec &x,double a) {
  std::vector<std::pair<double,int>> events;
  for(size_t i=1;i+1<x.size();i++) {
    double l=(x[i]-x[i-1])*x[i], r=(x[i+1]-x[i])*x[i];
    if(l>0&&r<0)events.emplace_back(std::abs(x[i]),2);
    if(l<0&&r>0)events.emplace_back(std::abs(x[i]),-2);
  }
  std::sort(events.begin(),events.end(),[](const auto &l,const auto &r){return l.first>r.first;});
  int stream=1;
  for(const auto &e:events) {
    if(e.first>=std::abs(x.back()))throw std::runtime_error("cosmic boundary crossed");
    if(stream==5&&e.second==2)return a*e.first;
    stream+=e.second;
  }
  return 0.;
}
"""
READ=r"""
      double edge=geometric_third(b.x,bg.a(t));
      for(int j=0;j<2;j++) {
        double limit=j==0?0.:2.*std::max(dr,eps);
        if(!seen[j]&&edge>limit) {
          seen[j]=true;
          double heads[]={double(j),prev_t,t,prev_edge,edge,sink.mass,sink.kinetic};
          out.write(reinterpret_cast<const char*>(heads),sizeof(heads));
          for(const auto *v:{&c.x,&b.x,&sink.when})
            out.write(reinterpret_cast<const char*>(v->data()),sizeof(double)*n);
        }
      }
      prev_t=t;prev_edge=edge;
      if(seen[0]&&seen[1])return out.good()?0:4;
"""


def measure(grid,binary,tmp):
    n,dr,soft,dt=partial.GRID[grid]
    name='canonical_wave_b3_z1';frac=.9;rc=2.
    cos,time,scale,_=native.cosmology('canonical');ai=1/11;ti=float(time(ai))
    rho=4*np.pi*cos.nbar0/3;rb=4*np.pi*cos.rhob0/3;xm=(MB/rho)**(1/3)
    q=np.linspace(0,8*xm,n+1);dq=8*np.diff(q)[0];q=np.r_[q,np.arange(q[-1]+dq,32*xm+.1*dq,dq)];n=len(q)
    tab=np.genfromtxt(full.TABLE/(name+'.csv'),delimiter=',',names=True)
    def col(k):return np.interp(q,tab['q_kpc'],tab[k])
    xc,xb=q*(1-col('delta_J')/3),q*(1-col('delta_b')/3)
    pc,pb=ai*col('vJ_kms')/L.TU,ai*col('vb_kms')/L.TU;pc[0]=pb[0]=0.
    wd=tmp/grid;wd.mkdir()
    with (wd/'input').open('w') as f:
        print(n,dt,dr,soft,G,rho,rb/rho,rc,ti,cos.H0/L.TU,cos.Om,frac,file=f)
        np.savetxt(f,np.c_[q,xc,pc,xb,pb],fmt='%.17g')
    # Include every original control output before the predeclared fixed z=1.10 endpoint,
    # preserving its KDK time partition; diagnostics use every integration endpoint.
    tf=float(time(1/2.10))
    np.savetxt(wd/'times',np.unique(np.r_[ti,np.arange(ti+.1,tf-.0000001,.1),tf]),fmt='%.17g')
    subprocess.run([binary,wd/'input',wd/'times',wd/'states'],check=True)
    out=np.fromfile(wd/'states').reshape((2,7+3*n));rows=[]
    for row in out:
        gate,tprev,t,rev,r,m,kin=row[:7];a=scale(t);z=1/a-1
        c=row[7:7+n]*a;b=row[7+n:7+2*n]*a;cap=row[7+2*n:]>0
        ed=native.edge(b);assert ed and math.isclose(ed[0],r,rel_tol=2e-12)
        assert t-tprev<=dt*(1+1e-10) and rev<=(0 if gate==0 else 2*soft)<r
        edges=np.r_[q[0],(q[:-1]+q[1:])/2,q[-1]]
        assert math.isclose(m,frac*rb*np.sum(np.diff(edges**3)[cap]),rel_tol=3e-12)
        cold=native.enclosed(q,c,r,rho)
        qf,xf,live=full.free_elements(q,b,cap)
        ordinary=(1-frac)*native.enclosed(q,b,r,rb)+frac*rb*full.free_charge(qf,xf,live,r)+(m if r>=rc else 0)
        law=lambda bb:math.hypot(bb*.5,r*math.sqrt(bb*L.a0_of('canonical')/L.G))-bb*.5
        host=full.archive(m,z)
        archived_cold=native.enclosed(q,c,host,rho) if host else None
        archived_demand=math.hypot(m*.5,host*math.sqrt(m*L.a0_of('canonical')/L.G))-m*.5 if host else None
        rows.append(dict(gate='first' if gate==0 else 'first_resolved',age_before_Gyr=tprev,
                    age_Gyr=t,z_previous=float(1/scale(tprev)-1),z=float(z),R_before_kpc=rev,R3_kpc=r,
                    assembled_Msun=m,cold_inside_Msun=cold,total_ordinary_inside_Msun=ordinary,
                    inside_compact_surface=bool(r<rc),compact_demand_Msun=law(m) if m else None,
                    moving_cold_over_compact=cold/law(m) if m else None,
                    actual_force_ratio=(ordinary+cold)/(ordinary+law(ordinary)) if ordinary else None,
                    archive_radius_kpc=host,archive_cold_Msun=archived_cold,
                    archive_cold_over_compact=archived_cold/archived_demand if archived_demand else None,
                    first_positive_margin_kpc=r-(0 if gate==0 else 2*soft)))
    return grid,rows


def main():
    sources=[HERE/'partial.cpp',Path(__file__),HERE/'check_partial.py',HERE/'CONTRACT.md',HERE.parent/'check.py',
             HERE.parents[1]/'evolve.cpp',native.KD,Path(native.__file__),full.TABLE/'canonical_wave_b3_z1.csv',
             *sorted(native.XJ.glob('xj1_shells_canonical_M*.json'))]
    digest=lambda p:sha256(p.read_bytes()).hexdigest()
    before={str(p.relative_to(partial.ROOT)):digest(p) for p in sources}
    s=(HERE/'partial.cpp').read_text()
    a='int main(int argc,char **argv) {'
    b='  double t=ti,target;'
    c='    }\n    for(const auto *v:{&c.x,&b.x,&sink.when})'
    end='  return out.good()?0:4;'
    assert all(s.count(word)==1 for word in (a,b,c,end))
    s=s.replace(a,FOLD+a).replace(b,'  bool seen[]={false,false};double prev_t=ti,prev_edge=0.;\n'+b)
    s=s[:s.index(c)]+READ+'    }\n  }\n  return 5;\n}\n'
    with tempfile.TemporaryDirectory(prefix='partial-fold-birth-') as tmp:
        temp=Path(tmp);src=temp/'birth.cpp';binary=temp/'birth';src.write_text(s)
        subprocess.run(['clang++','-std=c++17','-O3','-I',str(HERE),str(src),'-o',str(binary)],check=True)
        with ThreadPoolExecutor(max_workers=3) as pool:
            rows=dict(pool.map(lambda g:measure(g,binary,temp),partial.GRID))
    assert before=={str(p.relative_to(partial.ROOT)):digest(p) for p in sources}
    (HERE/'birth.json').write_text(json.dumps(dict(check='every drift endpoint',input_sha256=before,
        instrumented_cpp_sha256=sha256(s.encode()).hexdigest(),cases=rows),indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
