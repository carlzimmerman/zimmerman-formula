"""Counter-rotating initial packets with specified tangential velocity dispersion."""
import inspect
from pathlib import Path
import sys
import strict
from strict import test


def case(foot,amp,sigma,fraction,spin,**kw):
    name,cfg=strict.case(foot,'late',amp,sigma,fraction=fraction,**kw)
    # Encode eta in the otherwise unused negative field flag. Activation
    # and the scalar normalization are identical for every value of eta.
    cfg['field']=-1.-spin
    return name+f'_t{spin:g}',cfg


def suites(group):
    if group!='infall': raise ValueError(group)
    for f in test.FOOTS:
        for amp,frac in [(1.50,.45),(1.65,.25),(1.8,.25)]:
            for spin in (0.,1.,2.):
                for s in (0.,1.,-100.):
                    yield case(f,amp,s,frac,spin)


def add_spin(source):
    init="""
    // Pair adjacent Lagrangian volumes with opposite total spins,
    // isotropic pair axes and harmonic-mean angular momentum magnitude.
    // The Hubble component does not contribute to the launch spin.
    double eta=std::max(0.,-1.-scale);
    if (eta>0.) {
        Scatter axes(seed+2000,0.,width);
        for(size_t k=1;k<cold.size();k+=2) {
            auto &u=cold[k-1], &v=cold[k];
            double p=std::abs(u.m*u.p*u.x), qspin=std::abs(v.m*v.p*v.x);
            double j=(p+qspin)>0.?eta*2*p*qspin/(p+qspin):0.;
            auto dir=axes.sphere();
            for(int kaxis=0;kaxis<3;++kaxis) {
                u.L[kaxis]=j*dir[kaxis]/u.m;
                v.L[kaxis]=-j*dir[kaxis]/v.m;
            }
        }
    }
"""
    marker='    Background bg'
    assert source.count(marker)==1
    return source.replace(marker,init+marker)


def build(work):
    source=inspect.getsource(strict.build)
    marker="    assert source.count"
    assert source.count(marker)==1
    ctx=dict(vars(strict),add_spin=add_spin)
    exec(compile(source.replace(marker,"    source=add_spin(source)\n"+marker),
                 "counter-rotating launch","exec"),ctx)
    ctx['build'](work)


if __name__=='__main__':
    test.suites=suites
    test.build=build
    test.main(sys.argv[1],Path(sys.argv[2]))
