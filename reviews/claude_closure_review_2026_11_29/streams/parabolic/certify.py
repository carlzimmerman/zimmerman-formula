"""All-angular-momentum parabolic certificate. Core uses only Python integers."""
import hashlib
import json
from fractions import Fraction
from math import isqrt
from pathlib import Path


UNIT = 2**54
HERE = Path(__file__).resolve().parent
PARAMETERS = {"c": ["2.03704468", "2.03704470"],
              "d": ["343.57838", "343.57839"],
              "beta": ["0.35004658", "0.35004660"]}


def ceildiv(a,b):
    return -((-a)//b)


class Box:
    """Closed interval with integer lower and upper endpoints in units of 2^-54."""
    __slots__=("lo","hi")
    def __init__(self,lo,hi):
        assert lo<=hi
        self.lo,self.hi=lo,hi

    @classmethod
    def point(cls,v):
        return cls(v,v)

    def __add__(self,other):
        return Box(self.lo+other.lo,self.hi+other.hi)

    def __sub__(self,other):
        return Box(self.lo-other.hi,self.hi-other.lo)

    def __mul__(self,other):
        vals=(self.lo*other.lo,self.lo*other.hi,self.hi*other.lo,self.hi*other.hi)
        return Box(min(vals)//UNIT,ceildiv(max(vals),UNIT))

    def __truediv__(self,other):
        assert other.lo>0
        return self*Box(UNIT**2//other.hi,ceildiv(UNIT**2,other.lo))

    def sqrt(self):
        assert self.lo>=0
        return Box(isqrt(self.lo*UNIT),isqrt(self.hi*UNIT)+1)


ONE=Box.point(UNIT)
TWO=Box.point(2*UNIT)


def decimal_box(name):
    lo,hi=[Fraction(x)*UNIT for x in PARAMETERS[name]]
    return Box(lo.numerator//lo.denominator,ceildiv(hi.numerator,hi.denominator))


def ell_at(z_fixed):
    """ln(1+z)/z at one nonnegative fixed-point argument. No library logarithm."""
    z=Box.point(z_fixed)
    y=z/(TWO+z)
    h=y*y
    assert h.hi<UNIT
    power=ONE
    acc=Box.point(0)
    for j in range(30):
        acc=acc+Box(power.lo//(2*j+1),ceildiv(power.hi,2*j+1))
        power=power*h
    # 0 <= omitted sum <= y^60/[61(1-y²)].
    tail=ceildiv(power.hi*UNIT,61*(UNIT-h.hi))
    return TWO/(TWO+z)*(acc+Box(0,tail))


def step_envelope(ncells):
    assert UNIT%ncells==0
    c,d,beta=(decimal_box(k) for k in ("c","d","beta"))
    points=[]
    for i in range(ncells+1):
        x=Box.point(i*(UNIT//ncells))
        z=c*x
        # ell is decreasing, by its representation as integral of 1/(1+zs).
        ell=Box(ell_at(z.hi).lo,ell_at(z.lo).hi)
        points.append((x,z,ell))
    p_edge=ONE-beta*(ONE-points[-1][2])
    knots=[]
    for x,z,ell in points:
        p=ONE-beta*(ONE-ell)
        knots.append(x*(p/p_edge).sqrt())
    bounds=[]
    max_v=0
    negative_cell=None
    for (xl,zl,el),(xr,zr,er) in zip(points,points[1:]):
        x=Box(xl.lo,xr.hi)
        z=Box(zl.lo,zr.hi)
        ell=Box(er.lo,el.hi)
        p=ONE-beta*(ONE-ell)
        v=beta*(ell-ONE/(ONE+z))/(TWO*p)
        assert p.lo>0 and v.hi<UNIT
        max_v=max(max_v,v.hi)
        A=ONE+d*x*x
        kernel=(ONE/A-v)/((ONE-v)*A.sqrt())
        bounds.append(kernel.lo)
        if kernel.hi<0 and negative_cell is None:
            negative_cell=(xl.lo,xr.hi,kernel.hi)
    assert negative_cell is not None and all(t.lo>=0 for t in knots)
    return knots, bounds, max_v, negative_cell


def jump_integral(s,knot,upper):
    if s<=knot:
        return 0
    square=s*s
    result=isqrt((square-knot*knot)*UNIT**2//square)
    return min(UNIT,result+int(upper))


def certificate(ncells,requested_margin=Fraction(0)):
    knots,k,max_v,negative_cell=step_envelope(ncells)
    jumps=[(b-a,t) for a,b,t in zip(k,k[1:],knots[1:-1]) if b!=a]
    def lower_bound(lo,hi):
        value=k[0]*UNIT
        for jump,knot in jumps:
            if jump>0:
                value+=jump*jump_integral(lo,knot.hi,False)
            else:
                value+=jump*jump_integral(hi,knot.lo,True)
        return value
    pending=[(0,UNIT)]
    intervals=[]
    while pending:
        lo,hi=pending.pop()
        lower=lower_bound(lo,hi)
        if lower>requested_margin*UNIT**2:
            intervals.append((lo,hi,lower))
            continue
        if hi-lo<=UNIT//16384:
            raise AssertionError(("insufficient lower bound",ncells,lo/UNIT,hi/UNIT,lower/UNIT**2))
        mid=(lo+hi)//2
        pending.extend([(mid,hi),(lo,mid)])
    assert intervals[0][0]==0 and intervals[-1][1]==UNIT
    assert all(a[1]==b[0] for a,b in zip(intervals,intervals[1:]))
    # Exact bounds in dyadic units. Numbers for display are rounded down to 10^-10.
    return {"radial_cells":ncells,"s_intervals":len(intervals),
            "min_uniform_lower_decimal_truncated":str(min(row[2] for row in intervals)*10**10//UNIT**2)+"e-10",
            "max_v_in_units_2m54":max_v,
            "negative_kernel_witness_x_lo_x_hi_upper_all_units_2m54":negative_cell,
            "intervals_units_2m54__bounds_units_2m108":intervals}


if __name__=="__main__":
    out={"parameter_boxes":PARAMETERS,"fixed_point_scale":UNIT,
         "script_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
         "coarse_control":certificate(8192),
         "result":certificate(16384,Fraction(2,100000))}
    print(json.dumps(out,indent=2))
