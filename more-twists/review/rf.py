# ordered field: rational functions in t, sign = constant sign on (0,T]; raises if the sign is not constant
from fractions import Fraction as F
from sympy.polys.fields import field
from sympy import QQ, Poly, symbols
K,tt=field('t',QQ)
ts=symbols('t')
class Ctx: T=QQ(1,200); cache={}; n=0
def psign(p):
    if not p: return 0
    key=(p,Ctx.T)
    if key in Ctx.cache: return Ctx.cache[key]
    P=Poly(p.as_expr(),ts,domain='QQ')
    # remove factor t^k
    c=P.all_coeffs()[::-1]; k=0
    while c[k]==0: k+=1
    P=Poly(c[k:][::-1],ts,domain='QQ')
    if P.degree()>0 and P.count_roots(0,Ctx.T)>0: raise ArithmeticError('sign changes on interval: %s'%P)
    s=1 if P.eval(0)>0 else -1
    Ctx.cache[key]=s; Ctx.n+=1
    return s
class R:
    __slots__=('v',)
    def __init__(s,v): s.v=v if not isinstance(v,(int,F)) else K(QQ(v.numerator,v.denominator)) if isinstance(v,F) else K(v)
    @staticmethod
    def c(o): return o.v if isinstance(o,R) else K(QQ(o.numerator,o.denominator)) if isinstance(o,F) else K(o)
    def __add__(s,o): return R(s.v+R.c(o))
    __radd__=__add__
    def __sub__(s,o): return R(s.v-R.c(o))
    def __rsub__(s,o): return R(R.c(o)-s.v)
    def __mul__(s,o): return R(s.v*R.c(o))
    __rmul__=__mul__
    def __truediv__(s,o): return R(s.v/R.c(o))
    def __rtruediv__(s,o): return R(R.c(o)/s.v)
    def __neg__(s): return R(-s.v)
    def sgn(s): return psign(s.v.numer)*psign(s.v.denom)
    def __eq__(s,o): return s.v==R.c(o)
    def __ne__(s,o): return not s==o
    def __lt__(s,o): return (s-o).sgn()<0
    def __gt__(s,o): return (s-o).sgn()>0
    def __le__(s,o): return (s-o).sgn()<=0
    def __ge__(s,o): return (s-o).sgn()>=0
    def __hash__(s): return hash(s.v)
    def __repr__(s): return str(s.v)
T=R(tt)
