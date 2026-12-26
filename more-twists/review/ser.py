# truncated power series in t with exact coefficients in Q(sqrt2); order for t->0+. Sign of a series that vanishes to the known order raises.
from fractions import Fraction as F
import math
K=9
def s2sign(x):
    a,b=x
    if a==0 and b==0: return 0
    if a>=0 and b>=0: return 1
    if a<=0 and b<=0: return -1
    return (1 if a>0 else -1)*(1 if a*a-2*b*b>0 else -1)
def qm(x,y): return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
Z=(F(0),F(0))
class Und(ArithmeticError): pass
class S:
    """coefs c[0..prec-1], known modulo t^prec; exact=True means polynomial known exactly"""
    __slots__=('c',)
    def __init__(s,c): s.c=(list(c)+[Z]*K)[:K]
    @staticmethod
    def k(o): return o if isinstance(o,S) else S([(F(o),F(0))])
    def __add__(s,o): o=S.k(o); return S([(a[0]+b[0],a[1]+b[1]) for a,b in zip(s.c,o.c)])
    __radd__=__add__
    def __neg__(s): return S([(-a,-b) for a,b in s.c])
    def __sub__(s,o): return s+(-S.k(o))
    def __rsub__(s,o): return S.k(o)-s
    def __mul__(s,o):
        o=S.k(o); r=[Z]*K
        for i,x in enumerate(s.c):
            if x==Z: continue
            for j in range(K-i):
                y=o.c[j]
                if y!=Z:
                    p=qm(x,y); r[i+j]=(r[i+j][0]+p[0],r[i+j][1]+p[1])
        return S(r)
    __rmul__=__mul__
    def __truediv__(s,o):
        o=S.k(o); a,b=o.c[0]
        if (a,b)==Z: raise Und('division by a series without constant term')
        n=a*a-2*b*b; inv=(a/n,-b/n); out=[]
        for i in range(K):
            v=s.c[i]
            for j in range(i):
                p=qm(out[j],o.c[i-j]); v=(v[0]-p[0],v[1]-p[1])
            out.append(qm(v,inv))
        return S(out)
    def __rtruediv__(s,o): return S.k(o)/s
    def lead(s):
        for i,x in enumerate(s.c):
            if x!=Z: return i,float(x[0])+float(x[1])*math.sqrt(2)
        return None
    def sgn(s):
        for x in s.c:
            if x!=Z: return s2sign(x)
        raise Und('undetermined sign')
    def __lt__(s,o): return (s-o).sgn()<0
    def __gt__(s,o): return (s-o).sgn()>0
    def ev(s,t): return sum((float(a)+float(b)*math.sqrt(2))*t**i for i,(a,b) in enumerate(s.c))
t=S([Z,(F(1),F(0))]); r2=S([(F(0),F(1))])
