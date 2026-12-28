"""Constants of Section 3 of the paper as functions of the piece length d.

(A) base point anywhere in the piece (first version of the proof): |u-u0| <= 2d
(B) base point at the midpoint of the piece (the paper, d=0.38):    |u-u0| <= d
c = min u.u0 = 1-|u-u0|^2/2,  tau = |x-x0|/c,  r = c(1/2-tau) (largest usable r),
|y'| <= (1+2 tau)/c,  mean turns per unit length = (1/4pi)(2/r)*4*|y'|,
b <= C L + 1 with C = |y'|/(pi r) + 1/d.
The checks use exact fractions (only pi is approximated)."""
from fractions import Fraction as Fr
from math import pi
def consts(d, mid, r=None):
    e = d if mid else 2*d; dist = d/2 if mid else d
    c = 1-e*e/2; tau = dist/c; rmax = c*(Fr(1,2)-tau); y = (1+2*tau)/c
    r = r or rmax; assert 0 < r <= rmax
    return c, tau, rmax, y, float(2*y/r)/pi, float(y/r)/pi+float(1/d)
c,tau,rmax,y,m,C = consts(Fr(1,8), False, Fr(1,3))
print('first version, d=1/8: c=%s tau<=%s r_max=%s=%.4f |y\'|<=%s=%.4f mean turns/length %.4f  C=%.4f'%(c,tau,rmax,rmax,y,y,m,C))
assert c==Fr(31,32) and tau==Fr(4,31) and rmax>Fr(1,3) and y<Fr(13,10) and m<2.5 and C<10
best=min((consts(Fr(k,1000),True)[5],k) for k in range(50,900) if (1-Fr(k,1000)**2/2) > Fr(k,1000))
print('midpoint base point, optimal d: d=%.3f  C=%.4f'%(best[1]/1000,best[0]))
c,tau,rmax,y,m,C=consts(Fr(19,50),True,Fr(2738,10000))
print('paper, d=0.38, r=0.2738 (strictly below r_max=%.4f): C=%.4f'%(rmax,C)); assert C<4.4 and rmax>Fr(2738,10000)
