# Proposition 7, new argument: limit polygons (ramps of width 0), independent of families_v2.py except for the comparison at the end
import sys, itertools
sys.path.insert(0,'../input')
import mpmath as mp
mp.mp.dps=60
from band import *
from topo import gauss, crossings, proj, GEN, GEN2
from ten import data, layers
z={p:12-k for k,p in enumerate(layers)}
def limit(fo,mu=None):
    m=fo.m; half=mp.mpf(1)/2; core=[]; bd=[[],[]]
    for i in range(m):
        lamb=half if mu is None else half+mu[i]
        a,b=fo.pt(i,fo.end[i][0],-half),fo.pt(i,fo.end[i][1],half); w=add(mul(1-lamb,a),mul(lamb,b))
        core+=[(w[0],w[1],mp.mpf(z[i])),(w[0],w[1],mp.mpf(z[(i+1)%m]))]
        # at crease i: right end (y=-1/2) in piece i belongs to curve with parity i
        for s in (0,1):
            p=a if (i+s)%2==0 else b
            bd[s]+=[(p[0],p[1],mp.mpf(z[i])),(p[0],p[1],mp.mpf(z[(i+1)%m]))]
    return core,bd
def segdist(p,q,r,s):
    """distance of two segments (convex problem) by checking all candidates"""
    u,v,w=sub(q,p),sub(s,r),sub(p,r); a,b,c,d,e=dot(u,u),dot(u,v),dot(v,v),dot(u,w),dot(v,w); D=a*c-b*b; best=None
    cl=lambda x:min(max(x,mp.mpf(0)),mp.mpf(1))
    C=[]
    if D>mp.mpf(10)**-45: C.append((cl((b*e-c*d)/D),cl((a*e-b*d)/D)))
    for x in (0,1): C.append((mp.mpf(x),cl((e+b*x)/c)))
    for y in (0,1): C.append((cl((b*y-d)/a),mp.mpf(y)))
    return min(mp.sqrt(dot(k,k)) for k in (add(w,sub(mul(x,u),mul(y,v))) for x,y in C))
def selfdist(P):
    n=len(P); return min(segdist(P[i],P[(i+1)%n],P[j],P[(j+1)%n]) for i in range(n) for j in range(i+2,n) if not(i==0 and j==n-1))
def dist(A,B): return min(segdist(A[i],A[(i+1)%len(A)],B[j],B[(j+1)%len(B)]) for i in range(len(A)) for j in range(len(B)))
MM=[[tuple(mp.mpf(x.numerator)/x.denominator for x in r) for r in G] for G in (GEN,GEN2)]
for tv in ('1e-2','1e-3','1e-4','1e-6'):
    d,L=data(mp.mpf(tv),mp.sqrt(2)); fo=Folding(d,L)
    for name,mu in (('midpoints',None),('moved',[mp.mpf(3*i*i+5*i+2)/1009 for i in range(12)])):
        core,bd=limit(fo,mu)
        lk=[[sum(c[4] for c in crossings(proj(core,G),proj(b,G)))/2 for b in bd] for G in MM]
        T=mp.mpf(tv)
        print(tv,name,'crossing lk',lk,'gauss',[round(gauss(core,b),5) for b in bd] if float(tv)>=1e-4 else '-','dist/t: core self',mp.nstr(selfdist(core)/T,4),'bd self',[mp.nstr(selfdist(b)/T,4) for b in bd],'core-bd',[mp.nstr(dist(core,b)/T,4) for b in bd],'bd-bd',mp.nstr(dist(*bd)/T,4))
print('mu max',max(3*i*i+5*i+2 for i in range(12))/1009)
# comparison of the data inside families_v2.py with Table 2
import families_v2 as f
for name,src in (('TURN',[0,1,-1,1,1,1,1,1,0,1,0,1]),('LAYERS',layers),('GROW',[None,None,2,2,1,1,1,1,1,1,1,2])): print(name,getattr(f,name)==src)
a=0;A=[]
for j in f.J: A.append(a%8); a+=j
print('a_i',A==[0,1,7,2,6,3,5,4,6,3,7,2])
cot={1:1+2**.5,2:1,3:2**.5-1,4:0,5:1-2**.5,6:-1,7:-1-2**.5}
l0=[abs(cot[f.J[i]]+cot[f.J[i-1]])/2 for i in range(12)]; r=2**.5; Aa,B,C=r/2,1-r/2,(r-1)/2
print('L_i(0)',max(abs(x-y) for x,y in zip(l0,[Aa,Aa,B,C,C,B,Aa,Aa,B,C,C,B])))
