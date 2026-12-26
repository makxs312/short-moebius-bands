# Step 6, new case d_i=(-1)^i : flattened tube with m=4, no cuts, all s_j parallel. Add a slanted cut, turn d_0,d_1, solve for f_j, check (1) exactly, find g.
from band import *
from topo import *
from step5 import alpha,A,S
import mpmath as mp, cmath
mp.mp.dps=60
def rot(u): return ((1-u*u)/(1+u*u),2*u/(1+u*u))
one=F(1)
d=[(one,F(0)),(-one,F(0))]*2; L=[F(3),F(2),F(1),F(2)]      # x: 0,3,1,2,0 ; heights of the vertices 0(c3),0(c0),1(c1),3/10(c2)
fo=Folding(d,L); hv=[F(0),F(1),F(3,10),F(0)]                 # heights at c_0..c_3; piece 0 runs from c_3 (0) to c_0 (0)
hv=[F(-1,5),F(1),F(3,10),F(0)]
b=Band(fo,[[],[],[],[]],[(h,h) for h in hv]); print('start: N',b.N,'embedded',embedded_exact(b),'S',S(fo),'lk',[str(linking(proj(b.core,GEN),proj(c,GEN))) for c in b.bd])
def segs(fo,cuts):
    return [(fo.pt(i,x,-H),fo.pt(i,y,H)) for i in range(fo.m) for (x,y) in cuts[i]+[fo.end[i]]]
def line(s): n=turn(sub(s[1],s[0])); return (n[0],n[1],-dot(n,s[0]))
rank=lambda l:max(abs(dot(a,cr3(b_,c))) for a in l for b_ in l for c in l)
print('l*_j span without the cut?',rank([line(s) for s in segs(fo,[[],[],[],[]])])!=0)
cuts=[[(F(1),F(2))],[],[],[]]
f0=b.f[0]; hh=[]
P0,P1=fo.pt(0,F(1),-H),fo.pt(0,F(2),H); hh=[(b.val(0,P0),b.val(0,P1))]+[(h,h) for h in hv]
b=Band(fo,cuts,hh); print('with cut: N',b.N,'embedded',embedded_exact(b),'span',rank([line(s) for s in segs(fo,cuts)])!=0)
for u in (F(1,100),F(1,1000),F(1,10**4)):
    c0,s0=rot(u); 
    # beta with L0 sin(alpha)=L1 sin(beta): rational approximation of beta, remaining tiny defect put into L1
    al=2*mp.atan(mp.mpf(u.numerator)/u.denominator); be=mp.asin(mp.mpf(3)/2*mp.sin(al)); v=F(str(mp.nstr(mp.tan(be/2),25))); c1,s1=rot(v)
    d2=[(c0,s0),(-c1,-s1),d[2],d[3]]; L2=[L[0],L[0]*s0/s1,None,L[3]]; L2[2]=-(L2[0]*c0-L2[1]*c1-L2[3])
    f2=Folding(d2,L2); s1_,s2_=segs(fo,cuts),segs(f2,cuts); l1=[line(s) for s in s1_]; l2=[line(s) for s in s2_]; N=len(l1); mu=[]
    for j in range(N):
        df=sub(b.f[(j+1)%N],b.f[j]); k=max((0,1),key=lambda r:abs(l1[j][r])); mu.append(df[k]/l1[j][k]); assert df==mul(mu[-1],l1[j])
    r=(F(0),)*3
    for j in range(N): r=add(r,mul(mu[j],l2[j]))
    T=max(((i,j,k) for i in range(N) for j in range(i) for k in range(j)),key=lambda T:abs(dot(l1[T[0]],cr3(l1[T[1]],l1[T[2]]))))
    a,bb,c=(l2[x] for x in T); D=dot(a,cr3(bb,c)); r=mul(F(-1),r); det=lambda A,B,C:dot(A,cr3(B,C))
    for x,vv in zip(T,(det(r,bb,c)/D,det(a,r,c)/D,det(a,bb,r)/D)): mu[x]+=vv
    G=[b.f[0]]
    for j in range(N): G.append(add(G[-1],mul(mu[j],l2[j])))
    assert G[N]==G[0]
    b2=Band(f2,cuts,[tuple(G[j][0]*p[0]+G[j][1]*p[1]+G[j][2] for p in s2_[j]) for j in range(N)])
    s=S(f2); al_=float(al); be_=2*float(mp.atan(mp.mpf(v.numerator)/v.denominator))
    print('alpha',al_,'closed',f2.closure==(0,0),'(0)',f2.cond0()>0,'planar',all(x==0 for x in b2.planar),'bad pairs',embedded_exact(b2)[0],'S',complex(*map(float,s)),'formula',-(cmath.exp(1j*al_)-1)*(cmath.exp(1j*be_)-1),'max|df|',max(abs(float(x-y)) for f,g in zip(G,b.f) for x,y in zip(f,g)),'dlam',float(f2.lam-fo.lam))
Sc=mp.mpc(*(mp.mpf(x.numerator)/x.denominator for x in s)); r=mp.sqrt(4*max(1,abs(A(b2)))/abs(Sc)); r=mp.mpf(float(r))
gs=[tuple(F(int(1000*x),1000) for x in ((r*mp.expj(mp.arg(Sc)/2+q*mp.pi/4)).real,(r*mp.expj(mp.arg(Sc)/2+q*mp.pi/4)).imag)) for q in (1,-1)]
print('A(0)',float(A(b2)),'A(g+-)',[float(A(b2,g)) for g in gs])
h=mp.mpf('1e-4')/r**2; ff=lambda g:tuple(mp.mpf(x.numerator)/x.denominator for x in g)
print('alpha(h) at the ends of the segment',[mp.nstr(alpha(b2,h,ff(g)),5) for g in gs],'lk after the change',[str(linking(proj(b2.core,GEN),proj(c,GEN))) for c in b2.bd])
