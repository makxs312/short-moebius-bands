# carry out Step 6 + Step 5 + Step 2 for the n=8 band: perturb, solve for the f_j, find g with alpha=0, fit the straight strip
import mpmath as mp
from band import *
from topo import *
from eight import make8
from step5 import alpha,A,S,om
mp.mp.dps=90
def rot(d,u):  # rational rotation by 2 arctan(u)
    c,s=(1-u*u)/(1+u*u),2*u/(1+u*u); return (d[0]*c-d[1]*s,d[0]*s+d[1]*c)
def perturb(b,fo,idx,u):
    d=list(fo.d);L=list(fo.L); d[idx]=rot(d[idx],u); m=fo.m
    pq=next((p,q) for p in range(m) for q in range(p+1,m) if cr2(d[p],d[q])!=0 and p!=idx and q!=idx)
    p,q=pq; bx=-sum(L[i]*d[i][0] for i in range(m) if i not in pq); by=-sum(L[i]*d[i][1] for i in range(m) if i not in pq); D=cr2(d[p],d[q])
    L[p]=(bx*d[q][1]-by*d[q][0])/D; L[q]=(d[p][0]*by-d[p][1]*bx)/D
    f2=Folding(d,L)
    # segments s_j (projected), in both foldings
    def segs(fo):
        out=[]
        for i in range(m):
            for (x,y) in CUTS[i]+[fo.end[i]]: out.append((fo.pt(i,x,-H),fo.pt(i,y,H)))
        return out
    def line(s): n=turn(sub(s[1],s[0])); return (n[0],n[1],-dot(n,s[0]))
    s1,s2=segs(fo),segs(f2); l1=[line(s) for s in s1]; l2=[line(s) for s in s2]; N=len(s1)
    fs=b.f; mu=[]
    for j in range(N):
        df=sub(fs[(j+1)%N],fs[j]); k=max((0,1),key=lambda r:abs(l1[j][r])); mu.append(df[k]/l1[j][k]); assert df==mul(mu[-1],l1[j])
    # correct mu on three independent lines
    r=(F(0),)*3
    for j in range(N): r=add(r,mul(mu[j],l2[j]))
    tr=max(((i,j,k) for i in range(N) for j in range(i) for k in range(j)),key=lambda T:abs(dot(l2[T[0]],cr3(l2[T[1]],l2[T[2]]))))
    a,bb,c=(l2[x] for x in tr); D=dot(a,cr3(bb,c)); 
    det=lambda A,B,C:dot(A,cr3(B,C)); r=mul(F(-1),r)
    for x,v in zip(tr,(det(r,bb,c)/D,det(a,r,c)/D,det(a,bb,r)/D)): mu[x]+=v
    F2=[fs[0]]
    for j in range(N): F2.append(add(F2[-1],mul(mu[j],l2[j])))
    assert F2[N]==F2[0]
    h=[]
    for j in range(N): h.append(tuple(F2[j][0]*p[0]+F2[j][1]*p[1]+F2[j][2] for p in s2[j]))
    return f2,Band(f2,CUTS,h),max(abs(float(x-y)) for f,g in zip(F2,fs) for x,y in zip(f,g))
t=F(1,1000)
fo,b,_=make8(t)
k=(1+t)/(2*(1-t)); Li=fo.L[0]
CUTS=[[] if i%2==0 else [(k+t/4,-k+t/4),(k+t/2,Li-5*t/2)] for i in range(8)]
for u in (F(1,10**5),F(1,10**6),F(1,10**7),F(1,10**8)):
    f2,b2,df=perturb(b,fo,1,u); bad,ov=embedded_exact(b2); s=S(f2)
    print('rot 2*%s'%u,'closed',f2.closure==(0,0),'(0)',f2.cond0()>0,'tile',b2.tile,'planar',all(x==0 for x in b2.planar),'emb bad',len(bad),'max change f',df,'S',tuple(map(float,s)),'dlam',float(f2.lam-fo.lam),'A(0)',float(A(b2)))
    if not bad: good=(f2,b2,s)
f2,b2,s=good
# g with -Im(conj(g)^2 S) = -+ : arg g = arg(S)/2 +- pi/4
Sc=mp.mpc(*(mp.mpf(x.numerator)/x.denominator for x in s)); A0=float(A(b2))
r=mp.sqrt(3*abs(A0)/abs(Sc)); gs=[]
for sg in (1,-1):
    g=r*mp.expj(mp.arg(Sc)/2+sg*mp.pi/4); gs.append((F(int(g.real)),F(int(g.imag))))
print('g+-',gs[0],gs[1],'A(g+-)',float(A(b2,gs[0])),float(A(b2,gs[1])))
def f(x,h):
    g=tuple(mp.mpf(int(a))*(1-x)+mp.mpf(int(c))*x for a,c in zip(*gs)); return alpha(b2,h,g)
gm=float(max(abs(x) for g in gs for x in g))
for e in ('1e-2','1e-3','1e-5','1e-6'):
    h=mp.mpf(e)/gm; a,c=f(mp.mpf(0),h),f(mp.mpf(1),h); print('h',mp.nstr(h,3),'alpha at the ends of the segment',mp.nstr(a,5),mp.nstr(c,5))
    lo,hi=mp.mpf(0),mp.mpf(1)
    for _ in range(150):
        mid=(lo+hi)/2
        if (f(mid,h)>0)==(a>0): lo=mid
        else: hi=mid
    print('   root x',mp.nstr(lo,8),'alpha',mp.nstr(f(lo,h),3))
    # unfold with that g, get translation and the largest straight strip
    g=tuple(mp.mpf(int(p))*(1-lo)+mp.mpf(int(q))*lo for p,q in zip(*gs))
    P0=(mp.mpf(0),mp.mpf(0)); Rpts=[];Lpts=[]
    A_,B_=None,None
    for rep in range(2):
        for j in range(b2.N):
            P4=[(mp.mpf(p[0].numerator)/p[0].denominator,mp.mpf(p[1].numerator)/p[1].denominator) for p in b2.Q[j]]
            fj=[mp.mpf(x.numerator)/x.denominator for x in b2.f[j]]
            q=[(x,y,h*(fj[0]*x+fj[1]*y+fj[2]+g[0]*x+g[1]*y)) for x,y in P4]
            if b2.piece[j]%2: q=[q[3],q[2],q[1],q[0]]    # lower edge of the developed strip is the left edge for odd pieces
            # q: [start low, end low, end up, start up]
            if A_ is None: A_=(mp.mpf(0),mp.mpf(0)); v=sub(q[3],q[0]); l=mp.sqrt(dot(v,v)); w2=sub(q[1],q[0]); 
            if B_ is None:
                cs=dot(v,w2)/l/mp.sqrt(dot(w2,w2)); th=mp.acos(cs); B_=(l*mp.cos(th),l*mp.sin(th)); start=(A_,B_)
            ex=sub(B_,A_); ll=mp.sqrt(dot(ex,ex)); ex=mul(1/ll,ex); ey=(ex[1],-ex[0])  # to the right of start side
            def place(p):
                r_=sub(p,q[0]); u0=mul(1/mp.sqrt(dot(sub(q[3],q[0]),sub(q[3],q[0]))),sub(q[3],q[0])); a_=dot(r_,u0); rr=sub(r_,mul(a_,u0)); b_=mp.sqrt(max(dot(rr,rr),0)); return add(A_,add(mul(a_,ex),mul(b_,ey)))
            C,Dd=place(q[1]),place(q[2]); Rpts.append(A_);Lpts.append(B_); A_,B_=C,Dd
        if rep==0: end=(A_,B_)
    T0=sub(end[0],start[0]);T1=sub(end[1],start[1]); lamh=mp.sqrt(dot(T0,T0)); e1=mul(1/lamh,T0); nn=turn(e1)
    lowmax=max(dot(nn,p) for p in Rpts); upmin=min(dot(nn,p) for p in Lpts); W=upmin-lowmax
    print('   translation',mp.nstr(T0,12),mp.nstr(T1,12),'length',mp.nstr(lamh,12),'widest straight strip',mp.nstr(W,10),'aspect ratio',mp.nstr(lamh/W,12),'lambda of folding',float(f2.lam))
