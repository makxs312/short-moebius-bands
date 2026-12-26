# Numerical construction of the actual smooth trimmed band of sections 3-5 (does not use the lemma)
import numpy as np, sys, math
from core import *
from scipy.integrate import quad
name=sys.argv[1]; w=float(Fr(sys.argv[2])); Nf=int(sys.argv[3]) if len(sys.argv)>3 else 120
b={x['name']:fromjson(x) for x in json.load(open(D+'bands.json'))}[name]
b['order']=[3,4,2,1,0]
B=Band(b); m=B.m
V=np.array([[float(x) for x in v] for v in B.V]); d=np.array([[float(x) for x in v] for v in B.d]); n=np.array([[float(x) for x in v] for v in B.n]); L=np.array([float(x) for x in B.L]); z=np.array(B.z,float); lam=L.sum()
X=np.concatenate([[0],np.cumsum(L)])
# profile on fine grid by RK/Gauss-Legendre
from numpy.polynomial.legendre import leggauss
kk=lambda u: np.where((u>0)&(u<1),np.exp(-1/np.clip(u*(1-u),1e-300,None)),0.)
gx,gw=leggauss(12); Ng=4000; ug=np.linspace(0,1,Ng+1)
def cum(f):
    h=1/Ng; uu=ug[:-1,None]+h*(gx+1)/2; return np.concatenate([[0],np.cumsum((f(uu)*gw).sum(1)*h/2)])
I=cum(kk); C=math.pi/I[-1]; th_g=C*I
from scipy.interpolate import CubicHermiteSpline as CHS
theta=CHS(ug,th_g,C*kk(ug)); 
xg=cum(lambda u:np.cos(theta(u))); yg=cum(lambda u:np.sin(theta(u)))
px=CHS(ug,xg,np.cos(theta(ug))); py=CHS(ug,yg,np.sin(theta(ug))); eta=yg[-1]
print('eta',eta,'x(1)',xg[-1],'x(1/2)',px(.5),'max',xg.max(),'min',xg.min(),'theta(1)-pi',th_g[-1]-math.pi)
dz=np.array([z[(i+1)%m]-z[i] for i in range(m)]); h=w*eta/abs(dz).max(); wi=h*abs(dz)/eta
print('h',h,'w_i',wi,"W'",wi.sum())
G=np.diag([1.,-1.])
# kappa_i in the unfolding : slopes. direction of l_i in frame i (s, y) with (-1)^i
def Ainv(i,p): # frame i
    q=p-V[i]; return np.array([X[i]+q@d[i],(-1)**i*(q@n[i])])
kap=[];nuh=[];nu=[]
for i in range(m):
    c=np.array([[float(x) for x in p] for p in B.c[i]]); a=np.array([Ainv(i,c[0]),Ainv(i,c[1])]); a=a[np.argsort(a[:,1])]
    assert abs(a[0,1]+.5)<1e-12 and abs(a[1,1]-.5)<1e-12
    e=a[1]-a[0]; v=np.array([e[1],-e[0]])/np.hypot(*e); assert v[0]>0
    kap.append(a);nuh.append(v); nu.append(v[0]*d[i]+(-1)**i*v[1]*n[i])
    # check nu points away from P_i, P_{i+1}
    cen=lambda j:np.mean([[float(x) for x in p] for p in B.P[j]],0)
    assert (cen(i)-c[0])@nu[i]<0 and (cen((i+1)%m)-c[0])@nu[i]<0
t=[np.zeros(2)]
for i in range(m): t.append(t[i]+wi[i]*nuh[i])
a_,b_=t[m]; print('a,b',a_,b_)
W1=wi.sum(); H=.5-2*W1; asp=(lam+a_)/(2*H); print('aspect ratio L/W',asp, 'bound',(lam+m*w)/(1-4*m*w))
kapm1=np.array([[p[0]-lam,-p[1]] for p in kap[m-1]])[::-1]
Tpoly=[];Rpoly=[]
for i in range(m):
    l=kap[i-1] if i>0 else kapm1; r=kap[i]
    Tpoly.append(np.array([l[0],r[0],r[1],l[1]])+t[i]); Rpoly.append(np.array([r[0]+t[i],r[0]+t[i+1],r[1]+t[i+1],r[1]+t[i]]))
def inside(P,q,tol=0):
    s=[(P[(k+1)%4][0]-P[k][0])*(q[...,1]-P[k][1])-(P[(k+1)%4][1]-P[k][1])*(q[...,0]-P[k][0]) for k in range(4)]
    return np.min(s,0)>tol
def A(i,q):
    s=q[...,0]-X[i];y=q[...,1]; return V[i]+s[...,None]*d[i]+(-1)**i*y[...,None]*n[i]
def Fpiece(kind,i,q):
    out=np.empty(q.shape[:-1]+(3,))
    if kind=='T': out[...,:2]=A(i,q-t[i]); out[...,2]=h*z[i]
    else:
        r=q-t[i]; u=(r-kap[i][0])@nuh[i]; p=r-u[...,None]*nuh[i]
        out[...,:2]=A(i,p)+(wi[i]*px(u/wi[i]))[...,None]*nu[i]; out[...,2]=h*z[i]+np.sign(dz[i])*wi[i]*py(u/wi[i])
    return out
ginv=lambda q:np.stack([q[...,0]-lam-a_,-(q[...,1]-b_)],-1)
rng=np.random.default_rng(1)
# (c) coverage of the trimmed strip: fundamental domain between first and last line; count pieces incl. g-translates
N=400000; q=np.stack([rng.uniform(-1.5,lam+1.5,N),b_/2+rng.uniform(-H,H,N)],-1)
cnt=np.zeros(N,int); 
gq=lambda q:np.stack([q[...,0]+lam+a_,-q[...,1]+b_],-1)
for f in (lambda q:q,ginv,gq,lambda q:ginv(ginv(q)),lambda q:gq(gq(q))):
    for P in Tpoly+Rpoly: cnt+=inside(P,f(q))
print('(c) coverage counts',np.unique(cnt,return_counts=True))
# oversample near folds/strip edge corners
cn=[]
for i in range(m):
    for e in (0,1):
        c0=kap[i][e]+t[i]; r=c0+rng.uniform(-6*w,6*w,(60000,2)); r[:,1]=np.clip(r[:,1],b_/2-H,b_/2+H); r[:,1]=np.where(e==0,b_/2-H+abs(rng.uniform(0,3*w,60000)),b_/2+H-abs(rng.uniform(0,3*w,60000)))
        c=np.zeros(len(r),int)
        for f in (lambda q:q,ginv,gq):
            for P in Tpoly+Rpoly:c+=inside(P,f(r))
        cn.append(c)
print('    near corners',np.unique(np.concatenate(cn),return_counts=True))
# is untrimmed strip not covered? (sanity: test can fail)
r=np.stack([rng.uniform(0,lam,N),b_/2+rng.choice([-1,1],N)*rng.uniform(.5-1.0*W1,.5,N)],-1); c=np.zeros(N,int)
for f in (lambda q:q,ginv,gq):
    for P in Tpoly+Rpoly:c+=inside(P,f(r))
print('    untrimmed margin (control, must show 0 or 2)',np.unique(c,return_counts=True))
# (a) first fundamental form, central differences
def F(q):
    out=np.full(q.shape[:-1]+(3,),np.nan); todo=np.ones(q.shape[:-1],bool)
    for f in (lambda q:q,ginv,gq):
        fq=f(q)
        for kind,Ps in (('T',Tpoly),('R',Rpoly)):
            for i,P in enumerate(Ps):
                M=inside(P,fq,-1e-13)&todo
                if M.any(): out[M]=Fpiece(kind,i,fq[M]); todo&=~M
    return out,todo
pts=[]
for i in range(m):
    for lo,hi in ((0,1),(-.2,.2),(.8,1.2)):
        u=rng.uniform(lo,hi,4000)*wi[i]; y=rng.uniform(-H,H,4000)*1.0
        s=(y-(kap[i][0]+t[i])[1]); e=kap[i][1]-kap[i][0]; p=kap[i][0]+t[i]+(s/e[1])[:,None]*e+u[:,None]*nuh[i]; pts.append(p)
pts.append(np.stack([rng.uniform(0,lam,20000),b_/2+rng.uniform(-H,H,20000)],-1)); pts=np.concatenate(pts)
pts=pts[abs(pts[:,1]-b_/2)<H-1e-6]
ep=2e-7
def D1(e): 
    e=np.array(e); f1,t1=F(pts+ep*e); f0,t0=F(pts-ep*e); assert not t1.any() and not t0.any(); return (f1-f0)/(2*ep)
Fx,Fy=D1([1,0]),D1([0,1]); E=(Fx*Fx).sum(1)-1;FF=(Fx*Fy).sum(1);GG=(Fy*Fy).sum(1)-1
print('(a) max |I - id|',abs(E).max(),abs(FF).max(),abs(GG).max(),'on',len(pts),'points')
# (b) jumps at seams: value, tangent, second derivative just left/right using one-sided piece formulas
for i in range(m):
    y=np.linspace(-.9*H,.9*H,7); e=kap[i][1]-kap[i][0]; p=kap[i][0]+t[i]+((y-(kap[i][0]+t[i])[1])/e[1])[:,None]*e
    res=[]
    for side,(off,other,oi) in enumerate(((0,'T',i),(wi[i],'T',(i+1)%m))):
        q=p+off*nuh[i]; q2=q if not(side==1 and i==m-1) else ginv(q)
        v1=Fpiece('R',i,q);v2=Fpiece('T',oi,q2); 
        st=wi[i]*0.004; s=1 if side==0 else -1
        # one-sided derivatives across seam within R: (F(q+st)-F(q))/st vs T side
        dn=nuh[i]*st*s; dT=dn if not(side==1 and i==m-1) else dn*np.array([1,-1])
        tr=(Fpiece('R',i,q+dn)-v1)/st; tt=(v2-Fpiece('T',oi,q2-dT))/st
        cur=(Fpiece('R',i,q+2*dn)-2*Fpiece('R',i,q+dn)+v1)/st**2*wi[i]
        res.append((abs(v1-v2).max(),abs(tr-tt).max(),abs(cur).max()))
    print('(b) seam',i,'[value jump, tangent jump, w*second deriv]',res)
# (d) polyhedral surface from rulings of the trimmed strip
ylo,yhi=b_/2-H,b_/2+H
def ruling(i,u): # on line kappa_i + t_i + u nuh_i within trimmed strip
    p0=kap[i][0]+t[i]+u*nuh[i]; e=kap[i][1]-kap[i][0]
    return np.array([p0+(yy-p0[1])/e[1]*e for yy in (ylo,yhi)])
quads=[];lab=[]
# fold strips
us=(1-np.cos(np.linspace(0,np.pi,Nf+1)))/2*.0+np.linspace(0,1,Nf+1)
for i in range(m):
    if i==0: left=ginv(ruling(m-1,wi[m-1]))[::-1]
    else: left=ruling(i-1,wi[i-1])
    right=ruling(i,0.)
    # T piece
    q=np.array([left[0],right[0],right[1],left[1]]); quads.append(Fpiece('T',i,q)); lab.append((i,-1,q))
    for k in range(Nf):
        l,r=ruling(i,us[k]*wi[i]),ruling(i,us[k+1]*wi[i]); q=np.array([l[0],r[0],r[1],l[1]]); quads.append(Fpiece('R',i,q)); lab.append((i,k,q))
Q=np.array(quads); NQ=len(Q); print('polyhedral pieces',NQ)
np.savez(f'CONTROLBAD_{name}_{sys.argv[2].replace("/","_")}.npz',Q=Q,h=h,wi=wi,m=m,Nf=Nf)
# centreline & boundary
def polyF(path): return np.concatenate(path)
core=[];bd=[]
for (i,k,q),P in zip(lab,Q):
    # centre: y=b/2 ; intersect left ruling at mid
    core.append((P[0]+P[3])/2)   # midpoint of left ruling: y=b/2 exactly since ruling from ylo to yhi
bd=[P[0] for P in Q]+[P[3] for P in Q]   # going round once on ylo, then g maps ylo->yhi
core=np.array(core);bd=np.array(bd)
# continuity
print('closure gaps',max(np.abs(Q[k][1]-Q[k+1][0]).max() for k in range(NQ-1)),np.abs(Q[-1][1]-Q[0][3]).max(),np.abs(Q[-1][2]-Q[0][0]).max())
ell=lambda P:np.linalg.norm(np.roll(P,-1,0)-P,axis=1).sum()
print('core length/width',ell(core),2*H,'ratio (inscribed polygon)',ell(core)/(2*H),'boundary length/2',ell(bd)/2)
def gauss(K,J):
    a=K[:,None];b=np.roll(K,-1,0)[:,None];c=J[None];e=np.roll(J,-1,0)[None]
    A_=a-c;B_=a-e;C_=b-e;D_=b-c
    def tri(x,y,zv):
        num=np.einsum('ijk,ijk->ij',x,np.cross(y,zv)); nx,ny,nz=[np.linalg.norm(v,axis=2) for v in(x,y,zv)]
        den=nx*ny*nz+(x*y).sum(2)*nz+(y*zv).sum(2)*nx+(zv*x).sum(2)*ny; return 2*np.arctan2(num,den)
    return (tri(A_,B_,C_)+tri(A_,C_,D_)).sum()/(4*np.pi)
print('(f) Gauss linking centreline/boundary',gauss(core,bd))
KF=[tuple(Fr(float(x)) for x in p) for p in core[::max(1,Nf//12)]] if False else None
