"""Floating-point stress test of Section 3 of the paper on random developable strips.

Strip data: psi(s) = cot(phi(s)) with |psi'| <= 2 (bends disjoint), phi = angle
between core line and bend; normal curvature k(s) of the core, arbitrary.  The
frame (T,N,nu) solves T'=k nu, N'=t nu, nu'=-kT-tN with t=-k*psi, so that the
bend direction u = cos(phi)T+sin(phi)N is a zero direction of the second
fundamental form.  The strip need not be embedded: everything tested here is local.

We measure the constants of Lemma 7 and the mean number of turns of the lazy
curve over random directions v (Section 4).  Argument 'mid': pieces of length
0.38 with the base point in the middle, as in the paper; without it: length 1/8
and any base point, as in the first version of the proof (constant 10).
Pure Python, no third-party packages.
"""
import math, random, sys
def dot(a,b): return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]
def add(a,b,t=1.): return (a[0]+t*b[0],a[1]+t*b[1],a[2]+t*b[2])
def mul(a,t): return (a[0]*t,a[1]*t,a[2]*t)
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def unit(a): return mul(a,1/math.sqrt(dot(a,a)))
def rot(v,ax,c,s):
    d=dot(v,ax); w=cross(ax,v)
    return tuple(v[i]*c+w[i]*s+ax[i]*d*(1-c) for i in range(3))
DELTA=1/8; R=1/3
BASE=lambda n:(0,n//2,n)      # base point s0: ends or midpoint of the piece
def strip(rng,n):
    """n small steps on [0,DELTA]; returns x_i,u_i,nu_i,psi_i"""
    ds=DELTA/n; mode=rng.randrange(5)
    psi=rng.choice((0.,rng.uniform(-3,3),rng.uniform(-.2,.2)))
    x=(0.,0.,0.);T=(1.,0.,0.);N=(0.,1.,0.);nu=(0.,0.,1.)
    out=[]; m=rng.choice((1,2,5,20)); amp=rng.choice((1,10,60,300))
    ph=[rng.uniform(0,6.3) for _ in range(4)]; slope=rng.choice((-2,2,0,1.))
    for i in range(n+1):
        phi=math.atan2(1.,psi); u=add(mul(T,math.cos(phi)),N,math.sin(phi))
        out.append((x,u,nu,psi))
        s=i/n
        if mode==0: d=slope
        elif mode==1: d=2*(1 if math.sin(6.283*m*s+ph[0])>0 else -1)
        elif mode==2: d=2*math.sin(6.283*m*s+ph[0])
        elif mode==3: d=rng.uniform(-2,2)
        else: d=0
        k=amp*(math.sin(6.283*rng.choice((m,))*s+ph[1]) if mode!=4 else (1 if int(s*2*m)%2 else -1))
        # a developable strip rolls about its bend: d nu = rotation about u
        # by angle k*ds/sin(phi) (normal curvature k along T)
        a=k*ds/math.sin(phi); c,sn=math.cos(a),math.sin(a)
        # move x along T, then rotate the frame about the axis u
        x=add(x,T,ds); T=unit(rot(T,u,c,-sn)); nu=rot(nu,u,c,-sn); nu=unit(add(nu,T,-dot(nu,T))); N=cross(nu,T)
        psi+=d*ds
    return out,ds
def analyse(S,ds,rng,dirs,i0=None):
    n=len(S)-1; i0=rng.choice(BASE(n)) if i0 is None else i0; x0,u0=S[i0][0],S[i0][1]
    y=[];U=[]; tau=0
    for x,u,nu,psi in S:
        c=dot(u,u0); t=-dot(add(x,x0,-1),u0)/c; tau=max(tau,abs(t))
        y.append(add(x,u,t)); U.append(mul(u,1/c))
    du=min(dot(s[1],u0) for s in S)
    ymax=kmax=0; ymin=9; par=0; Ly=0
    for i in range(n):
        dy=add(y[i+1],y[i],-1); dU=add(U[i+1],U[i],-1); l=math.sqrt(dot(dy,dy)); L=math.sqrt(dot(dU,dU))
        Ly+=l; ymax=max(ymax,l/ds); ymin=min(ymin,l/ds); kmax=max(kmax,L/l)
        cr=cross(dy,dU); par=max(par,math.sqrt(dot(cr,cr))/ds/ds)
    tot=0
    for _ in range(dirs):
        z=rng.uniform(-1,1); a=rng.uniform(0,2*math.pi); q=math.sqrt(1-z*z); v=(q*math.cos(a),q*math.sin(a),z)
        g=dot(y[0],v); last=0
        for yi,Ui in zip(y,U):
            h=dot(yi,v); w=R*abs(dot(Ui,v)); m=min(max(g,h-w),h+w)
            if abs(m-g)>1e-12:
                d=1 if m>g else -1
                if last and d!=last: tot+=1
                last=d
            g=m
    return tau,du,ymin,ymax,kmax,par,Ly,tot/dirs
if __name__=='__main__':
    seed=int(sys.argv[1]); count=int(sys.argv[2]); rng=random.Random(seed)
    if len(sys.argv)>3 and sys.argv[3]=='mid':      # variant with constant 4.4
        DELTA=.38; R=.2738; BASE=lambda n:(n//2,); c=1-DELTA**2/2; tb=DELTA/2/c
    else: c=31/32; tb=4/31
    yb=(1+2*tb)/c; mb=2*yb/(math.pi*R)
    W=[0,9,9,0,0]; k=0; top=[]
    for _ in range(count):
        n=rng.choice((400,800)); S,ds=strip(rng,n); i0=rng.choice(BASE(n)); r=analyse(S,ds,rng,250,i0)
        W=[max(W[0],r[0]),min(W[1],r[1]),min(W[2],r[2]),max(W[3],r[3]),max(W[4],r[4])]; k+=1
        top.append((r[7],k,S,ds,i0)); top.sort(key=lambda q:-q[0]); del top[4:]
    # the maximum over many noisy estimates is biased: re-estimate with fresh directions
    fresh=[analyse(S,ds,rng,8000,i0)[7]/DELTA for _,_,S,ds,i0 in top]
    print(f"piece {DELTA:.3f} seed {seed}: {k} strips | max|tau| {W[0]:.4f} <= {tb:.4f} | min u.u0 {W[1]:.4f} >= {c:.4f}"
          f" | |y'| in [{W[2]:.3f},{W[3]:.4f}] <= {yb:.4f} | max|k| {W[4]:.3f} <= {1/R:.3f}"
          f" | mean turns/length: screened {top[0][0]/DELTA:.3f}, re-estimated {max(fresh):.3f} <= {mb:.3f}")
