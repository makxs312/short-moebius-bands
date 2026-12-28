"""Folded ribbons (width 1): layer orders, the explicit lift to space, and the
lazy curve (Section 5 of the paper).  Pure Python, floating point.

A ribbon is a closed polygon V[0..n-1] in the plane (core) plus a sign matrix
eps[f][g] = +1 if face f lies above face g (0 if they do not overlap).
Face k is the piece of ribbon along the edge V[k]V[k+1]; fold k is at V[k].
"""
import math, itertools
TOL=1e-9
def J(a): return (-a[1],a[0])
def dot(a,b): return a[0]*b[0]+a[1]*b[1]
def lin(a,b,t): return (a[0]+t*b[0],a[1]+t*b[1])
def unit(a): l=math.hypot(*a); return (a[0]/l,a[1]/l)
def clip(poly,p,nrm,off=0.):
    """part of a convex polygon with nrm.(x-p) >= off"""
    out=[]; m=len(poly)
    for i in range(m):
        a,b=poly[i],poly[(i+1)%m]; da=dot(nrm,lin(a,p,-1))-off; db=dot(nrm,lin(b,p,-1))-off
        if da>=0: out.append(a)
        if da*db<0: out.append(lin(a,lin(b,a,-1),da/(da-db)))
    return out
def area(P): return abs(sum(P[i][0]*P[i-1][1]-P[i][1]*P[i-1][0] for i in range(len(P))))/2 if len(P)>2 else 0.
class Ribbon:
    def __init__(R,V,eta=.02,delta=1e-3):
        n=R.n=len(V); R.V=V; R.eta=eta
        E=[lin(V[(k+1)%n],V[k],-1) for k in range(n)]; R.len=[math.hypot(*e) for e in E]; R.d=[unit(e) for e in E]
        R.L=sum(R.len); R.s=[sum(R.len[:k]) for k in range(n+1)]
        R.kap=[(-1)**k for k in range(n)]; R.m=[]; R.N=[]
        for k in range(n):
            a,b=R.d[k-1],R.d[k]; q=(a[0]+b[0],a[1]+b[1]); m=unit(q) if math.hypot(*q)>1e-7 else J(b)
            N=J(m); N=N if dot(N,b)>0 else (-N[0],-N[1]); R.m.append(m); R.N.append(N)
        R.cot=[]
        for k in range(n):                      # cot of the fold angle seen from face k: start, end
            c=[]
            for m in (R.m[k],R.m[(k+1)%n]):
                x,y=dot(m,R.d[k]),R.kap[k]*dot(m,J(R.d[k])); c.append(x/y)
            R.cot.append(c)
            assert min(R.len[k]+h*(c[1]-c[0]) for h in (.5,-.5))>1e-6, 'fold lines meet'
        R.face=[R.poly(k,.5) for k in range(n)]
        R.edges=[[(p,unit(J(lin(q,p,-1)))) for p,q in zip(P,P[1:]+P[:1])] for P in R.face]
        for k in range(n):                      # inward unit normals
            c=(sum(p[0] for p in R.face[k])/4,sum(p[1] for p in R.face[k])/4)
            R.edges[k]=[(p,u if dot(u,lin(c,p,-1))>0 else (-u[0],-u[1])) for p,u in R.edges[k]]
        R.over=[[f!=g and area(R.cap(f,g))>1e-7 for g in range(n)] for f in range(n)]
        R.delta0=delta; R.delta=[delta]*n
    def F(R,k,S,t): return lin(lin(R.V[k],R.d[k],S-R.s[k]),J(R.d[k]),R.kap[k]*t)
    def poly(R,k,h):
        a,b=R.s[k],R.s[k+1]; c,e=R.cot[k]
        return [R.F(k,a-h*c,-h),R.F(k,b-h*e,-h),R.F(k,b+h*e,h),R.F(k,a+h*c,h)]
    def cap(R,f,g,P=None):
        P=P or R.face[f]
        for p,u in R.edges[g]: P=clip(P,p,u)
        return P
    def dist(R,g,x): return min(dot(u,lin(x,p,-1)) for p,u in R.edges[g])   # >0 inside face g
    # ---- conditions on a layer order
    def cycles(R):
        """triples of faces with a common interior point"""
        return [(f,g,h) for f,g,h in itertools.combinations(range(R.n),3) if R.over[f][g] and R.over[g][h] and R.over[f][h]
                and area(R.cap(f,h,R.cap(f,g)))>1e-7]
    def tortillas(R):
        """(fold k, face g): the interior of g meets the open fold line"""
        out=[]
        for k in range(R.n):
            c=R.cot[k][0]; a,b=R.F(k,R.s[k]-.5*c,-.5),R.F(k,R.s[k]+.5*c,.5); D=lin(b,a,-1)
            for g in range(R.n):
                if g in (k,(k-1)%R.n): continue
                lo,hi=0.,1.
                for p,u in R.edges[g]:
                    x=dot(u,lin(a,p,-1))-1e-7; y=dot(u,D)
                    if abs(y)<1e-10:
                        if x<=0: hi=-1
                    elif y>0: lo=max(lo,-x/y)
                    else: hi=min(hi,-x/y)
                if hi-lo>1e-7: out.append((k,g))
        return out
    def tacos(R):
        """pairs of folds on the same line, on the same side, with overlapping images"""
        out=[]
        for i,j in itertools.combinations(range(R.n),2):
            w=lin(R.V[j],R.V[i],-1)
            if abs(dot(w,R.N[i]))<1e-7 and dot(R.N[i],R.N[j])>1-1e-9:
                hi=.5*math.hypot(1,R.cot[i][0]); hj=.5*math.hypot(1,R.cot[j][0]); c=dot(w,R.m[i])
                if min(hi,c+hj)-max(-hi,c-hj)>1e-7: out.append((i,j))
        return out
    def allowed(R,eps):
        n=R.n
        for f,g,h in R.cycles():
            if eps[f][g]==eps[g][h]==eps[h][f]: return False
        if any(eps[k-1][g]!=eps[k][g] for k,g in R.tortillas()): return False
        for i,j in R.tacos():
            q=[eps[a][b] for a in (i-1,i) for b in (j-1,j)]
            if q[0]*q[1]*q[2]*q[3]<0: return False     # interleaved = odd number of signs
        return True
    def set_order(R,eps):
        assert R.allowed(eps); R.eps=eps; n=R.n; inside={i:[] for i in range(n)}
        for i,j in R.tacos():
            for a,b in ((i,j),(j,i)):                  # a inside b: faces of a between those of b
                if eps[a][b-1]==-eps[a][b] and eps[a-1][b-1]==-eps[a-1][b]: inside[a].append(b)
        def depth(a): return 1+max([depth(b) for b in inside[a]],default=0)
        R.delta=[R.delta0*(1+(depth(k)-1)/(n+1)) for k in range(n)]
    # ---- the lift  Psi = (F_delta, z)
    def z(R,f,x): return sum(e*max(0.,R.dist(g,x)) for g,e in enumerate(R.eps[f]) if e)
    def in_cut_face(R,g,x):
        """x in P_g = F(narrowed face g without its two collars)"""
        if any(dot(R.N[k],lin(x,R.V[k],-1))<R.delta[k]-1e-12 for k in (g,(g+1)%R.n)): return False
        t=dot(lin(x,R.V[g],-1),J(R.d[g])); return abs(t)<=(1-R.eta)/2+1e-12
    def check_embedding(R,rng,trials):
        """smallest vertical gap at random points; must be > 0.  Sheets: signed by eps, so
        a pair in the wrong order counts as negative.  Walls: distance to other sheets and walls"""
        gap=9.; h=(1-R.eta)/2
        for _ in range(trials):
            k=rng.randrange(R.n); a=[]
            if rng.random()<.6:                        # a point of the wall over fold k
                t=rng.uniform(-h,h); x=lin(R.F(k,R.s[k]+t*R.cot[k][0],t),R.N[k],R.delta[k])
            else:
                S,t=rng.uniform(R.s[k]-1,R.s[k+1]+1),rng.uniform(-h,h); x=R.F(k,S,t)
                if not R.in_cut_face(k,x): continue
            fs=[g for g in range(R.n) if R.in_cut_face(g,x)]
            for f,g in itertools.combinations(fs,2): gap=min(gap,R.eps[f][g]*(R.z(f,x)-R.z(g,x)))
            I=[(R.z(g,x),)*2 for g in fs]; used=set()
            for j in range(R.n):                       # walls through x
                if abs(dot(R.N[j],lin(x,R.V[j],-1))-R.delta[j])<1e-12 and {(j-1)%R.n,j}<=set(fs):
                    zz=sorted((R.z(j-1 if j else R.n-1,x),R.z(j,x))); gap=min(gap,zz[1]-zz[0]); used|={(j-1)%R.n,j}; I.append(tuple(zz))
            I=[(R.z(g,x),)*2 for g in fs if g not in used]+[q for q in I if q[0]!=q[1]]; I.sort()
            for p,q in zip(I,I[1:]): gap=min(gap,q[0]-p[1])
        return gap
    # ---- curves crossing every bend once
    def bends(R,step):
        out=[]
        for k in range(R.n):
            m=max(2,math.ceil(R.len[k]/step)); c,e=R.cot[k]
            out+=[(k,R.s[k]+R.len[k]*i/m,c+(e-c)*i/m) for i in range(m+1)]
        return out
    def lazy(R,B,v,h=None):
        """periodic lazy curve in the tube |t|<=h. Returns heights and cyclic number of maxima"""
        h=h or (1-R.eta)/2*.9; lo=[];hi=[]
        for k,s,c in B:
            b=dot(v,R.F(k,s,0)); w=h*abs(dot(v,R.d[k])*c+R.kap[k]*dot(v,J(R.d[k]))); lo.append(b-w); hi.append(b+w)
        g=lo[0]
        for a,b in zip(lo,hi): g=min(max(g,a),b)
        G=[]; dirs=[]
        for a,b in zip(lo,hi):
            q=min(max(g,a),b)
            if abs(q-g)>1e-12: dirs.append(q>g)
            g=q; G.append(g)
        return G,sum(dirs[i-1] and not dirs[i] for i in range(len(dirs)))
    def kinks(R,f,a,b):
        """parameters in (0,1) where z_f is not affine on the segment ab"""
        D=lin(b,a,-1); T=set()
        for g,e in enumerate(R.eps[f]):
            if not e: continue
            L=[(dot(u,lin(a,p,-1)),dot(u,D)) for p,u in R.edges[g]]
            for i,(x,y) in enumerate(L):
                for q,w in L[:i]+[(0.,0.)]:
                    if abs(y-w)>1e-13:
                        t=(q-x)/(y-w)
                        if 1e-9<t<1-1e-9 and abs(max(0.,x+t*y)-max(0.,min(q0+t*w0 for q0,w0 in L)))<1e-9: T.add(t)
        return sorted(T)
    def curve3d(R,B,G,v,scale=1.):
        """exact polygon Psi(c~) (z is piecewise affine; its kinks are vertices) for the
        curve c with heights G; c~ is c sheared in the collars.  Also returns the
        largest error of  v.Psi(c~) = prescribed height"""
        S=[]; out=[]; err=0
        for (k,s,c),g in zip(B,G):
            t=(g-dot(v,R.F(k,s,0)))/(dot(v,R.d[k])*c+R.kap[k]*dot(v,J(R.d[k]))); S.append((k,R.F(k,s+t*c,t),g))
        for (k,x,g),(k2,y,g2) in zip(S,S[1:]+S[:1]):
            if k!=k2:                                  # wall: from face k to face k2 over fold k2
                p=R.shear(k,x,v); err=max(err,abs(dot(v,p)-g)); out.append((p[0],p[1],scale*R.z(k,p))); continue
            cut=[0.,1.]
            for j in (k,(k+1)%R.n):                    # where the chord enters a collar
                a=dot(R.N[j],lin(x,R.V[j],-1))-R.delta[j]; b=dot(R.N[j],lin(y,R.V[j],-1))-R.delta[j]
                if a*b<0: cut.append(a/(a-b))
            cut.sort(); Q=[R.shear(k,lin(x,lin(y,x,-1),t),v) for t in cut]
            for t,p in zip(cut,Q): err=max(err,abs(dot(v,p)-g-t*(g2-g)))
            for p,q in zip(Q,Q[1:]):
                if math.hypot(q[0]-p[0],q[1]-p[1])<1e-12: continue
                for t in [0.]+R.kinks(k,p,q): w=lin(p,lin(q,p,-1),t); out.append((w[0],w[1],scale*R.z(k,w)))
        return out,err
    def shear(R,k,x,v):
        """F_delta on the collars, followed by the slide along the fold that keeps v.x"""
        for j in (k,(k+1)%R.n):
            a=dot(R.N[j],lin(x,R.V[j],-1)); D=R.delta[j]
            if a<D: x=lin(lin(x,R.N[j],D-a),R.m[j],-(D-a)*dot(v,R.N[j])/dot(v,R.m[j]))
        return x
    def core3d(R,scale=1.):
        B=R.bends(9.); v=(math.cos(.7345),math.sin(.7345)); G=[dot(v,R.F(k,s,0)) for k,s,c in B]
        return R.curve3d(B,G,v,scale)[0]
