# Independent library: polygonal bands over flat foldings, from the definitions in Section 2.
from fractions import Fraction as F
import math
H=F(1,2)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def mul(s,a): return tuple(s*x for x in a)
def cr2(a,b): return a[0]*b[1]-a[1]*b[0]
def cr3(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def turn(d): return (-d[1],d[0])
class Folding:
    """d, L generic numbers (Fraction or mpf)."""
    def __init__(s,d,L,tol=0):
        s.m=m=len(d); s.d=d; s.L=L; s.n=[turn(x) for x in d]
        s.V=[(L[0]*0,L[0]*0)]
        for i in range(m): s.V.append(add(s.V[-1],mul(L[i],d[i])))
        s.closure=s.V[m]
        s.lam=sum(L)
        # x on the line y of piece i for start and end crease
        s.start=[];s.end=[]
        for i in range(m):
            for (nb,off,lst) in ((d[(i-1)%m],0,s.start),(d[(i+1)%m],L[i],s.end)):
                c=dot(nb,d[i]); e=dot(nb,s.n[i])
                # crease through (off,0), orthogonal to (c-1,e): x=off+e*y/(1-c)
                k=e/(1-c); lst.append((off-k/2,off+k/2))   # y=-1/2, y=+1/2
    def pt(s,i,x,y): return add(s.V[i],add(mul(x,s.d[i]),mul(y,s.n[i])))
    def cond0(s): return min(min(s.end[i][k]-s.start[i][k] for k in (0,1)) for i in range(s.m))
class Band:
    def __init__(s,fo,cuts,h):
        """cuts[i]: list of (x at y=-1/2, x at y=1/2). h: heights (right,left) of all segments in strip order."""
        s.fo=fo; m=fo.m; s.Q=[];s.piece=[];s.Q3=[];s.seg3=[]
        lines=[];  # all segments per piece incl start & end
        k=0; hs=[]
        for i in range(m):
            hs.append(h[k:k+len(cuts[i])+1]); k+=len(cuts[i])+1
        assert k==len(h)
        s.tile=True; s.planar=[]
        for i in range(m):
            xs=[fo.start[i]]+[tuple(c) for c in cuts[i]]+[fo.end[i]]
            hp=hs[(i-1)%m][-1]
            hh=[(hp[1],hp[0])]+[tuple(q) for q in hs[i]]   # right as seen from i-1 is left as seen from i
            for j in range(len(xs)-1):
                a,b=xs[j],xs[j+1]
                if not(b[0]>a[0] and b[1]>a[1]): s.tile=False
                q=[fo.pt(i,a[0],-H if isinstance(a[0],F) else -a[0]*0-0.5),]
                hy=H if isinstance(a[0],F) else fo.L[0]*0+0.5
                q=[fo.pt(i,a[0],-hy),fo.pt(i,b[0],-hy),fo.pt(i,b[1],hy),fo.pt(i,a[1],hy)]  # ccw
                z=[hh[j][0],hh[j+1][0],hh[j+1][1],hh[j][1]]
                P=[(p[0],p[1],w) for p,w in zip(q,z)]
                s.Q.append(q);s.Q3.append(P);s.piece.append(i)
                s.planar.append(dot(cr3(sub(P[1],P[0]),sub(P[2],P[0])),sub(P[3],P[0])))
        s.N=len(s.Q)
        # affine functions z = a x + b y + c
        s.f=[]
        for P in s.Q3:
            u,v=sub(P[1],P[0]),sub(P[2],P[0]); n=cr3(u,v)
            a,b=-n[0]/n[2],-n[1]/n[2]; s.f.append((a,b,P[0][2]-a*P[0][0]-b*P[0][1]))
        half=hy
        # core: midpoint of end side of part j ; boundary
        s.core=[mul(half,add(P[1],P[2])) for P in s.Q3]
        s.edgeR=[(P[0],P[1]) for P in s.Q3]; s.edgeL=[(P[3],P[2]) for P in s.Q3]
        s.bd=s.boundary()
    def val(s,j,p): a,b,c=s.f[j]; return a*p[0]+b*p[1]+c
    def boundary(s):
        """boundary components as closed polygons, oriented parallel to the core"""
        N=s.N; comps=[]; 
        def walk(side):
            out=[]; j=0
            cur=side
            while True:
                e=(s.edgeR if cur==0 else s.edgeL)[j]
                if out and False: pass
                out.append(e[0]); last=e[1]
                nj=(j+1)%N
                nxt=cur if s.piece[nj]==s.piece[j] and nj!=0 else (1-cur if s.piece[nj]!=s.piece[j] else cur)
                j=nj;cur=nxt
                if j==0:
                    if cur==side: break
                    
                    if len(out)>=2*N: break
            return out
        A=walk(0)
        if len(A)==2*N: return [A]
        return [A,walk(1)]
def clip(P,Q):
    """intersection of convex ccw polygons (exact)"""
    out=list(P)
    for i in range(len(Q)):
        a,b=Q[i],Q[(i+1)%len(Q)]; ab=sub(b,a)
        inp=out; out=[]
        if not inp: break
        for k in range(len(inp)):
            p,q=inp[k],inp[(k+1)%len(inp)]
            sp,sq=cr2(ab,sub(p,a)),cr2(ab,sub(q,a))
            if sp>=0: out.append(p)
            if (sp>0 and sq<0) or (sp<0 and sq>0):
                l=sp/(sp-sq); out.append(add(p,mul(l,sub(q,p))))
    r=[]
    for p in out:
        if not r or p!=r[-1]: r.append(p)
    if len(r)>1 and r[0]==r[-1]: r.pop()
    return r
def area2(P): return sum(cr2(P[i],P[(i+1)%len(P)]) for i in range(len(P)))
def embedded_exact(b):
    """exact test of (1): on Q_i cap Q_j the affine function f_i-f_j must have no zero, or only s_j. Returns list of failures and minimal gap"""
    bad=[];N=b.N;ov=0
    # crease reverse orientation in plane? polygons built ccw in own frame -> all ccw since frames are rotations
    for i in range(N):
        for j in range(i+1,N):
            c=clip(b.Q[i],b.Q[j])
            cons=(j==i+1) or (i==0 and j==N-1)
            if not c:
                if cons: bad.append((i,j,'consecutive but empty'))
                continue
            v=[b.val(i,p)-b.val(j,p) for p in c]
            if not cons:
                ov+=1
                if not(all(x>0 for x in v) or all(x<0 for x in v)): bad.append((i,j,[float(x) for x in v]))
            else:
                k=i if j==i+1 else j
                # common side s_k: end side of part k
                e=(b.Q[k][1],b.Q[k][2]); 
                if not(all(x>=0 for x in v) or all(x<=0 for x in v)): bad.append((i,j,'cons sign'))
                z=[p for p,x in zip(c,v) if x==0]
                if set(z)!=set(e): 
                    # a cut with equal functions, polygons meet only in the segment
                    if not (len(c)==2 and set(c)==set(e)): bad.append((i,j,'cons zero set',len(z),len(c)))
    return bad,ov
