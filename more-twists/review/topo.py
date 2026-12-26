from band import *
import math, itertools
def gauss(A,B):
    """Gauss linking integral of closed polygons, closed form (float)"""
    tot=0.0
    A=[tuple(map(float,p)) for p in A];B=[tuple(map(float,p)) for p in B]
    def tri(a,b,c):
        na,nb,nc=(math.sqrt(dot(v,v)) for v in (a,b,c))
        return 2*math.atan2(dot(a,cr3(b,c)),na*nb*nc+dot(a,b)*nc+dot(b,c)*na+dot(c,a)*nb)
    for i in range(len(A)):
        a0,a1=A[i],A[(i+1)%len(A)]
        for j in range(len(B)):
            b0,b1=B[j],B[(j+1)%len(B)]
            r=[sub(b0,a0),sub(b0,a1),sub(b1,a1),sub(b1,a0)]
            tot+=tri(r[0],r[1],r[2])+tri(r[0],r[2],r[3])
    return tot/(4*math.pi)
def proj(P,M): return [tuple(dot(r,p) for r in M) for p in P]
GEN=((F(1),F(3,17),F(5,83)),(F(-2,19),F(1),F(7,71)),(F(1,13),F(-1,11),F(1)))   # generic linear map, det>0
GEN2=((F(1),F(-5,7),F(3,11)),(F(4,9),F(1),F(-6,13)),(F(1,5),F(2,3),F(1)))
def crossings(A,B,same=False):
    """exact signed crossings: list (i,s,j,t,sign,a_over)"""
    out=[]
    for i in range(len(A)):
        a0,a1=A[i],A[(i+1)%len(A)]; u=sub(a1,a0)
        for j in range(len(B)):
            if same and (j<=i or j==i+1 or (i==0 and j==len(A)-1)): continue
            b0,b1=B[j],B[(j+1)%len(B)]; v=sub(b1,b0); w=sub(b0,a0)
            D=cr2(u,v)
            if D==0:
                if cr2(w,u)!=0: continue
                raise ValueError('collinear projection')
            s=cr2(w,v)/D; t=cr2(w,u)/D
            if s in (0,1) or t in (0,1): 
                if 0<=s<=1 and 0<=t<=1: raise ValueError('nongeneric')
            if 0<s<1 and 0<t<1:
                za=a0[2]+s*u[2]; zb=b0[2]+t*v[2]
                assert za!=zb
                ov=za>zb
                sg=1 if D>0 else -1
                out.append((i,s,j,t,sg if ov else -sg,ov))
    return out
def linking(A,B): return F(sum(c[4] for c in crossings(A,B)),2)
def alexander(P):
    """Alexander polynomial evaluated exactly: returns sympy poly up to units via integer matrix"""
    import sympy as sp
    cs=crossings(P,P,True); n=len(cs)
    if n==0: return sp.Integer(1),0
    # order all passages; arcs change at underpasses
    ev=[]
    for k,(i,s,j,t,sg,ov) in enumerate(cs):
        ev.append((i,s,k,ov)); ev.append((j,t,k,not ov))
    ev.sort(key=lambda e:(e[0],e[1]))
    arc=0; over={};uin={};uout={}
    for (i,s,k,o) in ev:
        if o: over[k]=arc
        else: uin[k]=arc; arc=(arc+1)%n; uout[k]=arc
    t=sp.symbols('t')
    M=sp.zeros(n,n)
    for k,c in enumerate(cs):
        if c[4]>0: a,b=uin[k],uout[k]
        else: a,b=uout[k],uin[k]
        # relation (1-t) over + t a - b
        M[k,over[k]]+=1-t; M[k,a]+=t; M[k,b]+=-1
    from sympy.polys.matrices import DomainMatrix
    dm=DomainMatrix.from_Matrix(M[:n-1,:n-1]).convert_to(sp.ZZ[t]) if n>1 else None
    det=sp.Integer(1) if n==1 else sp.factor(dm.charpoly()[-1]*(-1)**(n-1)) if False else None
    if det is None:
        det=sp.factor(sp.ZZ[t].to_sympy(dm.convert_to(sp.QQ.frac_field(t)).det().numer)) if False else sp.factor(dm.convert_to(sp.QQ.frac_field(t)).to_field().det() if False else sp.expand(sp.Matrix(M[:n-1,:n-1]).det(method='berkowitz')))
    return det,n
def alex_num(P):
    """fast: evaluate minor at several integer t exactly, check it is +-t^k"""
    cs=crossings(P,P,True); n=len(cs)
    ev=[]
    for k,(i,s,j,t,sg,ov) in enumerate(cs):
        ev.append((i,s,k,ov)); ev.append((j,t,k,not ov))
    ev.sort(key=lambda e:(e[0],e[1]))
    arc=0; over={};uin={};uout={}
    for (i,s,k,o) in ev:
        if o: over[k]=arc
        else: uin[k]=arc; arc=(arc+1)%n; uout[k]=arc
    res=[]
    for t in (-1,2,3,5,7):
        M=[[F(0)]*n for _ in range(n)]
        for k,c in enumerate(cs):
            a,b=(uin[k],uout[k]) if c[4]>0 else (uout[k],uin[k])
            M[k][over[k]]+=1-t; M[k][a]+=t; M[k][b]-=1
        M=[r[:n-1] for r in M[:n-1]]
        det=F(1); N=n-1
        for c in range(N):
            p=next((r for r in range(c,N) if M[r][c]!=0),None)
            if p is None: det=F(0);break
            if p!=c: M[c],M[p]=M[p],M[c]; det=-det
            det*=M[c][c]
            for r in range(c+1,N):
                if M[r][c]!=0:
                    q=M[r][c]/M[c][c]
                    M[r]=[x-q*y for x,y in zip(M[r],M[c])]
        res.append((t,det))
    writhe=sum(c[4] for c in cs)
    return res,n,writhe
def isunit(t,det):
    det=abs(det)
    if t==-1: return det==1
    if det==0: return False
    while det>1: det/=t
    while det<1: det*=t
    return det==1
def seg_tri_closed(p,q,T):
    """does closed segment pq meet closed triangle T? exact. Degenerate triangle -> raise"""
    a,b,c=T; n=cr3(sub(b,a),sub(c,a))
    if n==(0,0,0): raise ValueError('degenerate triangle')
    sp,sq=dot(n,sub(p,a)),dot(n,sub(q,a))
    if (sp>0 and sq>0) or (sp<0 and sq<0): return False
    k=max(range(3),key=lambda r:abs(n[r])); ax=[r for r in range(3) if r!=k]
    pr=lambda v:(v[ax[0]],v[ax[1]])
    A,B,C=pr(a),pr(b),pr(c)
    if cr2(sub(B,A),sub(C,A))<0: B,C=C,B
    if sp==0 and sq==0:
        P,Q=pr(p),pr(q)
        lo,hi=F(0),F(1)
        for u,v in ((A,B),(B,C),(C,A)):
            e=sub(v,u); x,y=cr2(e,sub(P,u)),cr2(e,sub(Q,u))
            # x+(y-x)s>=0
            d=y-x
            if d==0:
                if x<0: return False
            elif d>0: lo=max(lo,-x/d)
            else: hi=min(hi,-x/d)
        return lo<=hi
    s=sp/(sp-sq); X=pr(add(p,mul(s,sub(q,p))))
    return all(cr2(sub(v,u),sub(X,u))>=0 for u,v in ((A,B),(B,C),(C,A)))
def move_ok(P,i):
    n=len(P); a,b,c=P[i-1],P[i],P[(i+1)%n]
    nn=cr3(sub(b,a),sub(c,a))
    if nn==(0,0,0):
        # collinear: allowed if b lies between a and c
        return dot(sub(b,a),sub(c,b))>0
    for k in range(n):
        if k in ((i-1)%n,i%n): continue
        p,q=P[k],P[(k+1)%n]
        if k==(i+1)%n:   # edge starting at c: must meet the triangle only in c
            if n==3: continue
            # shrink: check edge minus c. Meets triangle elsewhere?
            if meets_only_at(p,q,(a,b,c),p) : continue
            return False
        if (k+1)%n==(i-1)%n:
            if meets_only_at(q,p,(a,b,c),q): continue
            return False
        if seg_tri_closed(p,q,(a,b,c)): return False
    return True
def meets_only_at(p,q,T,v):
    """segment p->q starts at vertex v=p of T; meets T only in p?"""
    a,b,c=T; n=cr3(sub(b,a),sub(c,a)); s=dot(n,sub(q,p))
    if s!=0: return True
    # coplanar: direction q-p must not point into the closed cone at p
    o=[x for x in T if x!=p]; u,w=sub(o[0],p),sub(o[1],p); d=sub(q,p)
    k=max(range(3),key=lambda r:abs(n[r])); ax=[r for r in range(3) if r!=k]
    pr=lambda v:(v[ax[0]],v[ax[1]])
    u,w,d=pr(u),pr(w),pr(d); D=cr2(u,w)
    al,be=cr2(d,w)/D,cr2(u,d)/D
    return not(al>=0 and be>=0)
def greedy(P,rev=False):
    P=list(P); mv=0
    while len(P)>3:
        r=range(len(P)-1,-1,-1) if rev else range(len(P))
        for i in r:
            if move_ok(P,i): P.pop(i); mv+=1; break
        else: return False,len(P)
    return True,mv
