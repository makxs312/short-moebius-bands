# Unknottedness: exact projection -> diagram; Alexander polynomial + crossing count (<=10 crossings and Alexander=1 => unknot, <=2 crossings => unknot)
from core import *
import random,sympy as sp
t=sp.symbols('t')
def diagram(K,w):
    pr=lambda p:(p[0]-w[0]*p[2],p[1]-w[1]*p[2])   # projection along (w0,w1,1); height = z
    P=[pr(p) for p in K];N=len(K);X=[]
    for i in range(N):
        for j in range(i+1,N):
            a,b,c,d=P[i],P[(i+1)%N],P[j],P[(j+1)%N]
            if j==i+1 or (i==0 and j==N-1):
                if cr(sub(b,a),sub(d,c))==0: raise ValueError('collinear adj')
                continue
            o=[orient(a,b,c),orient(a,b,d),orient(c,d,a),orient(c,d,b)]
            if 0 in o: raise ValueError('nongeneric')
            if o[0]*o[1]<0 and o[2]*o[3]<0:
                s=o[2]/(o[2]-o[3]); u=o[0]/(o[0]-o[1])
                zi=K[i][2]+s*(K[(i+1)%N][2]-K[i][2]); zj=K[j][2]+u*(K[(j+1)%N][2]-K[j][2])
                assert zi!=zj
                X.append((i,s,j,u,zi>zj,sg(cr(sub(b,a),sub(d,c)))))
    pts=[(x[0],x[1]) for x in X]+[(x[2],x[3]) for x in X]
    assert len(set(pts))==len(pts)
    return X
def alexander(X):
    n=len(X)
    if n<=1: return [1]
    ev=[]
    for k,(i,s,j,u,over,sgn) in enumerate(X):
        ev.append((i,s,k,over)); ev.append((j,u,k,not over))
    ev.sort()
    arc=0;ov={};uin={};uout={}
    for (_,_,k,o) in ev:
        if o: ov[k]=arc
        else: uin[k]=arc;arc=(arc+1)%n;uout[k]=arc
    def mat(tv):
        M=[[Fr(0)]*n for _ in range(n)]
        for k in range(n):
            s=X[k][5]*(1 if X[k][4] else -1)
            a,b=(uin[k],uout[k]) if s>0 else (uout[k],uin[k])
            M[k][ov[k]]+=1-tv; M[k][a]+=-1; M[k][b]+=tv
        return [r[:n-1] for r in M[:n-1]]
    def det(M):
        M=[r[:] for r in M];N=len(M);D=Fr(1)
        for c in range(N):
            p=next((r for r in range(c,N) if M[r][c]!=0),None)
            if p is None:return Fr(0)
            if p!=c:M[c],M[p]=M[p],M[c];D=-D
            D*=M[c][c]
            for r in range(c+1,N):
                if M[r][c]!=0:
                    f=M[r][c]/M[c][c]
                    M[r]=[x-f*y for x,y in zip(M[r],M[c])]
        return D
    vals=[(Fr(v),det(mat(Fr(v)))) for v in range(2,n+3)]     # degree <= n-1, n+1 points
    # Newton interpolation -> coefficients
    xs=[v for v,_ in vals];cf=[y for _,y in vals]
    for k in range(1,len(xs)):
        for r in range(len(xs)-1,k-1,-1): cf[r]=(cf[r]-cf[r-1])/(xs[r]-xs[r-k])
    pol=[Fr(0)]
    for k in range(len(xs)-1,-1,-1):
        pol=[Fr(0)]+pol; 
        for r in range(len(pol)-1): pol[r]-=xs[k]*pol[r+1]
        pol[0]+=cf[k]
    while pol and pol[-1]==0:pol.pop()
    while pol and pol[0]==0:pol.pop(0)
    if pol and pol[-1]<0:pol=[-x for x in pol]
    return [int(x) for x in pol[::-1]]
def study(name,K,tries=250,scale=Fr(1)):
    random.seed(11);best=None
    rng=[Fr(random.randint(-2000,2000),1009) for _ in range(2)]
    for k in range(tries):
        s=random.choice([Fr(1,50),Fr(1,5),Fr(1),Fr(3)])
        w=(s*Fr(random.randint(-1000,1000),1009),s*Fr(random.randint(-1000,1000),1013))
        try:X=diagram(K,w)
        except ValueError:continue
        if best is None or len(X)<len(best[0]):best=(X,w)
    X0=None
    for w in ((Fr(1,1000),Fr(1,1700)),(Fr(1,3),Fr(-1,7))):
        try:
            X=diagram(K,w); print(name,'dir',w,'crossings',len(X),'Alexander',alexander(X))
        except ValueError as e: print(name,w,e)
    X,w=best;print(name,'min crossings',len(X),'dir',tuple(map(str,w)),'Alexander',alexander(X))
if __name__=='__main__':
    bands=[fromjson(b) for f in ('bands.json','bands_original.json') for b in json.load(open(D+f))]
    # controls: trefoil hexagon, figure-eight via torus/param polygon
    import math
    def poly(f,N):return [tuple(Fr(round(1000*c),1000) for c in f(2*math.pi*(k+.13)/N)) for k in range(N)]
    study('trefoil(control)',poly(lambda a:(math.sin(a)+2*math.sin(2*a),math.cos(a)-2*math.cos(2*a),-math.sin(3*a)),14))
    study('fig8(control)',poly(lambda a:((2+math.cos(2*a))*math.cos(3*a),(2+math.cos(2*a))*math.sin(3*a),math.sin(4*a)),30))
    study('T(2,5)(control)',poly(lambda a:((2+math.cos(5*a))*math.cos(2*a),(2+math.cos(5*a))*math.sin(2*a),math.sin(5*a)),30))
    for b in bands:
        B=Band(b); study(b['name']+' core',B.core3()); 
    for b in bands[:3]:
        B=Band(b); study(b['name']+' BOUNDARY',B.boundary3(),tries=60)
