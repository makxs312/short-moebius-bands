import sys,numpy as np
from unknot import *
name=sys.argv[1]; f=np.load(f'smooth_{name}_1_2000.npz');Q=f['Q'];N=len(Q);st=10
Nf=int(f['Nf']);keep=[k for k in range(N) if (k%(Nf+1)==0) or ((k%(Nf+1)-1)%st==0)]
q=lambda p:tuple(Fr(float(x)) for x in p)
S=lambda p:(p[0],p[1],p[2]*1000)  # affine stretch of z (orientation preserving), only to avoid tiny numbers
core=[S(q((Q[k][0]+Q[k][3])/2)) for k in keep]; bd=[S(q(Q[k][0])) for k in keep]+[S(q(Q[k][3])) for k in keep]
def linkproj(K,J,w):
    pr=lambda p:(p[0]-w[0]*p[2],p[1]-w[1]*p[2]); P=list(map(pr,K));R=list(map(pr,J));tot=0;over=0
    for i in range(len(P)):
        a,b=P[i],P[(i+1)%len(P)]
        for j in range(len(R)):
            c,d=R[j],R[(j+1)%len(R)]
            if max(c[0],d[0])<min(a[0],b[0]) or max(a[0],b[0])<min(c[0],d[0]): continue
            o=[orient(a,b,c),orient(a,b,d),orient(c,d,a),orient(c,d,b)]; assert 0 not in o
            if o[0]*o[1]<0 and o[2]*o[3]<0:
                s=o[2]/(o[2]-o[3]);u=o[0]/(o[0]-o[1]); zi=K[i][2]+s*(K[(i+1)%len(K)][2]-K[i][2]);zj=J[j][2]+u*(J[(j+1)%len(J)][2]-J[j][2]);assert zi!=zj
                x=sg(cr(sub(b,a),sub(d,c)))*(1 if zi>zj else -1); tot+=x; over+= x if zi>zj else 0
    assert tot%2==0; return tot//2,over
print(name,'exact lk of inscribed polygons of smooth band',[linkproj(core,bd,w) for w in ((Fr(1,1000),Fr(1,1700)),(Fr(1,31),Fr(-1,47)))])
X=diagram(core,(Fr(1,1000),Fr(1,1700))); print(name,'centreline crossings',len(X),'Alexander',alexander(X))
X=diagram(bd,(Fr(1,1000),Fr(1,1700))); print(name,'boundary crossings',len(X))
