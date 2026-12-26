import sys,json,random
import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..'))
import verify as v
from fractions import Fraction as Q
import os; D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','')
bs=json.load(open(D+'bands.json'))+json.load(open(D+'bands_original.json'))
# degenerate triangles in moves?
for b in bs:
    r=v.verify(b['t'],b['flip'],b['L'],b['order'],b['moves']); K=list(r['core']);deg=0
    for k in b['moves']:
        a_,b_,c_=K[k-1],K[k],K[(k+1)%len(K)]
        if not any(v.cross(v.sub(b_,a_),v.sub(c_,b_))):deg+=1
        del K[k]
    print(b['name'],'degenerate moves',deg)
# is triangle_free sound? brute force against exact triangle/segment intersection test
def tri_seg_hit(T,p,q):
    a,b,c=T;n=v.cross(v.sub(b,a),v.sub(c,a));hp,hq=v.dot(n,v.sub(p,a)),v.dot(n,v.sub(q,a))
    if hp*hq>0:return False
    if hp==hq==0: # coplanar: project
        k=max(range(3),key=lambda i:abs(n[i]));pr=lambda x:tuple(x[i] for i in range(3) if i!=k)
        A=[pr(x) for x in T];P,R=pr(p),pr(q)
        o=lambda a,b,c:v.det(v.sub(b,a),v.sub(c,a))
        s=[o(A[i],A[(i+1)%3],P) for i in range(3)]
        if all(x>=0 for x in s) or all(x<=0 for x in s):return True
        def on(a,b,c):return o(a,b,c)==0 and min(a[0],b[0])<=c[0]<=max(a[0],b[0]) and min(a[1],b[1])<=c[1]<=max(a[1],b[1])
        for i in range(3):
            a_,b_=A[i],A[(i+1)%3]
            if o(a_,b_,P)*o(a_,b_,R)<0 and o(P,R,a_)*o(P,R,b_)<0:return True
            if on(a_,b_,P) or on(a_,b_,R) or on(P,R,a_) or on(P,R,b_):return True
        return False
    t=hp/(hp-hq);x=v.add(p,v.mul(t,v.sub(q,p)))
    s=[v.dot(n,v.cross(v.sub(T[(i+1)%3],T[i]),v.sub(x,T[i]))) for i in range(3)]
    return all(y>=0 for y in s)
random.seed(3);fp=ok=fn=0
for it in range(4000):
    N=random.randint(5,7);R=random.choice([2,3,6]);K=[tuple(Q(random.randint(-R,R)) for _ in range(3)) for _ in range(N)]
    if len(set(K))<N:continue
    k=random.randrange(N);T=(K[k-1],K[k],K[(k+1)%N]);
    if not any(v.cross(v.sub(T[1],T[0]),v.sub(T[2],T[1]))):continue
    free=True
    for j in range(N):
        if j in((k-1)%N,k):continue
        p,q=K[j],K[(j+1)%N]
        if j==(k+1)%N: # shares c: test segment minus c
            q2=v.sub(q,p); hit=any(tri_seg_hit(T,v.add(p,v.mul(Q(1,10**6),q2)),q) for _ in (0,))
        elif j==(k-2)%N:
            q2=v.sub(p,q); hit=tri_seg_hit(T,p,v.add(q,v.mul(Q(1,10**6),q2)))
        else: hit=tri_seg_hit(T,p,q)
        if hit:free=False;break
    r=v.triangle_free(K,k)
    ok+=r==free; fp+=r and not free; fn+=(not r) and free
print('triangle_free vs brute force: agree',ok,'UNSOUND accepts',fp,'over-cautious',fn)
# re-verify moves of bands with brute-force test
for b in bs:
    K=list(v.verify(b['t'],b['flip'],b['L'],b['order'],b['moves'])['core']);good=True
    for k in b['moves']:
        N=len(K);T=(K[k-1],K[k],K[(k+1)%N])
        if any(v.cross(v.sub(T[1],T[0]),v.sub(T[2],T[1]))):
            for j in range(N):
                if j in((k-1)%N,k):continue
                p,q=K[j],K[(j+1)%N]
                if j==(k+1)%N:p=v.add(p,v.mul(Q(1,10**9),v.sub(q,p)))
                if j==(k-2)%N:q=v.add(q,v.mul(Q(1,10**9),v.sub(p,q)))
                if N>3 and tri_seg_hit(T,p,q):good=False
        del K[k]
    print(b['name'],'moves ok by brute force',good)
# mutation: which conditions ever reject? try all layer orders for THREE
from itertools import permutations
from collections import Counter
b=bs[0];C=Counter()
for o in permutations(range(5)):
    try:r=v.verify(b['t'],b['flip'],b['L'],list(o));C['ok lk=%d'%abs(r['lk'])]+=1
    except v.Bad as e:C[str(e)[:3]]+=1
print('THREE all 120 orders',dict(C))
