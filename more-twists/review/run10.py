import time
from band import *
from ten import *
t0=time.time()
d,L=data(t,r2)
fo=Folding(d,L); m=12
print('closure series zero to order',K,all(x==Z for q in fo.closure for x in q.c),'(0)',all(fo.end[i][k]>fo.start[i][k] for i in range(m) for k in (0,1)),'L>0',all(x>0 for x in L))
print('sides (order, coeff):',[tuple((lambda x:(x[0],round(x[1],3)))((fo.end[i][k]-fo.start[i][k]).lead()) for k in (0,1)) for i in range(m)])
print('L0,L1 at t=0',L[0].ev(0),L[1].ev(0),2**.5/2)
z={p:12-k for k,p in enumerate(layers)}
def quad(q): return [fo.pt(q,fo.start[q][0],-H),fo.pt(q,fo.end[q][0],-H),fo.pt(q,fo.end[q][1],H),fo.pt(q,fo.start[q][1],H)]
def sep(P,Q):
    best=None
    for X in (P,Q):
        for i in range(len(X)):
            e=sub(X[(i+1)%len(X)],X[i])
            axes=[turn(e)]+([e] if len(X)==2 else [])
            for ax in axes:
                for s in (1,-1):
                    lo=[s*dot(ax,p) for p in P]; hi=[s*dot(ax,q) for q in Q]
                    try:
                        if all(u<v for u in lo for v in hi):
                            g=max((v-u).lead()[0] for u in lo for v in hi)
                            best=g if best is None else min(best,g)
                    except Und: pass
    return best
pairs=0;bad=[];orders={}
for i in range(m):
    c=[fo.pt(i,fo.end[i][0],-H),fo.pt(i,fo.end[i][1],H)]
    lo,hi=sorted((z[i],z[(i+1)%m]))
    for q in range(m):
        if lo<z[q]<hi:
            pairs+=1; g=sep(c,quad(q))
            if g is None: bad.append((i,q))
            else: orders[g]=orders.get(g,0)+1
print('(a) pairs',pairs,'bad',bad,'worst gap order (best axis)',orders)
print('lambda series (a+b sqrt2):',[(str(x),str(y)) for x,y in fo.lam.c[:3]],' printed: 2+2r, 43/2-9/2 r')
print('time',time.time()-t0)
