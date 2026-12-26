import mpmath as mp
mp.mp.dps=60
from band import *
from ten import data,layers
z={p:12-k for k,p in enumerate(layers)}
def ok(t):
    d,L=data(t,mp.sqrt(2)); fo=Folding(d,L); m=12; half=mp.mpf(1)/2
    if not all(fo.end[i][k]>fo.start[i][k] for i in range(m) for k in (0,1)) or min(L)<=0: return False,None
    quad=lambda q:[fo.pt(q,fo.start[q][0],-half),fo.pt(q,fo.end[q][0],-half),fo.pt(q,fo.end[q][1],half),fo.pt(q,fo.start[q][1],half)]
    worst=None
    for i in range(m):
        c=[fo.pt(i,fo.end[i][0],-half),fo.pt(i,fo.end[i][1],half)]; lo,hi=sorted((z[i],z[(i+1)%m]))
        for q in range(m):
            if lo<z[q]<hi:
                Q=quad(q); best=mp.mpf(-1)
                for X in (c,Q):
                    for a in range(len(X)):
                        e=sub(X[(a+1)%len(X)],X[a]); n=mp.sqrt(dot(e,e))
                        for ax in [turn(e)]+([e] if len(X)==2 else []):
                            for s in (1,-1):
                                g=min(s*dot(ax,p) for p in Q)-max(s*dot(ax,p) for p in c); best=max(best,g/n)
                if best<=0: return False,(i,q)
                worst=best if worst is None else min(worst,best)
    return True,worst
last=None
for k in range(0,121):
    t=mp.mpf(10)**(-mp.mpf(k)/15); r=ok(t)
    if r[0]!=last: print('t=%s'%mp.nstr(t,4),'(0)&(a):',r[0],r[1] if not r[0] else 'gap/t=%s'%mp.nstr(r[1]/t,4)); last=r[0]
print('smallest t on grid',mp.nstr(t,3),'gap/t',mp.nstr(r[1]/t,5))
