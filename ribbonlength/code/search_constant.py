"""Adversarial search for the best constant c in  integral T dx <= c Var(h)
(x variable; proved c = 2, conjectured c = 1).  Exact arithmetic, hill climbing
with restarts over polygonal data (F_j, h_j)."""
import random, sys, time
from tube_lemma import run
def ratio(d):
    P=[(0,0)]
    for dF,dh in d: F,h=P[-1]; P.append((F+dF,h+dh))
    t,v,_=run(P,False); return t/v if v else 0
def climb(rng,n,size,budget):
    d=[]
    s=1
    for _ in range(n):
        dh=rng.randint(1,size); d.append((rng.randint(-dh,dh),s*dh)); s=-s
    best=ratio(d)
    for _ in range(budget):
        e=list(d)
        for _ in range(rng.choice((1,1,2,3))):
            i=rng.randrange(n); dF,dh=e[i]; m=rng.random()
            if m<.35: dh+=rng.choice((-1,1))*rng.randint(1,max(1,size//rng.choice((2,8,32))))
            elif m<.7: dF+=rng.choice((-1,1))*rng.randint(1,max(1,size//rng.choice((2,8,32))))
            elif m<.8: dF=rng.choice((-1,0,1))*abs(dh)
            elif m<.9: j=rng.randrange(n); e[i],e[j]=e[j],e[i]; continue
            else: dF=-dF
            if dh==0: dh=1
            if abs(dF)>abs(dh): dF=abs(dh)*(1 if dF>0 else -1)
            e[i]=(dF,dh)
        r=ratio(e)
        if r>=best: best,d=r,e
    return best,d
if __name__=='__main__':
    rng=random.Random(30); T=float(sys.argv[1]); print('edges best_ratio 1-1/n restarts')
    for n in (2,3,4,6,8,12,16,24,32,48,64):
        t=time.time(); b=(0,None); k=0
        while time.time()-t<T:
            r=climb(rng,n,rng.choice((8,64,512)),600); k+=1
            if r[0]>b[0]: b=r
        print(n,'%.4f'%b[0],'%.4f'%(1-1/n),k, b[1] if n<=6 else '',flush=True)
