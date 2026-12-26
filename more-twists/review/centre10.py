import json
from ten import *
from band import *
from run10b import *
z={p:12-k for k,p in enumerate(layers)}
def show(fo,name,small=1e-12):
    m=fo.m; out=[]
    for i in range(m):
        for j in range(i+2,m):
            if i==0 and j==m-1: continue
            u=sub(fo.V[i+1],fo.V[i]);v=sub(fo.V[j+1],fo.V[j]);q=sub(fo.V[j],fo.V[i]);D=cr2(u,v)
            if D==0: out.append((i,j,'parallel',cr2(q,u)==0)); continue
            x,y=cr2(q,v)/D,cr2(q,u)/D
            fx,fy=float(x),float(y)
            if -1e-9<=fx<=1+1e-9 and -1e-9<=fy<=1+1e-9: out.append((i,j,fx,fy,(x in (0,1)) or (y in (0,1)),'sign',(1 if D>0 else -1)*(1 if z[i]>z[j] else -1)))
    print(name); [print('   ',o) for o in out]
if __name__=='__main__':
    o=[o for o in json.load(open(P)) if o['n']==10][0]; fo,b=load(o)
    show(fo,'file n=10 (exact rationals)')
    for tv in ('1e-2','1e-3','1e-4'):
        d,L=data(mp.mpf(tv),mp.sqrt(2)); show(Folding(d,L),'family t='+tv)
    # exact: which crossing parameters are identically 0 or 1 as series
    d,L=data(t,r2); fo=Folding(d,L); m=12
    for i in range(m):
        for k in range(m):
            if k in (i,(i+1)%m): continue
            # vertex V_k on line of edge i ?
            w_=sub(fo.V[k],fo.V[i]); c=cr2(fo.d[i],w_); x=dot(fo.d[i],w_)
            if all(q==Z for q in c.c):
                print('V_%d lies on the line of edge %d to order t^%d; position'%(k,i,K-1),x.ev(1e-3),'L',L[i].ev(1e-3),
                  'difference to ends (series lead):',[q.lead() for q in (x,L[i]-x)])
