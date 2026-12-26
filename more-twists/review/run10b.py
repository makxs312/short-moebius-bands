import mpmath as mp, json, math
mp.mp.dps=70
from band import *
from topo import *
import ten
from ten import data,layers
from check_file import load,P
z={p:12-k for k,p in enumerate(layers)}
def ramps(fo,z,dl):
    m=fo.m; cuts=[[(fo.start[i][0]+dl,fo.start[i][1]+dl)] for i in range(m)]
    h=[]
    for i in range(m): h+= [(z[i]*(dl/dl),)*2]*2
    return cuts,h
def emb_float(b,tol):
    """clip test in high precision; consecutive pairs: overlap must have one sign of f_i-f_j away from the common side"""
    worst=None;bad=[]
    N=b.N
    for i in range(N):
        for j in range(i+1,N):
            c=clip(b.Q[i],b.Q[j]); 
            if not c: continue
            v=[b.val(i,p)-b.val(j,p) for p in c]
            cons=j==i+1 or (i==0 and j==N-1)
            if cons:
                v=[x for x in v if abs(x)>tol]
                if v and not(all(x>0 for x in v) or all(x<0 for x in v)): bad.append((i,j))
            else:
                g=min(abs(x) for x in v)
                if not(all(x>0 for x in v) or all(x<0 for x in v)) or g<tol: bad.append((i,j,float(g)))
                worst=g if worst is None else min(worst,g)
    return bad,float(worst)
def foldcount(fo,z):
    """sum of fold signs and twice crossing signs of centre polygon; heights z_i of pieces (generic layered)"""
    m=fo.m; s=0
    for i in range(m):
        a,b=fo.d[i],fo.d[(i+1)%m]; s+=(1 if cr2(a,b)>0 else -1)*(1 if z[(i+1)%m]>z[i] else -1)
    w=0
    for i in range(m):
        for j in range(i+2,m):
            if i==0 and j==m-1: continue
            u=sub(fo.V[i+1],fo.V[i]);v=sub(fo.V[j+1],fo.V[j]);q=sub(fo.V[j],fo.V[i]);D=cr2(u,v)
            if D==0: continue
            x,y=cr2(q,v)/D,cr2(q,u)/D
            if 0<x<1 and 0<y<1: w+=(1 if D>0 else -1)*(1 if z[i]>z[j] else -1)
    return s,w
if __name__=='__main__':
    for tv in ('1e-2','1e-3','1e-4','1e-6','1e-9'):
        t=mp.mpf(tv); d,L=data(t,mp.sqrt(2)); fo=Folding(d,L)
        dl=t*mp.mpf('0.01'); cuts,h=ramps(fo,z,dl); b=Band(fo,cuts,h)
        bad,g=emb_float(b,mp.mpf(10)**-40)
        M=GEN; f=lambda P:[tuple(mp.mpf(r.numerator)/r.denominator for r in ()) for _ in ()]
        lk=[round(gauss(b.core,c),6) for c in b.bd] if float(t)>=1e-4 else None
        MM=[[tuple(mp.mpf(x.numerator)/x.denominator for x in r) for r in G] for G in (GEN,GEN2)]
        def lkc(A,B): return sum(c[4] for c in crossings(A,B))/2
        l2=[[lkc(proj(b.core,G),proj(c,G)) for c in b.bd] for G in MM]
        core=b.core
        s,w=foldcount(fo,z)
        lam=fo.lam; pred=(lam-(2+2*mp.sqrt(2)))/t
        print(tv,'closed',float(abs(fo.closure[0])+abs(fo.closure[1]))<1e-50,'(0)',float(fo.cond0()),'emb bad',bad,'min gap',g,'gauss',lk,'crossing lk',l2,'fold signs',s,'crossings',w,'total',s+2*w,
           '(lam-lam0)/t',mp.nstr(pred,12),'printed',mp.nstr((43-9*mp.sqrt(2))/2,12),'greedy unknot',greedy(core),flush=True)
    # fold-sign formula on the layered bands of the file
    for o in json.load(open(P)):
        if o['n'] in (3,4,5,6,10):
            fo,b=load(o); zz={};k=0
            for i in range(fo.m): zz[i]=F(o['h'][k][0]); k+=2
            print('n',o['n'],'fold signs, crossings, total',foldcount(fo,zz),foldcount(fo,zz)[0]+2*foldcount(fo,zz)[1])
    o=[o for o in json.load(open(P)) if o['n']==10][0]; fo,b=load(o)
    d,L=data(mp.mpf('1e-4'),mp.sqrt(2)); 
    print('file n=10 vs family t=1e-4: max|d diff|',max(abs(float(x[k])-float(y[k])) for x,y in zip(fo.d,d) for k in (0,1)),'max|L diff|',max(abs(float(x)-float(y)) for x,y in zip(fo.L,L)))
    k=0;hz=[]
    for i in range(12): hz.append(F(o['h'][k][0])); k+=2
    print('file layer order top to bottom',sorted(range(12),key=lambda i:-hz[i])==layers, 'cut shift',set(str(F(c[0][0])-s[0]) for c,s in zip(o['cuts'],fo.start)))
