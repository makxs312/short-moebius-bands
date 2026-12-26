# numerical and exact test of Step 5: formula (4) for alpha(h), S, A(g)
import json, cmath, mpmath as mp
from band import *
from check_file import load,P
mp.mp.dps=50
from eight import make8
def alpha(b,h,g=(0,0)):
    """unfold M_h: total rotation = sum over parts of signed angle between consecutive segments"""
    N=b.N; tot=mp.mpf(0)
    pts=[]
    for j in range(N):
        P4=[(mp.mpf(p[0].numerator)/p[0].denominator,mp.mpf(p[1].numerator)/p[1].denominator) for p in b.Q[j]]
        f=[mp.mpf(x.numerator)/x.denominator for x in b.f[j]]
        q=[(x,y,h*(f[0]*x+f[1]*y+f[2]+g[0]*x+g[1]*y)) for x,y in P4]
        pts.append(q)
    # in a planar development: segment directions; orientation sign (-1)^piece
    def ang(u,v):
        c=cr3(u,v); return mp.atan2(mp.sqrt(dot(c,c)),dot(u,v))
    for j in range(N):
        q=pts[j]; 
        u=sub(q[3],q[0]); v=sub(q[2],q[1])    # start side and end side, both from right edge to left edge in projection
        s=-1 if b.piece[j]%2 else 1
        sg=1 if cr3(u,v)[2]>0 else -1
        # turn from start side to end side, in developed plane
        tot+=s*sg*ang(u,v)
    return tot
def om(a,e): # with unnormalised e
    return dot(a,e)*(a[0]*-e[1]+a[1]*e[0])/dot(e,e)
def A(b,g=(0,0)):
    r=0
    for j in range(b.N):
        q=b.Q[j]; s=-1 if b.piece[j]%2 else 1; a=(b.f[j][0]+g[0],b.f[j][1]+g[1])
        r+=s*(om(a,sub(q[2],q[1]))-om(a,sub(q[3],q[0])))
    return r
def S(fo):
    r=(0,0)
    for i in range(fo.m):
        a,c=fo.d[i],fo.d[(i+1)%fo.m]; p=(a[0]*c[0]-a[1]*c[1],a[0]*c[1]+a[1]*c[0]); r=add(r,p) if i%2==0 else sub(r,p)
    return r
if __name__=='__main__':
    for o in json.load(open(P)):
        if o['n']%2: continue
        fo,b=load(o)
        for g in ((F(0),F(0)),(F(3),F(-2))):
            a0=float(A(b,g))
            scale=1/max(1,max(abs(float(x)) for f in b.f for x in f[:2]))
            r=[]
            base=alpha(b,mp.mpf(0))
            for e in (mp.mpf('1e-3'),mp.mpf('1e-4')):
                h=e*scale; r.append(mp.nstr((alpha(b,h,tuple(mp.mpf(int(x)) for x in g))-base)/(h*h/2),10))
            print('n',o['n'],'g',tuple(map(int,g)),'A formula %.8g'%a0,'alpha/(h^2/2)',r,'alpha(0)',mp.nstr(base,3))
        s=S(fo); g=(F(3),F(-2)); g2=complex(3,-2).conjugate()**2
        quad=A(b,g)+A(b,(-g[0],-g[1]))-2*A(b)
        print('   S',tuple(map(float,s)),'quadratic part: numeric',float(quad/2),'-Im(conj(g)^2 S)',-(g2*complex(*map(float,s))).imag,'A(0)',float(A(b)))
    for tv in (F(1,200),F(1,1000),F(1,10**5)):
        fo,b,_=make8(tv); print('eight family t',tv,'S',S(fo),'A(0)',float(A(b)),'A(g)-A(0)',A(b,(F(3),F(-2)))-A(b),'t*A(0)',float(tv*A(b)))
    from rf import T,Ctx
    fo,b,_=make8(T); a=A(b); print('A(0) symbolic sign on (0,1/200]:',a.sgn(),' S=0:',S(fo)[0]==0 and S(fo)[1]==0, a)
