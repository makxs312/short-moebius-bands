# Referee's own exact checker, written from proof.md sections 2, 6, 7 only.
from fractions import Fraction as Fr
import json, itertools
import os; D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','')
# table of section 7 typed by hand from the text: (sign flag, t)
def T(s):
    out=[]
    for a in s.split(';'):
        a=a.strip(); neg=a.endswith('-m'); a=a.replace('-m','')
        out.append((Fr(a),neg))
    return out
TABLE={
 'THREE':dict(order=[3,1,2,4,0],t=T('0; 2/11-m; -8/13-m; 17/22; -14/15'),
   L=[Fr(x) for x in '59377195369/94557225000; 13/20; 101/200; 7/10; 21579359927/47278612500'.replace(' ','').split(';')],
   lam=Fr('19852826257/6754087500'),n=3,na=5,nb=8,g=Fr('0.00129')),
 'FIVE':dict(order=[3,1,2,6,0,4,5],t=T('0; -5/46-m; -26/29-m; 9/16-m; -2/9; 26/29; -26/29'),
   L=[Fr(x) for x in '253/500; 94539860684681/146166697558875; 53/100; 163/500; 21/100; 493/500; 195400902037/385409881500'.replace(' ','').split(';')],
   lam=Fr('3604917376331/971207292750'),n=5,na=9,nb=13,g=Fr('0.00112')),
 'SEVEN':dict(order=[2,1,4,3,0,5,7,8,6],t=T('0; -6/17-m; 13/19-m; -3/10; -5/7-m; 15/47; -4/15-m; 7/10; 4/11-m'),
   L=[Fr(x) for x in '59/125; 137/250; 109104102573606341671/205605254159483717500; 203/250; 277/500; 9/25; 1975659596694792313/4112105083189674350; 269/500; 269/500'.replace(' ','').split(';')],
   lam=Fr('1833413955361425693/379345487379121250'),n=7,na=11,nb=17,g=Fr('0.00406')),
}
def fromjson(b):
    return dict(name=b['name'],order=b['order'],t=[(Fr(t),f) for t,f in zip(b['t'],b['flip'])],L=[Fr(x) for x in b['L']],moves=b['moves'])
add=lambda a,b:tuple(x+y for x,y in zip(a,b))
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
mul=lambda k,a:tuple(k*x for x in a)
dot=lambda a,b:sum(x*y for x,y in zip(a,b))
class Band:
    def __init__(s,data):
        s.m=m=len(data['t']); s.L=list(data['L'])
        s.d=[((-1 if f else 1)*(1-t*t)/(1+t*t),2*t/(1+t*t)) for t,f in data['t']]
        s.n=[(-y,x) for x,y in s.d]
        s.z=[None]*m
        for r,layer in enumerate(data['order']): s.z[layer]=m-1-r
        assert sorted(s.z)==list(range(m))
        s.V=[(Fr(0),Fr(0))]
        for i in range(m): s.V.append(add(s.V[i],mul(s.L[i],s.d[i])))
        s.closed=s.V[m]==(0,0); s.lam=sum(s.L)
        # fold c_i : points V_{i+1}+ r e with component y along n_i (from V_{i+1}) in [-1/2,1/2]
        s.c=[]
        for i in range(m):
            e=add(s.d[i],s.d[(i+1)%m]); en=dot(e,s.n[i])
            assert en!=0 and dot(e,e)!=0      # d_{i+1} != +-d_i
            W=s.V[i+1]
            s.c.append([add(W,mul(Fr(k,2)/en,e)) for k in (-1,1)])   # y=-1/2, y=+1/2 in frame i
        # P_i vertices: frame i. c_{i-1} at y=∓1/2 of frame i
        s.P=[];s.sides=[]
        for i in range(m):
            f=lambda p:(dot(sub(p,s.V[i]),s.d[i]),dot(sub(p,s.V[i]),s.n[i]))
            a=sorted(s.c[(i-1)%m],key=lambda p:f(p)[1]); b=sorted(s.c[i],key=lambda p:f(p)[1])
            assert [f(p)[1] for p in a]==[Fr(-1,2),Fr(1,2)]==[f(p)[1] for p in b]  # same strip width
            lo=f(b[0])[0]-f(a[0])[0]; hi=f(b[1])[0]-f(a[1])[0]
            s.sides.append((lo,hi)); s.P.append([a[0],b[0],b[1],a[1]])  # ccw
        s.cond0=all(l>0 and h>0 for l,h in s.sides)
    def pairs(s):
        m=s.m;A=[];B=[]
        for i in range(m):
            lo,hi=sorted((s.z[i],s.z[(i+1)%m]))
            for q in range(m):
                if lo<s.z[q]<hi: A.append((i,q))
        for i in range(m):
            for j in range(i+1,m):
                a=sorted((s.z[i],s.z[(i+1)%m])); b=sorted((s.z[j],s.z[(j+1)%m]))
                if max(a[0],b[0])<=min(a[1],b[1]): B.append((i,j))
        return A,B
    def core3(s):
        out=[]
        for i in range(s.m):
            out.append((*s.V[i],Fr(s.z[i]))); out.append((*s.V[i+1],Fr(s.z[i])))
        return out
    def boundary3(s):
        # follow the edge twice: start on side y=+1/2 of frame 0; the side flips sign in frame i+1 (n_i -> -n_{i+1})
        out=[];side=1;m=s.m
        for k in range(2*m):
            i=k%m; P=s.P[i]
            a,b=(P[3],P[2]) if side==1 else (P[0],P[1])
            out.append((*a,Fr(s.z[i]))); out.append((*b,Fr(s.z[i])))
            side=-side
        assert side==1
        # check that consecutive points are joined by vertical segments
        for k in range(len(out)):
            p,q=out[k],out[(k+1)%len(out)]
            if k%2==1: assert p[:2]==q[:2] and p[2]!=q[2]
        return out
def psd(p,a,b):
    ab=sub(b,a);t=dot(sub(p,a),ab)/dot(ab,ab);t=max(Fr(0),min(Fr(1),t));q=add(a,mul(t,ab));r=sub(p,q);return dot(r,r)
cr=lambda a,b:a[0]*b[1]-a[1]*b[0]
orient=lambda a,b,c:cr(sub(b,a),sub(c,a))
def segint(a,b,c,d):
    o=[orient(a,b,c),orient(a,b,d),orient(c,d,a),orient(c,d,b)]
    if o[0]*o[1]<0 and o[2]*o[3]<0: return True
    return min(psd(a,c,d),psd(b,c,d),psd(c,a,b),psd(d,a,b))==0
def segseg2(a,b,c,d):
    if segint(a,b,c,d): return Fr(0)
    return min(psd(a,c,d),psd(b,c,d),psd(c,a,b),psd(d,a,b))
def inpoly(p,P):
    s=[orient(P[k],P[(k+1)%len(P)],p) for k in range(len(P))]
    return all(x>=0 for x in s) or all(x<=0 for x in s)
def segpoly2(a,b,P):
    if inpoly(a,P) or inpoly(b,P): return Fr(0)
    return min(segseg2(a,b,P[k],P[(k+1)%len(P)]) for k in range(len(P)))
# linking number through a cone surface: apex p, count signed hits of polygon J with triangles (p,K_i,K_{i+1})
def det3(a,b,c): return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
sg=lambda x:(x>0)-(x<0)
def vol(a,b,c,d): return det3(sub(b,a),sub(c,a),sub(d,a))
def link_cone(K,J,apex):
    tot=0
    for i in range(len(K)):
        a,b=K[i],K[(i+1)%len(K)]
        if vol(apex,a,b,(0,0,0))==0 and det3(sub(a,apex),sub(b,apex),(1,2,5))==0 and det3(sub(a,apex),sub(b,apex),(3,-1,2))==0: raise ValueError('degenerate')
        for j in range(len(J)):
            p,q=J[j],J[(j+1)%len(J)]
            u,v=sg(vol(apex,a,b,p)),sg(vol(apex,a,b,q))
            if u==0 or v==0: raise ValueError('nongeneric')
            if u==v: continue
            s1,s2,s3=sg(vol(p,q,apex,a)),sg(vol(p,q,a,b)),sg(vol(p,q,b,apex))
            if 0 in (s1,s2,s3): raise ValueError('nongeneric')
            if s1==s2==s3: tot+=v    # crossing from u to v
    return tot
