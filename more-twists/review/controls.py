# negative controls + n=8 limit description
import json,random
from topo import *
from check_file import load,P
from eight import make8
D=json.load(open(P)); random.seed(1)
def lk_all(b): return [str(linking(proj(b.core,GEN),proj(c,GEN))) for c in b.bd]
for o in D:
    fo,b=load(o); caught=0;tot=0
    for _ in range(12):
        # replace one affine function's heights: swap heights of two crease/cut entries
        h=[tuple(F(x) for x in q) for q in o['h']]; i,j=random.sample(range(len(h)),2)
        if h[i]==h[j]: continue
        h[i],h[j]=h[j],h[i]; tot+=1
        cuts=[[tuple(F(x) for x in c) for c in cc] for cc in o['cuts']]
        bb=Band(fo,cuts,h); bad,_o=embedded_exact(bb)
        if bad or any(x!=0 for x in bb.planar): caught+=1
    print('n',o['n'],'broken variants caught',caught,'of',tot)
tre=[(0,0,0),(4,1,2),(1,4,-1),(0,1,2),(3,3,-2),(2,-1,3)]
# polygonal trefoil from torus parametrisation, 12 vertices
import math
tre=[(F(round(1000*((2+math.cos(3*a))*math.cos(2*a)))),F(round(1000*((2+math.cos(3*a))*math.sin(2*a)))),F(round(1000*math.sin(3*a)))) for a in [2*math.pi*k/24 for k in range(24)]]
r=alex_num(proj(tre,GEN)); print('trefoil control: minor values',[(t,str(x)) for t,x in r[0]],'unit?',[isunit(t,x) for t,x in r[0]],'greedy',greedy(tre))
# n=8: limit picture
fo,b,_=make8(F(1,10**6))
o2=[]
for i in range(8):
    a,c=fo.d[i],fo.d[(i+1)%8]
print('turn d_i.d_{i+1}',[round(float(dot(fo.d[i],fo.d[(i+1)%8])),4) for i in range(8)])
# fold direction: orientation sign of piece * sign(next part above) at the crease
j=0;fs=[]
for k in range(b.N):
    if b.piece[k]!=b.piece[(k+1)%b.N]:
        kk=(k+1)%b.N
        # compare f on interior point of overlap of the two parts
        c=clip(b.Q[k],b.Q[kk]); v=[b.val(kk,p)-b.val(k,p) for p in c]; s=1 if max(v)>0 else -1
        fs.append(s*(1 if b.piece[k]%2==0 else -1))
print('fold direction of the 8 creases (same side of the paper):',fs)
xs=[p[0] for q in b.Q for p in q]; ys=[p[1] for q in b.Q for p in q]
print('bounding box',float(max(xs)-min(xs)),float(max(ys)-min(ys)))
cx,cy=(max(xs)+min(xs))/2,(max(ys)+min(ys))/2
def inside(q,p): return all(cr2(sub(q[(i+1)%4],q[i]),sub(p,q[i]))>=0 for i in range(4))
n=24; cnt={}; top=[];bot=[]
for iy in range(n):
    rt='';rb=''
    for ix in range(n):
        p=(cx+F(2*ix+1-n,2*n)*F(99,100)+F(1,997),cy+F(2*iy+1-n,2*n)*F(99,100)+F(1,1013))
        z=[(b.val(k,p),b.piece[k]) for k in range(16) if inside(b.Q[k],p)]
        cnt[len(z)]=cnt.get(len(z),0)+1
        rt+=str(max(z)[1]) if z else '.'; rb+=str(min(z)[1]) if z else '.'
    top.append(rt);bot.append(rb)
print('number of layers over sample points',cnt)
print('\n'.join(a+'   '+c for a,c in zip(top[::-1],bot[::-1])))
