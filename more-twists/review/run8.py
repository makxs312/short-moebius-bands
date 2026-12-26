import sys,time
from topo import *
from eight import make8
import json
from check_file import load,P
for t in (F(1,200),F(1,333),F(1,1000),F(1,10**4),F(1,10**6),F(1,10**9)):
    fo,b,info=make8(t); bad,ov=embedded_exact(b)
    lk=[[str(linking(proj(b.core,M),proj(c,M))) for c in b.bd] for M in (GEN,GEN2)]
    print(t,{k:(v if k!='sides raw' else None) for k,v in info.items()},'EMB bad',bad,ov,'lam',float(fo.lam),lk,'unknot',greedy(b.core),
      [all(isunit(a,d) for a,d in alex_num(proj(b.core,M))[0]) for M in (GEN,GEN2)],flush=True)
o=[o for o in json.load(open(P)) if o['n']==8][0]
fo,b=load(o); fo2,b2,_=make8(F(1,1000))
print('file n=8 equals family at 1/1000: d',fo.d==fo2.d,'L',fo.L==fo2.L,'Q',b.Q==b2.Q)
# heights up to common affine? 
print(' heights equal up to scale/affine:',[tuple(map(float,(x[2],y[2]))) for x,y in zip(b.Q3[1],b2.Q3[1])])
# larger t: where does embeddedness end?
for t in (F(1,150),F(1,100),F(1,60),F(1,50),F(1,40),F(1,30),F(1,20),F(1,15),F(1,10),F(1,8),F(1,5)):
    fo,b,info=make8(t); bad,ov=embedded_exact(b); print(t,float(t),'bad pairs',len(bad),'cont/tile',info['continuous'],info['tile'])
