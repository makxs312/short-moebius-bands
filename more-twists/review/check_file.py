import json,hashlib,sys
from band import *
P='../input/polybands.json'
print('sha256',hashlib.sha256(open(P,'rb').read()).hexdigest())
def load(o):
    d=[]
    for t,f in zip(o['t'],o['flip']):
        t=F(t); x=(1-t*t)/(1+t*t); d.append((-x if f else x,2*t/(1+t*t)))
    L=[F(x) for x in o['L']]
    fo=Folding(d,L)
    cuts=[[tuple(F(x) for x in c) for c in cc] for cc in o['cuts']]
    return fo,Band(fo,cuts,[tuple(F(x) for x in q) for q in o['h']])
if __name__=='__main__':
    for o in json.load(open(P)):
        fo,b=load(o)
        bad,ov=embedded_exact(b)
        areas_ok=all(area2(q)>0 for q in b.Q)
        print(o['n'],'m',fo.m,'N',b.N,'closed',fo.closure==(0,0),'unit',all(dot(x,x)==1 for x in fo.d),'(0)',float(fo.cond0()),fo.cond0()>0,
          'Lmin>0',min(fo.L)>0,'tile',b.tile,'planar',all(x==0 for x in b.planar),'comps',len(b.bd),
          'lam',float(fo.lam),'<=bound',fo.lam<=F(o['bound']),'EMB failures',bad,'overlapping nonconsecutive pairs',ov,'moves',len(o['moves']))
