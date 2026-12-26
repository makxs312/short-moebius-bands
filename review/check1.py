from core import *
import math,random
bands={b['name']:fromjson(b) for b in json.load(open(D+'bands.json'))}
orig={b['name']:fromjson(b) for b in json.load(open(D+'bands_original.json'))}
ctl=fromjson(json.load(open(D+'bands_control.json')))
def rep(name,b,T=None):
    B=Band(b); A,Bp=B.pairs()
    print('==',name,'m',B.m,'closed',B.closed,'lam',float(B.lam),'unit',all(dot(d,d)==1 for d in B.d),'cond0',B.cond0,'min side',float(min(min(x) for x in B.sides)))
    ga=[(segpoly2(*B.c[i],B.P[q]),i,q) for i,q in A]; gb=[(segseg2(*B.c[i],*B.c[j]),i,j) for i,j in Bp]
    if ga: x=min(ga);print('  (a) n=',len(ga),'g_a^2=',float(x[0]),'g_a=',math.sqrt(x[0]),x[1:])
    if gb: x=min(gb);print('  (b) n=',len(gb),'g_b=',math.sqrt(x[0]),x[1:])
    K,J=B.core3(),B.boundary3(); L=[]
    random.seed(5)
    while len(L)<3:
        ap=tuple(Fr(random.randint(-3000,3000),997) for _ in range(3))
        try:L.append(link_cone(K,J,ap))
        except ValueError as e: print(e)
    print('  lk(cone)',L)
    if T:
        print('  table==json:',T['order']==b['order'],T['t']==b['t'],T['L']==b['L'],'lam',T['lam']==B.lam,'na,nb',(T['na'],T['nb'])==(len(A),len(Bp)),'g',T['g']**2<min(min(ga)[0],min(gb)[0]))
        w=Fr(1,2000);W=B.m*w
        print('  bound',float((B.lam+W)/(1-4*W)),'w<ga',w**2<min(ga)[0],'1.5w<gb',(w*3/2)**2<min(gb)[0],W<=Fr(1,8))
    return B
for n,b in bands.items(): rep(n,b,TABLE[n])
for n,b in orig.items(): rep('orig '+n,b)
rep('control2',ctl)
r=[(Fr(2972,1000),3),(Fr(3769,1000),5),(Fr(4927,1000),7)]
print('4.927<3sqrt3',Fr(4927,1000)**2<27, 'lam table compare 1.2', TABLE['SEVEN']['lam']**2<27)
for (n,b),(q,_) in zip(bands.items(),r):
    B=Band(b);W=B.m*Fr(1,2000);print(n,(B.lam+W)/(1-4*W)<q)
print([float(Band(b).lam) for b in orig.values()], [Band(o).lam<q for o,q in zip(orig.values(),(Fr('2.9388'),Fr('3.7094'),Fr('4.8331')))], Band(bands['SEVEN']).lam<Fr('4.8331'))
for b in json.load(open(D+'bands_short.json')): rep('short '+b['name'],fromjson(b))   # added after the review: the shorter foldings, checked by the referee's code
