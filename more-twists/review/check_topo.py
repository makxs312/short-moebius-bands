import json
from topo import *
from check_file import load,P
def tritri(b):
    """second embeddedness test: exact edge-triangle intersections for non-consecutive parts; two triangulations"""
    bad=[]
    N=b.N
    for i in range(N):
        for j in range(i+2,N):
            if i==0 and j==N-1: continue
            A,B=b.Q3[i],b.Q3[j]
            # bounding boxes
            if any(max(p[k] for p in A)<min(p[k] for p in B) or max(p[k] for p in B)<min(p[k] for p in A) for k in range(3)): continue
            for X,Y in ((A,B),(B,A)):
                for e in range(4):
                    for T in ((Y[0],Y[1],Y[2]),(Y[0],Y[2],Y[3])):
                        if seg_tri_closed(X[e],X[(e+1)%4],T): bad.append((i,j))
    return bad
for o in json.load(open(P)):
    fo,b=load(o); core=b.core
    g=[gauss(core,c) for c in b.bd]
    lk=[]
    for M in (GEN,GEN2):
        lk.append([linking(proj(core,M),proj(c,M)) for c in b.bd])
    al=[alex_num(proj(core,M)) for M in (GEN,GEN2)]
    Pn=list(core); ok=True
    for mv in o['moves']:
        # convention: index of the vertex to remove
        if not move_ok(Pn,mv): ok=False;break
        Pn.pop(mv)
    print(o['n'],'gauss',[round(x,9) for x in g],'crossing lk',[[str(x) for x in l] for l in lk],
      'alex unit',[all(isunit(t,d) for t,d in a[0]) for a in al],'crossings',[a[1] for a in al],
      'file moves ok',ok,len(Pn),'own greedy',greedy(core),greedy(core,True),'tritri bad',tritri(b),flush=True)
    if len(b.bd)==2: print('   lk(C1,C2)',gauss(*b.bd))
