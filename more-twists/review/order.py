# is there a global order of the PIECES? directed graph "piece above piece" on overlaps of positive area
import json
from band import *
from check_file import load,P
from eight import make8
def rel(b):
    G={}
    both=set()
    for i in range(b.N):
        for j in range(i+1,b.N):
            if b.piece[i]==b.piece[j]: continue
            c=clip(b.Q[i],b.Q[j])
            if len(c)<3 or area2(c)==0: continue
            v=[b.val(i,p)-b.val(j,p) for p in c]; x,y=b.piece[i],b.piece[j]
            if max(v)<=0: x,y=y,x
            G.setdefault(x,set()).add(y)
    conf=[(x,y) for x in G for y in G[x] if x in G.get(y,()) and x<y]
    return G,conf
def cycle(G,n):
    st={};path=[]
    def go(u):
        st[u]=1;path.append(u)
        for v in sorted(G.get(u,())):
            if st.get(v)==1: return path[path.index(v):]
            if v not in st:
                r=go(v)
                if r: return r
        st[u]=2;path.pop()
    for u in range(n):
        if u not in st:
            r=go(u)
            if r: return r
for o in json.load(open(P)):
    fo,b=load(o); G,conf=rel(b); print(o['n'],'pairs of pieces above each other both ways',conf,'cycle among pieces',cycle(G,fo.m))
