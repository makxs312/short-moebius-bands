# fold directions (for Figure 2) and fold angle ragged ends (Step 3/4): angle between crease/cut and the edge of the strip
import json,math
from band import *
from check_file import load,P
for o in json.load(open(P)):
    fo,b=load(o); s='';ang=[]
    for k in range(b.N):
        q=b.Q[k]; e=sub(q[2],q[1]); a=math.degrees(math.atan2(*map(float,(abs(cr2(fo.d[b.piece[k]],e)),dot(fo.d[b.piece[k]],e))))); ang.append(a)
        kk=(k+1)%b.N
        if b.piece[k]!=b.piece[kk]:
            v=[b.val(kk,p)-b.val(k,p) for p in clip(b.Q[k],b.Q[kk])]
            up=1 if max(v)>0 else -1; s+='+' if up*(1 if b.piece[k]%2==0 else -1)>0 else '-'
    print(o['n'],'fold directions, creases 0..m-1 (front side up in piece 0; + = towards the viewer)',s,' orthogonal segments:',sum(abs(a-90)<1e-9 for a in ang),'of',b.N)
