# Step 3/4 new U_j: for every segment of every band, the two removed strips (trapezoids) and U_j are graphs over the same domain in the (a,c)-plane.
# Checks what this needs: with width w the strips end exactly at |a|=w sin(psi/2), the trimmed edge is the whole straight side, and the ends at a=0 are the ends of s_j.
import json,math
from band import *
from check_file import load,P
worst=0;n=0;mis=0
for o in json.load(open(P)):
    fo,b=load(o)
    sc=1/max(1,max(abs(float(x)) for f in b.f for x in f[:2]))
    for j in range(b.N):
        A=[(float(p[0]),float(p[1]),float(p[2])*sc) for p in b.Q3[j]]; B=[(float(p[0]),float(p[1]),float(p[2])*sc) for p in b.Q3[(j+1)%b.N]]
        p,q=A[1],A[2]; cr=b.piece[j]!=b.piece[(j+1)%b.N]
        bp,bq=(B[3],B[0]) if cr else (B[0],B[3])
        assert max(abs(x-y) for x,y in zip(p+q,bp+bq))<1e-9
        e=sub(q,p); l=math.sqrt(dot(e,e)); e=mul(1/l,e)
        # slopes of the two edges of the paper at both ends, in each part: change of c per unit distance from the line
        def slopes(P0,Q0,Pp,Qq):
            out=[]
            for x,y in ((P0,Pp),(Q0,Qq)):
                v=sub(y,x); c=dot(v,e); r=math.sqrt(max(dot(v,v)-c*c,0)); out.append(c/r)
            return out
        s1=slopes(p,q,A[0],A[3]); s2=slopes(p,q,*( (B[2],B[1]) if cr else (B[1],B[2]) ))
        n+=1
        if max(map(abs,s1+s2))>1e-9: mis+=1
        worst=max(worst,max(map(abs,s1+s2)))
print('segments',n,'with slanted strip ends',mis,'largest slope',round(worst,2))
