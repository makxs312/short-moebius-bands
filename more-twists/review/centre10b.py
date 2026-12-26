from ten import *
from run10b import *
z={p:12-k for k,p in enumerate(layers)}
# exact statement: d_4 = - d_3 identically
d,L=data(t,r2)
print('d3+d4 == 0 as series:',all(q==Z for k in (0,1) for q in (d[3][k]+d[4][k]).c), ' other consecutive exact opposites:',[i for i in range(12) if all(q==Z for k in (0,1) for q in (d[i][k]+d[(i+1)%12][k]).c)])
def count(fo,sgn=-1):
    s,w=foldcount(fo,z); return sgn*s,w,sgn*s+2*w
for tv in ('1e-2','1e-4','1e-7'):
    for eps in (1,-1):
        T0=mp.mpf(tv); d,L=data(T0,mp.sqrt(2)); d=list(d);L=list(L)
        th=eps*T0*mp.mpf('1e-6'); c,s=mp.cos(th),mp.sin(th); d[4]=(d[4][0]*c-d[4][1]*s,d[4][0]*s+d[4][1]*c)
        bx=-sum(L[i]*d[i][0] for i in range(2,12)); by=-sum(L[i]*d[i][1] for i in range(2,12)); D=cr2(d[0],d[1])
        L[0]=(bx*d[1][1]-by*d[1][0])/D; L[1]=(d[0][0]*by-d[0][1]*bx)/D
        fo=Folding(d,L); print(tv,'rotate d_4 by',mp.nstr(th,2),'fold signs, crossings, total',count(fo))
