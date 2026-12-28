"""Invariants of a closed polygon in space: Alexander polynomial values (up to
units: |Delta(-1)| and +-Delta(t)Delta(1/t) mod p for t=2,3,5) and the dimension of F_3-colourings, which is
a lower bound for the bridge number."""
import math
P=1000003
def diagram(X,rot=(.4123,.7071,1.0317)):
    a,b,c=rot; ca,sa,cb,sb,cc,sc=math.cos(a),math.sin(a),math.cos(b),math.sin(b),math.cos(c),math.sin(c)
    Y=[]
    for x,y,z in X:
        x,y=ca*x-sa*y,sa*x+ca*y; y,z=cb*y-sb*z,sb*y+cb*z; x,z=cc*x-sc*z,sc*x+cc*z; Y.append((x,y,z))
    n=len(Y); ev=[]; box=[]
    for i in range(n):
        p,q=Y[i],Y[(i+1)%n]; box.append((min(p[0],q[0]),max(p[0],q[0]),min(p[1],q[1]),max(p[1],q[1])))
    for i in range(n):
        p,q=Y[i],Y[(i+1)%n]; A=box[i]; dx,dy=q[0]-p[0],q[1]-p[1]
        for j in range(i+2,n):
            B=box[j]
            if A[1]<B[0] or B[1]<A[0] or A[3]<B[2] or B[3]<A[2] or (i==0 and j==n-1): continue
            r,s=Y[j],Y[(j+1)%n]; ex,ey=s[0]-r[0],s[1]-r[1]; D=dx*ey-dy*ex
            if D==0: continue
            wx,wy=r[0]-p[0],r[1]-p[1]; t=(wx*ey-wy*ex)/D; u=(wx*dy-wy*dx)/D
            if 0<=t<1 and 0<=u<1:
                zi=p[2]+t*(q[2]-p[2]); zj=r[2]+u*(s[2]-r[2]); over_i=zi>zj
                sign=(1 if D>0 else -1)*(1 if over_i else -1); c=len(ev)//2
                ev.append((i+t,c,over_i,sign)); ev.append((j+u,c,not over_i,sign))
    ev.sort(); m=len(ev)//2; arc=0; over=[0]*m; inn=[0]*m; out=[0]*m; sg=[0]*m
    for _,c,o,s in ev:
        sg[c]=s
        if o: over[c]=arc
        else: inn[c]=arc; arc=(arc+1)%m; out[c]=arc
    return m,over,inn,out,sg
def elim(M,p):
    """(rank, determinant) mod p, sparse rows"""
    rows=[{j:x%p for j,x in r.items() if x%p} for r in M]; det=1; rank=0; todo=set(range(len(rows))); col={}
    for i,r in enumerate(rows):
        for j in r: col.setdefault(j,set()).add(i)
    n=len(rows); piv=[]
    while todo:
        i=min(todo,key=lambda q:len(rows[q])); todo.discard(i); r=rows[i]
        for j in r: col[j].discard(i)
        if not r: det=0; continue
        j=min(r,key=lambda q:len(col[q])); a=r[j]; inv=pow(a,-1,p); det=det*a%p; rank+=1; piv.append((i,j))
        for q in list(col[j]):
            f=rows[q][j]*inv%p
            for k,x in r.items():
                y=(rows[q].get(k,0)-f*x)%p
                if y: rows[q][k]=y; col[k].add(q)
                elif k in rows[q]: del rows[q][k]; col[k].discard(q)
    return rank,det
def matrix(d,t,p,drop):
    m,over,inn,out,sg=d; M=[]
    for c in range(m-1 if drop else m):
        r={}
        for j,x in ((over[c],1-t),(inn[c],t if sg[c]>0 else -1),(out[c],-1 if sg[c]>0 else t)):
            if not(drop and j==m-1): r[j]=r.get(j,0)+x
        M.append(r)
    return M
def absdet(d,t):
    m=d[0]
    if m<2: return 1
    r,x=elim(matrix(d,t,P,True),P); return x if r==m-1 else 0
def pm(x): x%=P; return min(x,P-x)
def invariant(X):
    d=diagram(X); a=absdet(d,-1); f=lambda t:pm(absdet(d,t)*absdet(d,pow(t,-1,P)))   # elim: sign not tracked
    col=d[0]-elim(matrix(d,-1,3,False),3)[0] if d[0] else 1
    return (min(a,P-a),f(2),f(3),f(5)),col
if __name__=='__main__':
    def tor(p,q,n=400): return [((2+math.cos(q*s))*math.cos(p*s),(2+math.cos(q*s))*math.sin(p*s),math.sin(q*s)) for s in (2*math.pi*i/n for i in range(n))]
    sq=lambda c,t:sum(a*pow(t,i,P) for i,a in enumerate(c))*sum(a*pow(t,-i,P) for i,a in enumerate(c))%P
    def poly(p,q,t): # (t^pq-1)(t-1)/((t^p-1)(t^q-1))
        return (pow(t,p*q,P)-1)*(t-1)*pow((pow(t,p,P)-1)*(pow(t,q,P)-1),-1,P)%P
    for p,q in ((2,3),(2,5),(3,4),(4,5)):
        I,c=invariant(tor(p,q)); assert I[1:]==tuple(pm(poly(p,q,t)*poly(p,q,pow(t,-1,P))) for t in (2,3,5)),(p,q,I); print('T',p,q,'ok, det',I[0],'colourings dim',c)
    fig8=[((2+math.cos(2*s))*math.cos(3*s),(2+math.cos(2*s))*math.sin(3*s),math.sin(4*s)) for s in (2*math.pi*i/400 for i in range(400))]
    I,c=invariant(fig8); assert I==(5,)+tuple(pm(sq((1,-3,1),t)) for t in (2,3,5)); print('4_1 ok')
