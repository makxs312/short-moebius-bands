from band import *
def make8(t):
    """from the formulas of Section 4 only"""
    one=t/t
    rho=lambda p:(p[1],-p[0]); rhoi=lambda p:(-p[1],p[0])
    d=[(one,0*t),(2*t/(1+t*t),(1-t*t)/(1+t*t))]
    for i in range(6): d.append(rho(d[i]))
    Li=(1+t*t)/(2*(1-t))+t; L=[Li]*8; k=(1+t)/(2*(1-t))
    fo=Folding(d,L)
    info={}
    info['closed']=fo.closure[0]==0 and fo.closure[1]==0
    info['odd start (k,-k)']=all(fo.start[i][0]==k and fo.start[i][1]==-k for i in (1,3,5,7))
    info['odd end L+-t/2']=all(fo.end[i][0]==Li+t/2 and fo.end[i][1]==Li-t/2 for i in (1,3,5,7))
    sd=set()
    info['sides t,(1+t)/(1-t)']=all({0:fo.end[i][0]-fo.start[i][0],1:fo.end[i][1]-fo.start[i][1]}[0 if i%2 else 1]==t and
        (fo.end[i][1 if i%2 else 0]-fo.start[i][1 if i%2 else 0])==(1+t)/(1-t) for i in range(8))
    info['sides raw']=[(fo.end[i][0]-fo.start[i][0],fo.end[i][1]-fo.start[i][1]) for i in (0,1)]
    info['lambda']=fo.lam==4*(1+2*t-t*t)/(1-t)
    cuts=[[] if i%2==0 else [(k+t/4,-k+t/4),(k+t/2,Li-5*t/2)] for i in range(8)]
    # centre: V_{i+2}-c=rho(V_i-c)
    # (1-rho)c = V_2 - rho V_0
    b=fo.V[2]   # V0=0 ; c - rho c = V2 : cx-cy=b0 ; cy+cx=b1
    c=((b[0]+b[1])/2,(b[1]-b[0])/2)
    info['centre']=all(sub(fo.V[i+2],c)==rho(sub(fo.V[i],c)) for i in range(7))
    X=lambda p:sub(p,c)
    # affine functions as triples in coordinates centred at c
    f0=(-(F(1,2)-2*t),-(F(3,2)+4*t),0*t)
    # f_4=f_0 o rho^{-1}: f0(-y,x) = a*(-y)+b*x
    comp=lambda f:(f[1],-f[0],f[2])
    f4=comp(f0)
    # crease c_1 ends: right edge y=-1/2 and left edge y=1/2 of piece 1
    p=X(fo.pt(1,fo.end[1][0],-H)); q=X(fo.pt(1,fo.end[1][1],H))
    n=turn(sub(q,p))
    f3=(f4[0]-n[0]/t,f4[1]-n[1]/t,f4[2]+dot(n,p)/t)
    # lines s0 (c_0), s1,s2 cuts in piece 1
    segs=[(X(fo.pt(0,fo.end[0][0],-H)),X(fo.pt(0,fo.end[0][1],H)))]+[(X(fo.pt(1,a,-H)),X(fo.pt(1,b_,H))) for a,b_ in cuts[1]]
    def line(s):
        (a,b_)=s; nn=turn(sub(b_,a)); return (nn[0],nn[1],-dot(nn,a))
    l=[line(s) for s in segs]
    det=lambda A,B,C:dot(A,cr3(B,C))
    D=det(*l); info['independent']=D!=0; info['s0||s1']=cr2(l[0][:2],l[1][:2])==0
    r=sub(f3,f0); mu=[det(r,l[1],l[2])/D,det(l[0],r,l[2])/D,det(l[0],l[1],r)/D]
    f1=add(f0,mul(mu[0],l[0])); f2=add(f1,mul(mu[1],l[1]))
    assert add(f2,mul(mu[2],l[2]))==f3
    fs=[f0,f1,f2,f3]
    for j in range(12): fs.append(comp(fs[j]))
    assert all(comp(fs[12+j])==fs[j] for j in range(4))
    # heights of the segments in strip order: s_j end of part j, right/left end as seen from its piece
    h=[];j=0
    ev=lambda f,p:dot(f[:2],X(p))+f[2]
    cont=True
    for i in range(8):
        for (a,b_) in cuts[i]+[fo.end[i]]:
            P1,P2=fo.pt(i,a,-H),fo.pt(i,b_,H)
            h.append((ev(fs[j],P1),ev(fs[j],P2)))
            g=fs[(j+1)%16]
            cont=cont and ev(g,P1)==h[-1][0] and ev(g,P2)==h[-1][1]
            j+=1
    info['continuous']=cont
    bnd=Band(fo,cuts,h)
    info['cond0']=fo.cond0()>0; info['tile']=bnd.tile; info['planar']=all(x==0 for x in bnd.planar); info['N']=bnd.N
    return fo,bnd,info
