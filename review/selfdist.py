import numpy as np, sys
def segseg(p1,q1,p2,q2):
    d1=q1-p1;d2=q2-p2;r=p1-p2;a=(d1*d1).sum(-1);e=(d2*d2).sum(-1);f=(d2*r).sum(-1);c=(d1*r).sum(-1);b=(d1*d2).sum(-1);den=a*e-b*b
    s=np.where(den>1e-14*a*e,np.clip((b*f-c*e)/np.where(den==0,1,den),0,1),0.); t=(b*s+f)/e
    s=np.where(t<0,np.clip(-c/a,0,1),np.where(t>1,np.clip((b-c)/a,0,1),s)); t=np.clip((b*np.clip(s,0,1)+f)/e,0,1); s=np.clip((b*t-c)/a,0,1)
    v=p1+s[...,None]*d1-p2-t[...,None]*d2; return np.sqrt((v*v).sum(-1))
def ptface(p,Qd):  # distance from point to planar convex quad if projection inside else inf ; also signed height
    e1=Qd[...,1,:]-Qd[...,0,:];e2=Qd[...,3,:]-Qd[...,0,:]; n=np.cross(e1,e2);n/=np.linalg.norm(n,axis=-1,keepdims=True)
    hh=((p-Qd[...,0,:])*n).sum(-1); ins=np.ones(hh.shape,bool); 
    for k in range(4):
        a=Qd[...,k,:];b=Qd[...,(k+1)%4,:]; ins&=(np.cross(b-a,p-a)*n).sum(-1)>=0
    return hh,ins,n
def quaddist(P,Q):
    D=np.full(P.shape[0],np.inf);hit=np.zeros(P.shape[0],bool)
    for i in range(4):
        for j in range(4): D=np.minimum(D,segseg(P[:,i],P[:,(i+1)%4],Q[:,j],Q[:,(j+1)%4]))
    for A,B in((P,Q),(Q,P)):
        for i in range(4):
            hh,ins,n=ptface(A[:,i],B); D=np.where(ins,np.minimum(D,abs(hh)),D)
            # pierce
            h2,_,_=ptface(A[:,(i+1)%4],B); cross=hh*h2<0; s=np.where(cross,hh/np.where(cross,hh-h2,1),0); x=A[:,i]+s[:,None]*(A[:,(i+1)%4]-A[:,i]); _,ins2,_=ptface(x,B); hit|=cross&ins2
    return np.where(hit,0,D),hit
if __name__=='__main__':
    f=np.load(sys.argv[1]);Q=f['Q'];m=int(f['m']);Nf=int(f['Nf']);h=float(f['h']);wi=f['wi'];N=len(Q);step=Nf+1
    # test of the routine itself
    a=np.array([[[0,0,0],[1,0,0],[1,1,0],[0,1,0.]]]); 
    assert quaddist(a,a+[0,0,.3])[0][0]==.3 and quaddist(a,(a@np.array([[1,0,0],[0,0,1],[0,1,0.]])+[0.3,.5,-.5]))[1][0]
    I,J=np.triu_indices(N,1); 
    d=np.empty(len(I));hit=np.empty(len(I),bool)
    for s in range(0,len(I),40000): d[s:s+40000],hit[s:s+40000]=quaddist(Q[I[s:s+40000]],Q[J[s:s+40000]])
    adj=(J-I==1)|((I==0)&(J==N-1))
    print(sys.argv[1],'pieces',N,'intersecting nonadjacent pairs',(hit&~adj).sum(),'min nonadj dist',d[~adj].min(),'min heights gap h =',h)
    # classify: chain-neighbours (same fold neighbourhood T_i,R_i,T_{i+1}) or not
    kind=np.arange(N)%step;blk=np.arange(N)//step   # blk i : T_i then R_i
    def chain(i,j): # both in T_i u R_i u T_{i+1} for some i
        out=np.zeros(len(i),bool)
        for b in range(m):
            S=(blk==b)|((blk==(b+1)%m)&(kind==0)); out|=S[i]&S[j]
        return out
    ch=chain(I,J); print('  not in one fold neighbourhood: min dist',d[~ch].min(),'= %.4f h'%(d[~ch].min()/h),'pair',[(int(blk[k]),int(kind[k])) for k in (I[~ch][d[~ch].argmin()],J[~ch][d[~ch].argmin()])])
    # inside a fold neighbourhood compare with intrinsic separation along u
    cum=[]
    for b in range(m): cum.append((b,wi[b]/Nf))
    best=9
    for b in range(m):
        idx=np.r_[b*step:(b+1)*step,[((b+1)%m)*step]]; pos=np.r_[0,np.arange(Nf)*wi[b]/Nf,wi[b]]; end=np.r_[0,(np.arange(Nf)+1)*wi[b]/Nf,wi[b]]
        a_,b_=np.triu_indices(len(idx),2); dd,_=quaddist(Q[idx[a_]],Q[idx[b_]]); best=min(best,(dd/(pos[b_]-end[a_])).min())
    print('  within a fold: min (3D distance)/(intrinsic distance along profile)',best)
