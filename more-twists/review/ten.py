# data of Table 2 (tables/ten.tex)
from ser import *
a=[0,1,7,2,6,3,5,4,6,3,7,2]; w=[0,1,-1,1,1,1,1,1,0,1,0,1]
e=[None,None,2,2,1,1,1,1,1,1,1,2]
layers=[3,5,11,9,7,6,4,2,8,10,0,1]
def data(t,r2,conv=lambda x:x):
    one=t*0+1
    A=r2/2;B=1-r2/2;C=(r2-1)/2
    L0=[A,A,B,C,C,B,A,A,B,C,C,B]
    h=r2/2; o=t*0
    c8=[(one,o),(h,h),(o,one),(-h,h),(-one,o),(-h,-h),(o,-one),(h,-h)]
    d=[]
    for i in range(12):
        x=w[i]*t/2; c,s=(1-x*x)/(1+x*x),2*x/(1+x*x)   # angle 2 arctan(w t/2)
        p,q=c8[a[i]]; d.append((p*c-q*s,p*s+q*c))
    L=[None,None]+[L0[i]+e[i]*t for i in range(2,12)]
    bx=-sum(L[i]*d[i][0] for i in range(2,12)); by=-sum(L[i]*d[i][1] for i in range(2,12))
    D=d[0][0]*d[1][1]-d[0][1]*d[1][0]
    L[0]=(bx*d[1][1]-by*d[1][0])/D; L[1]=(d[0][0]*by-d[0][1]*bx)/D
    return d,L
