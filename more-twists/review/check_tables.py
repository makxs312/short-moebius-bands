import json,re,math
from band import *
from check_file import load,P
data={o['n']:o for o in json.load(open(P))}
tex=open('../input/tables/exact.tex').read()
def parse(cell):
    out=[]
    for s in re.split(r',\\ ',cell.replace('$','').strip().rstrip(',')):
        s=s.strip().rstrip(',')
        if not s: continue
        if s=='*': out.append(None); continue
        bar='\\overline' in s
        s=s.replace('\\overline{','')
        neg='-' in s
        m=re.search(r'\\frac\{(\d+)\}\{(\d+)\}',s)
        v=F(int(m[1]),int(m[2])) if m else F(re.search(r'\d+',s)[0])
        out.append((-v if neg else v,bar))
    return out
for blk in tex.split('\\midrule'):
    m=re.search(r'\$n=(\d+)\$, \$m=(\d+)\$, layers from top to bottom \$([\d,]+)\$',blk)
    if not m: continue
    n,mm=int(m[1]),int(m[2]); lay=[int(x) for x in m[3].split(',')]
    rows=[r for r in blk.split('\\\\') ]
    T=[];L=[];cur=None
    for ln in blk.split('\n'):
        if ln.startswith('$t_i$'): cur=T
        elif ln.startswith('$L_i$'): cur=L
        elif not ln.startswith(' &'): continue
        cell=ln.split('&',1)[1]; cell=cell[:cell.rindex('$')+1]
        cur.extend(parse(cell))
    o=data[n]; fo,b=load(o)
    okT=[(F(t),f) for t,f in zip(o['t'],o['flip'])]==[(a,c) for a,c in T]
    okL=all(l is None or l[0]==F(x) for l,x in zip(L,o['L'])) and len(L)==mm
    # heights: layer order top->bottom ; file uses integers?
    z={}
    k=0;hs=[]
    for i in range(mm):
        hs.append(o['h'][k:k+len(o['cuts'][i])+1]);k+=len(o['cuts'][i])+1
    for i in range(mm):
        # crease end height = z_i for ramp starting on c_i at z_i ; cut in P_i at height z_i
        vals=set(F(x) for q in hs[i] for x in q); assert len(vals)==1,(n,i,vals); z[i]=vals.pop()
    order=sorted(range(mm),key=lambda i:-z[i])
    # cuts = start crease shifted by 1e-5
    sh=[[F(c[0])-s0,F(c[1])-s1] for (cc,(s0,s1)) in zip(o['cuts'],fo.start) for c in cc]
    # condition (a) with exact clipping
    ok_a=True;pairs=0
    for i in range(mm):
        c=[fo.pt(i,fo.end[i][0],-H),fo.pt(i,fo.end[i][1],H)]
        lo,hi=sorted((z[i],z[(i+1)%mm]))
        for q in range(mm):
            if lo<z[q]<hi:
                pairs+=1
                Pq=[fo.pt(q,fo.start[q][0],-H),fo.pt(q,fo.end[q][0],-H),fo.pt(q,fo.end[q][1],H),fo.pt(q,fo.start[q][1],H)]
                if clip(c,Pq) and True:
                    # clip a segment as 2-gon
                    ok_a=False
    print(n,'t ok',okT,'L ok',okL,'stars',[i for i,l in enumerate(L) if l is None],'layers ok',order==lay,'cut shift',set(str(x) for s in sh for x in s),'(a) ok',ok_a,'pairs',pairs)
# rounded table
tr=open('../input/tables/rounded.tex').read()
for blk in tr.split('\\midrule'):
    m=re.search(r'\$n=(\d+)\$',blk)
    if not m or 'direction' not in blk: continue
    n=int(m[1]); o=data[n]; fo,b=load(o)
    R={}
    for ln in blk.split('\n'):
        for key in ('direction','length','cuts'):
            if ln.startswith(key): R[key]=[x.strip().strip('$') for x in ln.rstrip('\\').split('&')[1:]]
    dd=[math.degrees(math.atan2(float(d[1]),float(d[0]))) for d in fo.d]
    print(n,'dir ok',all(abs(float(a)-x)<=0.00501 for a,x in zip(R['direction'],dd)),'len ok',all(abs(float(a)-float(x))<=0.0000501 for a,x in zip(R['length'],fo.L)),
      'cuts ok',[0 if a=='--' else int(a) for a in R['cuts']]==[len(c) for c in o['cuts']])
ck=open('../input/tables/checks.tex').read()
for ln in ck.split('\n'):
    m=re.match(r'(\d+) & (\d+) & (\d+) & (\d+) & (\d+) & \$([\d.]+)\$ & \$([\d.]+)\$',ln)
    if m:
        n,mm,N,pr,mv=map(int,m.groups()[:5]); fo,b=load(data[n])
        print(n,'checks row ok',mm==fo.m,N==b.N,pr==N*(N-1)//2,mv==len(data[n]['moves'])==N-3,'%.6f'%float(fo.lam)==m[6],m[7]==data[n]['bound'],fo.lam<=F(m[7]))
