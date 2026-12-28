"""End-to-end test on folded ribbons.  Sources of examples:
 stack    layers over the unit square, all side folds of one side on ONE line
          (nested coincident folds), random non-crossing matchings on the pages
 tri      the same over a right triangle with all three sides as pages
 control  inadmissible orders: the test must fail on them
 torus    Construction 33 of arXiv:2010.04188 for T(q+1,q), length 2q+2
 penta    the pentagram with 5 edges, every admissible layer order
For each ribbon:
 1. conditions L1-L3 of the paper hold and the lift Psi has positive gaps (embedding);
 2. v.Psi(curve) equals the prescribed height;
 3. curve and core have the same Alexander invariants;
 4. for every direction v on a grid the curve has at least col_3(K) maxima,
    and at least b(K) for the torus knots T(q+1,q)   <- could refute the proof;
 5. the curve of the proof (pieces 1/8, r=1/3) has on average at most
    2.4802 L + 2N turns."""
import math, random, sys, itertools
from folded import *
from knotinv import invariant, P
def matching(lv,rng):
    if not lv: return []
    k=rng.randrange(1,len(lv),2); return [(lv[0],lv[k])]+matching(lv[1:k],rng)+matching(lv[k+1:],rng)
def stack(m,pages,t=.05):
    """pages: dict side -> list of (i,j). Core polygon and layer levels, or None if not a knot"""
    side={}; mate={}
    for s,M in pages.items():
        for i,j in M: side.setdefault(i,[]).append(s); side.setdefault(j,[]).append(s); mate[i,s]=j; mate[j,s]=i
    P0={'W':(-t,.5),'E':(1+t,.5),'S':(.5,-t),'N':(.5,1+t)}
    i=0; s=side[0][0]; V=[]; lev=[]; seen=set()
    while i not in seen:
        seen.add(i); a,b=side[i]; o=b if s==a else a; V.append(P0[s])
        if {s,o} in ({'W','E'},{'N','S'}): lev.append(2*i)
        else: V.append((.5,.5)); lev+=[2*i,2*i+1] if s<o else [2*i+1,2*i]
        i=mate[i,o]; s=o
    return (V,lev) if len(seen)==m else None
def ribbon(V,lev):
    R=Ribbon(V); n=R.n
    R.set_order([[0 if not R.over[f][g] else (1 if lev[f]>lev[g] else -1) for g in range(n)] for f in range(n)]); return R
def random_stack(m,rng):
    while True:
        names='WNES'; ends={s:[] for s in names}
        for i in range(m):
            for s in rng.sample(names,2): ends[s].append(i)
        if any(len(x)%2 for x in ends.values()): continue
        r=stack(m,{s:matching(x,rng) for s,x in ends.items() if x})
        if r: return r
def alex_torus(p,q):
    f=lambda t:(pow(t,p*q,P)-1)*(t-1)*pow((pow(t,p,P)-1)*(pow(t,q,P)-1),-1,P)%P
    return tuple(min(x,P-x) for x in (f(t)*f(pow(t,-1,P))%P for t in (2,3,5)))
def triangles(typ,arcs,t=.05):
    """stack of right triangles with sides W, N and the diagonal D.  typ[l] = 'W' or 'N' is
    the leg used by layer l, arcs['W'|'N'|'D'] the folds.  Every layer has length 1/2"""
    mate={(l,s):m for s,A in arcs.items() for a,b in A for l,m in ((a,b),(b,a))}
    P0={'W':(-t,.5),'N':(.5,1+t),'D':(.5,.5)}; l=0; s=typ[0]; V=[]; lev=[]; seen=set()
    while l not in seen:
        seen.add(l); V.append(P0[s]); lev.append(l); s='D' if s!='D' else typ[l]; l=mate[l,s]
    return (V,lev) if len(seen)==len(typ) else None
def torus(p,q):
    """Construction 33 of Denne-Haden-Larsen-Meehan for T(p,q), p>=q: 4p layers, length 2p"""
    top=[x for k in range(p,q,-1) for x in (('W2',k),('N2',k),('N',k))]+[('N',k) for k in range(q,0,-1)]
    o=top+[('W',k) for k in range(1,p+1)]+[('B',k) for k in range(1,q+1)]+[('B2',k) for k in range(q,0,-1)]
    L={x:i for i,x in enumerate(reversed(o))}; typ=['W' if x[0] in ('W','W2','B2') else 'N' for x in reversed(o)]
    D=[(L['W',k],L['N',k]) for k in range(1,p+1)]+[(L['N2',k],L['W2',k]) for k in range(q+1,p+1)]+[(L['B',k],L['B2',k]) for k in range(1,q+1)]
    N=[(L['N',k],L['B',k]) for k in range(1,q+1)]+[(L['N',k],L['N2',k]) for k in range(q+1,p+1)]
    W=[(L['W2',q+i],L['W',i]) for i in range(1,p-q+1)]+[(L['B2',j],L['W',p-q+j]) for j in range(1,q+1)]
    return triangles(typ,{'W':W,'N':N,'D':D})
def random_triangles(n,rng):
    while True:
        D=matching(list(range(n)),rng); typ=['']*n
        for a,b in D: typ[a],typ[b]=rng.choice(('WN','NW'))
        w=[l for l in range(n) if typ[l]=='W']; m=[l for l in range(n) if typ[l]=='N']
        if len(w)%2: continue
        r=triangles(typ,{'D':D,'W':matching(w,rng),'N':matching(m,rng)})
        if r: return r
def directions(R,n,off):
    for i in range(n):
        a=2*math.pi*(i+off)/n; v=(math.cos(a),math.sin(a))
        if min(abs(dot(v,m)) for m in R.m)>.02: yield v
def test(R,rng,b=None,trials=300,ndir=180,nknot=3):
    gap=R.check_embedding(rng,trials); assert gap>0,('not embedded',gap)
    I,col=invariant(R.core3d(.05)); need=max(col,b or 1); B=R.bends(.04); best=99
    for v in directions(R,ndir,rng.random()):
        G,mx=R.lazy(B,v); mx=max(mx,1); best=min(best,mx); assert mx>=need,('TOO FEW MAXIMA',mx,need,v,R.V)
    vs=list(directions(R,60,rng.random())); rng.shuffle(vs)
    for v in vs[:nknot]:
        G,mx=R.lazy(B,v); X,err=R.curve3d(B,G,v,.05); assert err<1e-9,err
        assert invariant(X)==(I,col),('knot type changed',v,R.V)
    return gap,I[0],col,best
def proof_turns(R,ndir,rng):
    """mean number of turns of the curve of the proof, pieces of length < 1/8, r=1/3"""
    N=int(8*R.L)+1; n=40; tot=0; cnt=0; loc=0
    def at(S):
        S%=R.L; k=max(i for i in range(R.n) if R.s[i]<=S+1e-15); c,e=R.cot[k]; l=(S-R.s[k])/R.len[k]; c=c+(e-c)*l
        w=lin((R.d[k][0]*c,R.d[k][1]*c),J(R.d[k]),R.kap[k]); return R.F(k,S,0),unit(w)
    off=rng.random(); pcs=[]
    for i in range(N):
        pts=[at(off+(i+j/n)*R.L/N) for j in range(n+1)]; x0,u0=pts[0]; q=[]
        for x,u in pts:
            c=dot(u,u0); 
            if c<0: u=(-u[0],-u[1]); c=-c
            q.append((lin(x,u,-dot(lin(x,x0,-1),u0)/c),(u[0]/c,u[1]/c)))
        pcs.append(q)
    for i in range(ndir):
        a=2*math.pi*(i+rng.random())/ndir; v=(math.cos(a),math.sin(a)); D=[]; t=0
        for q in pcs:
            g=dot(v,q[0][0]); start=g; last=None
            if D or i>=0:
                if D and abs(start-D[-1][1])>1e-12: D.append((start>D[-1][1],start))
            for y,U in q:
                h=dot(v,y); w=abs(dot(v,U))/3; r=min(max(g,h-w),h+w)
                if abs(r-g)>1e-13:
                    up=r>g
                    if last is not None and up!=last: t+=1
                    last=up; D.append((up,r))
                g=r
            if not D: D.append((True,g))
            D[-1]=(D[-1][0],g)
        dirs=[x for x,_ in D]; turns=sum(dirs[j]!=dirs[j-1] for j in range(len(dirs)))
        assert turns<=t+2*N+2; tot+=turns; loc+=t
    return loc/ndir, tot/ndir, N
if __name__=='__main__':
    mode,seed,count=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); rng=random.Random(seed)
    if mode in ('stack','tri'):
        k=0; gap=9; hist={}; worst=0; tight=0
        for _ in range(count):
            R=ribbon(*(random_stack(rng.choice((6,8,10,12,14)),rng) if mode=='stack' else random_triangles(rng.choice((12,16,20,24)),rng))); r=test(R,rng); k+=1; gap=min(gap,r[0])
            hist[r[2]]=hist.get(r[2],0)+1; tight+=r[2]>1 and r[3]==r[2]
            if k%4==0: l,tt,N=proof_turns(R,60,rng); worst=max(worst,l/R.L)
        print(f'{mode} seed {seed}: {k} random knots passed; colouring dim -> count {hist}; bound attained {tight} times;'
              f' min gap {gap:.2e}; proof curve: max mean turns/length {worst:.3f} <= 2.480')
    if mode=='penta':
        V=[(math.sin(4*math.pi*k/5),math.cos(4*math.pi*k/5)) for k in range(5)]; L0=5*2*math.sin(2*math.pi/5)
        sc=float(sys.argv[4])*5/math.tan(math.pi/5)/L0; R=Ribbon([(x*sc,y*sc) for x,y in V]); n=5
        prs=[(f,g) for f in range(n) for g in range(f) if R.over[f][g]]; good=0; kinds={}; cyc=0
        for bits in itertools.product((1,-1),repeat=len(prs)):
            e=[[0]*n for _ in range(n)]
            for (f,g),x in zip(prs,bits): e[f][g]=x; e[g][f]=-x
            if not R.allowed(e): continue
            R.set_order(e); good+=1; r=test(R,rng,nknot=2,ndir=60); key=(r[1],r[2]); kinds.setdefault(key,[0,99]); kinds[key][0]+=1; kinds[key][1]=min(kinds[key][1],r[3])
            order=lambda: any(all(e[p[i]][p[j]]>=0 for i in range(n) for j in range(i)) for p in itertools.permutations(range(n)))
            cyc+=not order()
        print(f'penta L={R.L:.4f} (tight 6.8819): {len(R.cycles())} triple overlaps, {good} admissible orders of {2**len(prs)}, {cyc} of them not realisable with constant heights;'
              f' (det, colouring dim) -> [count, fewest maxima] {kinds}')
    if mode=='control':
        # inadmissible orders must be caught (gap <= 0).  L1: pentagram, random signs.
        # L2, L3: random stacks with two layers exchanged
        V=[(math.sin(4*math.pi*k/5),math.cos(4*math.pi*k/5)) for k in range(5)]; L0=5*2*math.sin(2*math.pi/5)
        sc=3*5/math.tan(math.pi/5)/L0; R=Ribbon([(x*sc,y*sc) for x,y in V]); cnt={'L1':[0,0],'L2/L3':[0,0]}
        while cnt['L1'][0]<count:
            e=[[0]*5 for _ in range(5)]
            for f in range(5):
                for g in range(f):
                    if R.over[f][g]: e[f][g]=rng.choice((1,-1)); e[g][f]=-e[f][g]
            if not R.allowed(e): R.eps=e; cnt['L1'][0]+=1; cnt['L1'][1]+=R.check_embedding(rng,4000)<=0
        while cnt['L2/L3'][0]<count:
            Q=ribbon(*(random_stack(8,rng) if rng.random()<.5 else random_triangles(12,rng))); n=Q.n; a,b=rng.sample(range(n),2)
            p=list(range(n)); p[a],p[b]=b,a; e=[[Q.eps[p[f]][p[g]] if Q.over[f][g] else 0 for g in range(n)] for f in range(n)]
            if any(Q.over[f][g] and e[f][g]==0 for f in range(n) for g in range(n)): continue
            if not Q.allowed(e): Q.eps=e; cnt['L2/L3'][0]+=1; cnt['L2/L3'][1]+=Q.check_embedding(rng,4000)<=0
        print('control seed',seed,'inadmissible orders [tried, caught]:',cnt)
    if mode=='torus':
        q=seed; R=ribbon(*torus(q+1,q)); assert invariant(R.core3d(.05))[0][1:]==alex_torus(q+1,q),'not T(q+1,q)'
        r=test(R,rng,b=q,ndir=count,nknot=2); l,tt,N=proof_turns(R,40,rng)
        print(f'T({q+1},{q}): Alexander polynomial ok, {R.n} layers, L={R.L:.2f}, gap {r[0]:.1e}, fewest maxima over {count} directions: {r[3]} (bridge number {q});'
              f' proof curve: mean turns inside pieces {l:.2f} <= {2.4802*R.L:.1f}')
