"""Figure 1: the tube |g-h| <= |F-x| and the lazy curve.  Writes fig_tube.tex (TikZ,
used by paper.tex) and fig_tube.svg (preview).  Standard library only."""
# vertices (s, h, F); |dF| <= |dh| on every edge; the tube is drawn for x = 0
V=[(0,0,1.0),(1.3,1.25,.55),(2.0,.55,.85),(3.9,2.75,-.55),(4.9,1.75,-.95),(5.8,2.6,-.6),(7.3,.7,.25),(8.6,2.15,.4),(9.4,1.45,.7)]
assert all(abs(q[2]-p[2])<=abs(q[1]-p[1]) for p,q in zip(V,V[1:]))
N=400; S=[];H=[];LO=[];HI=[]; G=[]; g=V[0][1]; turns=[]; last=0; pinch=[]
for p,q in zip(V,V[1:]):
    up=q[1]>p[1]
    if p[2]*q[2]<0: t=p[2]/(p[2]-q[2]); pinch.append((p[0]+t*(q[0]-p[0]),p[1]+t*(q[1]-p[1])))
    for i in range(N+1):
        t=i/N; s,h,F=(a+t*(b-a) for a,b in zip(p,q)); lo,hi=h-abs(F),h+abs(F); n=min(max(g,lo),hi)
        if abs(n-g)>1e-9:
            d=1 if n>g else -1
            if last and d!=last: turns.append((s,g))
            last=d
        g=n; S.append(s);H.append(h);LO.append(lo);HI.append(hi);G.append(g)
def simp(P):
    out=[P[0]]
    for a,b in zip(P[1:],P[2:]):
        o=out[-1]
        if abs((a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0]))>1e-6: out.append(a)
    return out+[P[-1]]
L=lambda Y: simp(list(zip(S,Y))); lo,hi,gg=L(LO),L(HI),L(G); hh=[(a,b) for a,b,_ in V]
print('turns of h:',len(V)-2,' turns of the lazy curve:',len(turns),' pinch points:',len(pinch))
sx,sy=1.55,1.12
T=lambda P:' -- '.join('(%.3f,%.3f)'%(a*sx,b*sy) for a,b in P)
def lab(x,y,t,pos): return r'\node[%s] at (%.3f,%.3f) {%s};'%(pos,x*sx,y*sy,t)
tex=[r'\begin{tikzpicture}[line join=round,font=\small]',
 r'\fill[blue!12] %s -- cycle;'%T(lo+hi[::-1]), r'\draw[blue!45,line width=.4pt] %s;'%T(lo), r'\draw[blue!45,line width=.4pt] %s;'%T(hi),
 r'\draw[gray!80!black,dashed,line width=.6pt] %s;'%T(hh), r'\draw[red!75!black,line width=1.5pt] %s;'%T(gg)]
for a,b in turns: tex.append(r'\fill[red!75!black] (%.3f,%.3f) circle (2.2pt);'%(a*sx,b*sy))
for a,b in pinch: tex.append(r'\draw[blue!60!black,fill=white,line width=.6pt] (%.3f,%.3f) circle (1.9pt);'%(a*sx,b*sy))
yb=min(LO)-.25
at=lambda Y,x: Y[min(range(len(S)),key=lambda i:abs(S[i]-x))]
labels=[(1.3,at(H,1.3)+.03,'$h$','above,text=gray!50!black'),(.55,at(G,.55)-.02,'$g$','below,text=red!75!black'),
 (4.95,at(HI,4.9)+.42,r'tube $|g-h|\le|F-x|$','above,text=blue!60!black'),(pinch[0][0]+.06,pinch[0][1]-.1,r'$F=x$','right,text=blue!60!black'),
 (turns[0][0],turns[0][1]+.06,'turn','above,text=red!75!black'),(turns[1][0]+.05,turns[1][1]-.08,'turn','below,text=red!75!black')]
tex+=[lab(*q) for q in labels]
tex+=[r'\draw[->] (0,%.3f) -- (%.3f,%.3f) node[right] {$s$};'%(yb*sy,9.55*sx*.92,yb*sy),r'\end{tikzpicture}']
open('fig_tube.tex','w').write('% written by figure_tube.py\n'+'\n'.join(tex)+'\n')
k=70; P=lambda Q:' '.join('%.1f,%.1f'%(30+a*sx*k*.8,330-b*sy*k*.8) for a,b in Q)
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 460" width="900" height="460"><rect width="900" height="460" fill="white"/>',
 f'<polygon points="{P(lo+hi[::-1])}" fill="#dfe6fb" stroke="#8fa3e6"/>',f'<polyline points="{P(hh)}" fill="none" stroke="#666" stroke-dasharray="6 4"/>',
 f'<polyline points="{P(gg)}" fill="none" stroke="#b01818" stroke-width="3"/>']
svg+=['<circle cx="%s" cy="%s" r="5" fill="#b01818"/>'%tuple(P([q]).split(',')) for q in turns]+['<circle cx="%s" cy="%s" r="4" fill="white" stroke="#224"/>'%tuple(P([q]).split(',')) for q in pinch]
svg+=['<text x="%s" y="%s" font-size="16">%s</text>'%(*P([(x,y)]).split(','),t.replace('$','').replace(r'\\le','≤').replace('&','&amp;').replace('<','&lt;')) for x,y,t,_ in labels]
open('fig_tube.svg','w').write('\n'.join(svg)+'</svg>')
