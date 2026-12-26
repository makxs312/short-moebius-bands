// Search for short flat-folded paper bands (width 1) with a given number of half-twists.
// Build:  g++ -O3 -march=native -o band_search band_search.cpp
// Run:    GLOB=1 TOL=0.0005 ./band_search SECONDS SEED FOLDS HALFTWISTS [FOLDS HALFTWISTS ...]
//   FOLDS and HALFTWISTS must have the same parity, FOLDS from 3 to 11.
//   TOL   safety distance: every "does not touch" condition must hold with this margin (default 1e-9)
//   GLOB  if set, the pieces must stack in one global order; without it cyclic stacks (like box flaps) are allowed
// Output: length, centre-line polygon V, matrix UP ('+': row piece above column piece).
// Method: simulated annealing over the polygon; for each polygon the layer order is found by constraint search:
//   a piece crossed by a crease lies above both joined pieces or below both; three pieces with a common area are ordered without a cycle.
// Flat-folded band of width 1 around a closed planar polygon. Pieces = trapezoids between creases. Layer order by constraint search.
// half-twists h = sum over adjacent pieces sgn cross(over,under) + 2 * sum over other core crossings sgn cross(over,under)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <chrono>
#include <algorithm>
using namespace std; struct V{double x,y;}; static V operator+(V a,V b){return{a.x+b.x,a.y+b.y};} static V operator-(V a,V b){return{a.x-b.x,a.y-b.y};} static V operator*(V a,double t){return{a.x*t,a.y*t};}
static double cr(V a,V b){return a.x*b.y-a.y*b.x;} static double dt(V a,V b){return a.x*b.x+a.y*b.y;} static double nr(V a){return hypot(a.x,a.y);}
mt19937_64 rng; double U(){return (rng()>>11)*(1.0/9007199254740992.0);} double G(){static normal_distribution<double> d;return d(rng);}
double EPS=1e-9; double DEL=1e-5; const int M=14;
struct Poly{int n;V p[16];};
static void clip(const Poly&a,const Poly&q,Poly&o){ // q counter-clockwise convex; keep points with signed distance >= -EPS
  Poly c=a; for(int e=0;e<q.n&&c.n;e++){V A=q.p[e],D=q.p[(e+1)%q.n]-A;double L=nr(D);if(L<1e-14)continue;D=D*(1/L);o.n=0;for(int i=0;i<c.n;i++){V P=c.p[i],Q=c.p[(i+1)%c.n];double s=cr(D,P-A)+EPS,t=cr(D,Q-A)+EPS;if(s>=0)o.p[o.n++]=P;if((s>0&&t<0)||(s<0&&t>0))o.p[o.n++]=P+(Q-P)*(s/(s-t));}c=o;} o=c;}
struct Sol{int up[M][M];};
int N; int target; bool GLOB=getenv("GLOB")!=nullptr; long evals=0;
struct UF{int p[96];int s[96];int f(int a,int&sg){sg=1;while(p[a]!=a){sg*=s[a];a=p[a];}return a;}};
static long long pw(long long a,long long e,long long p){long long r=1;a%=p;if(a<0)a+=p;while(e){if(e&1)r=r*a%p;a=a*a%p;e>>=1;}return r;}
struct Cross{int i,j;double ti,tj;int s;};
bool unknot(const vector<Cross>&C,const Sol&S){int m=C.size();if(m<=2)return true;struct E{double t;int c;bool over;};vector<E>ev;for(int k=0;k<m;k++){bool io=S.up[C[k].i][C[k].j]>0;ev.push_back({C[k].i+C[k].ti,k,io});ev.push_back({C[k].j+C[k].tj,k,!io});}sort(ev.begin(),ev.end(),[](const E&a,const E&b){return a.t<b.t;});vector<int>ov(m),in(m),out(m);int arc=0;for(auto&e:ev){if(e.over)ov[e.c]=arc%m;else{in[e.c]=arc%m;arc++;out[e.c]=arc%m;}}
  for(long long t:{-1LL,3LL,5LL}){const long long p=1000000007;vector<vector<long long>>A(m,vector<long long>(m,0));for(int k=0;k<m;k++){int sg=C[k].s*(S.up[C[k].i][C[k].j]>0?1:-1);long long T=(t%p+p)%p;A[k][ov[k]]=(A[k][ov[k]]+1-T+p)%p;int a=in[k],b=out[k];if(sg<0)swap(a,b);A[k][a]=(A[k][a]+T)%p;A[k][b]=(A[k][b]+p-1)%p;}long long det=1;int q=m-1;for(int c=0;c<q;c++){int r=c;while(r<q&&!A[r][c])r++;if(r==q){det=0;break;}if(r!=c){swap(A[r],A[c]);det=p-det;}det=det*A[c][c]%p;long long iv=pw(A[c][c],p-2,p);for(int i=c+1;i<q;i++)if(A[i][c]){long long f=A[i][c]*iv%p;for(int j=c;j<q;j++)A[i][j]=(A[i][j]+p-f*A[c][j]%p)%p;}}bool ok=false;long long T=(t%p+p)%p,x=1,iv=pw(T,p-2,p),y=1;for(int k=0;k<=2*m&&!ok;k++){if(det==x||det==(p-x)%p||det==y||det==(p-y)%p)ok=true;x=x*T%p;y=y*iv%p;}if(!ok)return false;}return true;}
// returns length if target reachable, else -1
double eval(const V*v,Sol*out=nullptr){evals++;int n=N;V d[M];double l[M],k[M];double L=0;for(int i=0;i<n;i++){V e=v[(i+1)%n]-v[i];l[i]=nr(e);if(l[i]<1e-7)return -1;d[i]=e*(1/l[i]);L+=l[i];}
 for(int i=0;i<n;i++){int j=(i+1)%n;double c=cr(d[i],d[j]),s=dt(d[i],d[j]);if(1-s<1e-9||fabs(c)<1e-9)return -1;k[j]=c/(2*(1-s));} // crease at v[j]
 Poly P[M];for(int i=0;i<n;i++){double ks=k[i],ke=k[(i+1)%n];if(l[i]<fabs(ks+ke)+DEL)return -1;V nn={-d[i].y,d[i].x};P[i].n=4;P[i].p[0]=v[i]+d[i]*ks-nn*.5;P[i].p[1]=v[i]+d[i]*(l[i]-ke)-nn*.5;P[i].p[2]=v[i]+d[i]*(l[i]+ke)+nn*.5;P[i].p[3]=v[i]-d[i]*ks+nn*.5;}
 static int id[M][M];int nv=0;Poly I[96];int va[96],vb[96];for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){Poly o;clip(P[i],P[j],o);id[i][j]=id[j][i]=-1;if(o.n){id[i][j]=id[j][i]=nv;I[nv]=o;va[nv]=i;vb[nv]=j;nv++;}}
 UF u;for(int i=0;i<nv;i++){u.p[i]=i;u.s[i]=1;}
 for(int c=0;c<n;c++){int i=c,j=(c+1)%n;V A=P[i].p[1],B=P[i].p[2];for(int q=0;q<n;q++)if(q!=i&&q!=j){double t0=0,t1=1;bool in=true;for(int e=0;e<4&&in;e++){V O=P[q].p[e],D=P[q].p[(e+1)%4]-O;double Lq=nr(D);if(Lq<1e-14)continue;D=D*(1/Lq);double a=cr(D,A-O)+EPS,b=cr(D,B-O)+EPS;if(a<0&&b<0)in=false;else if(a<0)t0=max(t0,a/(a-b));else if(b<0)t1=min(t1,a/(a-b));}if(!in||t0>t1)continue;int x=id[q][i],y=id[q][j];if(x<0||y<0)continue;int sx=q<i?1:-1,sy=q<j?1:-1;int s1,s2;int r1=u.f(x,s1),r2=u.f(y,s2);int rel=sx*sy*s1*s2;if(r1==r2){if(rel<0)return -1;}else{u.p[r1]=r2;u.s[r1]=rel;}}}
 double w[96]={0};vector<Cross>C;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){if(id[i][j]<0)continue;double c=cr(d[i],d[j]);int s=c>0?1:-1;bool adj=j==i+1||(i==0&&j==n-1);if(adj)w[id[i][j]]=s;else{double ti=cr(v[j]-v[i],d[j])/c,tj=cr(v[j]-v[i],d[i])/c;if(ti>0&&ti<l[i]&&tj>0&&tj<l[j]){w[id[i][j]]=2*s;C.push_back({i,j,ti/l[i],tj/l[j],s});}}}
 int cls[96],sg[96];vector<int>roots;double W[96]={0};int idx[96];for(int i=0;i<nv;i++){int s;int r=u.f(i,s);cls[i]=r;sg[i]=s;W[r]+=s*w[i];}for(int i=0;i<nv;i++)if(cls[i]==i)roots.push_back(i);sort(roots.begin(),roots.end(),[&](int a,int b){return fabs(W[a])>fabs(W[b]);});int R=roots.size();for(int i=0;i<R;i++)idx[roots[i]]=i;
 double rem[97];rem[R]=0;for(int i=R-1;i>=0;i--)rem[i]=rem[i+1]+fabs(W[roots[i]]);if(rem[0]<target)return -1;
 struct T3{int a,b,c;};vector<vector<T3>>tr(R+1);for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)if(id[i][j]>=0)for(int q=j+1;q<n;q++)if(id[i][q]>=0&&id[j][q]>=0){Poly o;clip(I[id[i][j]],P[q],o);if(!o.n)continue;T3 t{id[i][j],id[j][q],id[i][q]};int m=max(idx[cls[t.a]],max(idx[cls[t.b]],idx[cls[t.c]]));tr[m].push_back(t);}
 int as[96];int nodes=0,sols=0;bool found=false;Sol S;auto val=[&](int x){return sg[x]*as[idx[cls[x]]];};
 auto rec=[&](auto&&self,int i,double h)->void{if(found||++nodes>4000||sols>12)return;if(h+rem[i]<target-1e-9||h-rem[i]>target+1e-9)return;if(i==R){if(GLOB){int up[M][M]={{0}},dg[M]={0};for(int x=0;x<nv;x++){int a=va[x],b=vb[x];if(val(x)<0)swap(a,b);up[a][b]=1;dg[b]++;}int done=0;bool us[M]={0};for(;;){int q=-1;for(int a=0;a<n;a++)if(!us[a]&&!dg[a]){q=a;break;}if(q<0)break;us[q]=true;done++;for(int b=0;b<n;b++)if(up[q][b])dg[b]--;}if(done<n)return;}sols++;for(int x=0;x<nv;x++){S.up[va[x]][vb[x]]=val(x);S.up[vb[x]][va[x]]=-val(x);}if(unknot(C,S))found=true;return;}int first=W[roots[i]]>=0?1:-1;for(int z=0;z<2&&!found;z++){as[i]=z?-first:first;bool ok=true;for(auto&t:tr[i]){int a=val(t.a),b=val(t.b),c=val(t.c);if(a==b&&c!=a){ok=false;break;}}if(ok)self(self,i+1,h+as[i]*W[roots[i]]);}};
 for(auto&r:S.up)for(int&z:r)z=0;rec(rec,0,0);if(!found)return -1;if(out)*out=S;return L;}
int main(int ac,char**av){if(getenv("TOL")){EPS=atof(getenv("TOL"));DEL=10*EPS;}double sec=atof(av[1]);rng.seed(atoi(av[2]));for(int a=3;a+1<ac;a+=2){N=atoi(av[a]);target=atoi(av[a+1]);double best=1e9;V bv[M];Sol bs;int starts=0;evals=0;auto t0=chrono::steady_clock::now();auto el=[&]{return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  while(el()<sec){V v[M];double L=-1;long g=0;while(L<0&&el()<sec&&g++<400000){double r=.6+1.6*U();if(U()<.5){for(int i=0;i<N;i++)v[i]={r*G()*.7,r*G()*.7};}else{int st=1+rng()%(N/2);double ph=U()*6.283;for(int i=0;i<N;i++){double an=ph+6.283185307*st*i/N;v[i]={r*cos(an)+.25*G(),r*sin(an)+.25*G()};}}L=eval(v);}if(L<0)break;starts++;double sb=L;V sv[M];copy(v,v+N,sv);double T=.15,s=.1;int acc=0,tot=0;int IT=getenv("IT")?atoi(getenv("IT")):60000;for(int it=0;it<IT&&el()<sec;it++){T=.15*pow(1e-3,(double)it/IT);V y[M];copy(v,v+N,y);double r=U();if(r<.45){int i=rng()%N;y[i]=y[i]+V{s*G(),s*G()};}else if(r<.65){int i=rng()%N,j=(i+1)%N;V t{s*G(),s*G()};y[i]=y[i]+t;y[j]=y[j]+t;}else if(r<.8){double f=1-fabs(G())*s*.2;for(int i=0;i<N;i++)y[i]=y[i]*f;}else for(int i=0;i<N;i++)y[i]=y[i]+V{s*G()*.4,s*G()*.4};double q=eval(y);tot++;if(q>0&&(q<L||U()<exp((L-q)/T))){L=q;copy(y,y+N,v);acc++;if(L<sb){sb=L;copy(v,v+N,sv);}if(L<best){best=L;copy(v,v+N,bv);}}if(tot==200){double ar=acc/200.;s*=ar>.3?1.3:.75;s=min(.5,max(1e-7,s));tot=acc=0;}}if(el()<sec){Sol ss;if(eval(sv,&ss)>0){printf("S %.6f",sb);for(int i=0;i<N;i++)printf(" %.9f %.9f",sv[i].x,sv[i].y);printf(" ");for(int i=0;i<N;i++)for(int j=0;j<N;j++)printf("%c",ss.up[i][j]>0?'+':ss.up[i][j]<0?'-':'0');puts("");}}}
  if(best<1e8){eval(bv,&bs);printf("half-twists %d | folds %d | starts %d | evals %ld | shortest %.5f\n  V",target,N,starts,evals,best);for(int i=0;i<N;i++)printf(" %.9f,%.9f",bv[i].x,bv[i].y);printf("\n  UP");for(int i=0;i<N;i++){printf(" ");for(int j=0;j<N;j++)printf("%c",bs.up[i][j]>0?'+':bs.up[i][j]<0?'-':'0');}puts("");}else printf("half-twists %d | folds %d | none found | evals %ld\n",target,N,evals);fflush(stdout);}}
