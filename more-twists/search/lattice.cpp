// All foldings whose pieces are triangles and whose crease angles are multiples of 180/N degrees.
// lattice N m lam_max [smallest n]  -> lines "R lam n N | j_1..j_m | matrix up"; for every closed folding the largest n over all layer orders with unknotted core (floating point)
#include <vector>
#include <complex>
#include <map>
#include <random>
#include <algorithm>
#include <numeric>
#include <cstdio>
#include <cstdlib>
#include <cmath>
using namespace std; typedef complex<double> C; typedef vector<C> Poly; const double E=1e-7;
int N,M; double LM; int nmin; vector<double> ct; vector<int> J; map<int,double> best; long closed_=0,solved=0,cut_=0,knots_=0;
double cr(C a,C b){return a.real()*b.imag()-a.imag()*b.real();} double dt(C a,C b){return a.real()*b.real()+a.imag()*b.imag();}
double area(const Poly&p){double s=0;for(size_t i=0;i<p.size();i++)s+=cr(p[i],p[(i+1)%p.size()]);return s/2;}
Poly clip(Poly A,const Poly&B){for(size_t k=0;k<B.size();k++){C a=B[k],e=B[(k+1)%B.size()]-a;if(abs(e)<1e-9)continue;Poly o;for(size_t i=0;i<A.size();i++){C p=A[i],q=A[(i+1)%A.size()];double x=cr(e,p-a),y=cr(e,q-a);if(x>=0)o.push_back(p);if((x>0&&y<0)||(x<0&&y>0))o.push_back(p+(q-p)*(x/(x-y)));}A=o;if(A.empty())return A;}return A;}
double inside(C a,C b,const Poly&P){double lo=0,hi=1;for(size_t k=0;k<P.size();k++){C p=P[k],e=P[(k+1)%P.size()]-p;double l=abs(e);if(l<1e-9)continue;double x=cr(e,a-p)/l-E,y=cr(e,b-p)/l-E;if(x<0&&y<0)return 0;if(x*y<0){double t=x/(x-y);if(x<0)lo=max(lo,t);else hi=min(hi,t);}}return max(0.,hi-lo)*abs(b-a);}
struct Con{int t;int v[4];int s[4];};
struct X{double a,b;int v,s;bool pos;};
struct Lay{vector<X> xs;long knotted=0;int m;vector<vector<int>> id;vector<Con> cs;vector<vector<int>> at;vector<int> val,coef,ord;int nv=0;int bestn=-99;vector<int> bv;long nodes=0,lim=400000;
 int g(int k,const Con&c,int w,int z){return (c.v[k]==w?z:val[c.v[k]])*c.s[k];}
 bool ok(const Con&c,int w,int z){int a=g(0,c,w,z),b=g(1,c,w,z);if(c.t==0)return a==b;int d=g(2,c,w,z);if(c.t==1)return !(a==b&&b==d);int e=g(3,c,w,z);return (a==b&&d==e)||(a==d&&b==e);} // t=2: a=up(i,k) b=up(i,k+1) d=up(i+1,k) e=up(i+1,k+1)
 int sz(const Con&c){return c.t==0?2:c.t==1?3:4;}
 bool prop(int v,vector<int>&tr){vector<int> q={v};while(!q.empty()){int x=q.back();q.pop_back();for(int ci:at[x]){Con&c=cs[ci];int un=-1,k=0;for(int i=0;i<sz(c);i++)if(!val[c.v[i]]){un=c.v[i];k++;}if(k==0){if(!ok(c,-1,0))return false;}else if(k==1){bool p=ok(c,un,1),n=ok(c,un,-1);if(!p&&!n)return false;if(p!=n){val[un]=p?1:-1;tr.push_back(un);q.push_back(un);}}}}return true;}
 // Alexander polynomial of the core at t=-1 and t=2 (up to a power of t); 1 = may be unknotted
 bool knot(){int n=xs.size();if(n<3)return false;vector<double> o(n),u(n);vector<int> sg(n);for(int k=0;k<n;k++){bool top=val[xs[k].v]*xs[k].s>0;o[k]=top?xs[k].a:xs[k].b;u[k]=top?xs[k].b:xs[k].a;sg[k]=top?xs[k].pos:!xs[k].pos;}
  vector<double> w=u;sort(w.begin(),w.end());auto arc=[&](double t){return int(lower_bound(w.begin(),w.end(),t-1e-12)-w.begin())%n;};
  for(double t:{-1.,2.}){vector<vector<double>> A(n,vector<double>(n,0));for(int k=0;k<n;k++){int i=arc(u[k]),p=i,q=(i+1)%n;if(!sg[k])swap(p,q);A[k][arc(o[k])]+=1-t;A[k][p]+=t;A[k][q]-=1;}
   double d=1;int r=n-1;for(int c=0;c<r;c++){int p=c;for(int k=c;k<r;k++)if(fabs(A[k][c])>fabs(A[p][c]))p=k;if(fabs(A[p][c])<1e-9){d=0;break;}swap(A[p],A[c]);d*=A[c][c];for(int k=c+1;k<r;k++){double f=A[k][c]/A[c][c];if(f)for(int l=c;l<r;l++)A[k][l]-=f*A[c][l];}}
   d=fabs(d);if(d<1e-9)return true;if(t<0){if(fabs(d-1)>1e-6)return true;}else{double l=log2(d);if(fabs(l-round(l))>1e-6)return true;}}
  return false;}
 void dfs(int now,int rem){if(++nodes>lim)return;int i=-1;for(int v:ord)if(!val[v]){i=v;break;}int s=0,r=0;for(int v=0;v<nv;v++)if(val[v])s+=val[v]*coef[v];else r+=abs(coef[v]);if(s+r<=bestn)return;if(i<0){if(knot()){knotted++;return;}bestn=s;bv=val;return;}int f=coef[i]>=0?1:-1;for(int z:{f,-f}){vector<int> tr={i};val[i]=z;if(prop(i,tr))dfs(0,0);for(int t:tr)val[t]=0;}}
};
void solve(double lam){closed_++;int m=M;vector<C> d(m),V(m+1);vector<double>k(m);C dir=1;V[0]=0;vector<double> L(m);for(int i=0;i<m;i++)k[i]=ct[J[i]]/2;
 vector<Poly> P(m);for(int i=0;i<m;i++){double kp=k[(i+m-1)%m];d[i]=dir;L[i]=fabs(k[i]+kp);V[i+1]=V[i]+dir*L[i];C n=dir*C(0,1);auto A=[&](double x,double y){return V[i]+dir*x+n*y;};P[i]={A(kp,-.5),A(L[i]-k[i],-.5),A(L[i]+k[i],.5),A(-kp,.5)};dir*=polar(1.,2*M_PI*J[i]/N);}
 for(int i=0;i<m;i++)if(area(P[i])<1e-6)return;
 Lay Y;Y.m=m;Y.id.assign(m,vector<int>(m,-1));vector<vector<Poly>> O(m,vector<Poly>(m));vector<pair<int,int>> pr;for(int i=0;i<m;i++)for(int j=i+1;j<m;j++){O[i][j]=clip(P[i],P[j]);if(O[i][j].size()>2&&area(O[i][j])>1e-6){Y.id[i][j]=Y.nv++;pr.push_back({i,j});}}
 auto K=[&](int a,int b,int&v,int&s){if(a<b){v=Y.id[a][b];s=1;}else{v=Y.id[b][a];s=-1;}};auto add=[&](int t,vector<pair<int,int>> q){Con c;c.t=t;for(size_t i=0;i<q.size();i++){K(q[i].first,q[i].second,c.v[i],c.s[i]);if(c.v[i]<0)return;}Y.cs.push_back(c);};
 for(int i=0;i<m;i++)for(int q=0;q<m;q++)if(q!=i&&q!=(i+1)%m&&inside(P[i][1],P[i][2],P[q])>1e-6)add(0,{{q,i},{q,(i+1)%m}});
 for(int i=0;i<m;i++)for(int q=i+1;q<m;q++){C a=P[i][1],e=P[i][2]-a,b=P[q][1],c=P[q][2];double l=abs(e);e/=l;if(fabs(cr(e,b-a))<E&&fabs(cr(e,c-a))<E){double x=dt(e,b-a),y=dt(e,c-a);if(min(l,max(x,y))-max(0.,min(x,y))>1e-6){int i1=(i+1)%m,q1=(q+1)%m;if(i1==q||q1==i)return;C ci=(P[i][0]+P[i][1]+P[i][2]+P[i][3])/4.,cq=(P[q][0]+P[q][1]+P[q][2]+P[q][3])/4.;if(cr(e,ci-a)*cr(e,cq-a)>0)add(2,{{i,q},{i,q1},{i1,q},{i1,q1}});}}}
 for(int i=0;i<m;i++)for(int j=i+1;j<m;j++)for(int q=j+1;q<m;q++)if(Y.id[i][j]>=0&&Y.id[j][q]>=0&&Y.id[i][q]>=0){Poly T=clip(O[i][j],P[q]);if(T.size()>2&&area(T)>1e-6)add(1,{{i,j},{j,q},{q,i}});}
 Y.at.assign(Y.nv,{});for(size_t c=0;c<Y.cs.size();c++)for(int i=0;i<Y.sz(Y.cs[c]);i++)Y.at[Y.cs[c].v[i]].push_back(c);
 mt19937 R(12345);uniform_real_distribution<double> U(.1,.9);vector<C> W(m);for(int i=0;i<m;i++)W[(i+1)%m]=P[i][1]+(P[i][2]-P[i][1])*U(R);Y.coef.assign(Y.nv,0);
 auto addc=[&](int a,int b,int s){int v,g;K(a,b,v,g);if(v>=0)Y.coef[v]+=s*g;};
 for(int i=0;i<m;i++){C u=W[(i+1)%m]-W[i],w=W[(i+2)%m]-W[(i+1)%m];addc(i,(i+1)%m,cr(u,w)>0?1:-1);}
 for(int i=0;i<m;i++)for(int j=i+2;j<m;j++){if(i==0&&j==m-1)continue;C u=W[i+1]-W[i],w=W[(j+1)%m]-W[j],r=W[j]-W[i];double z=cr(u,w);if(fabs(z)<1e-14)continue;double s=cr(r,w)/z,t=cr(r,u)/z;if(s>0&&s<1&&t>0&&t<1){addc(i,j,z>0?2:-2);int v,g;K(i,j,v,g);if(v>=0)Y.xs.push_back({i+s,j+t,v,g,z>0});}}
 int tot=0;for(int c:Y.coef)tot+=abs(c);if(tot<nmin)return;bool any=false;for(int q=nmin;q<=tot;q++)if((q-m)%2==0&&(!best.count(q)||lam<best[q]-1e-7))any=true;if(!any)return;
 Y.val.assign(Y.nv,0);Y.ord.resize(Y.nv);iota(Y.ord.begin(),Y.ord.end(),0);stable_sort(Y.ord.begin(),Y.ord.end(),[&](int a,int b){return Y.at[a].size()+3*abs(Y.coef[a])>Y.at[b].size()+3*abs(Y.coef[b]);});Y.bestn=nmin-1;solved++;Y.dfs(0,0);if(Y.nodes>Y.lim)cut_++;knots_+=Y.knotted;
 if(Y.bestn>=nmin){int n=Y.bestn;if(!best.count(n)||lam<best[n]-1e-7){best[n]=lam;printf("R %.9f %d %d |",lam,n,N);for(int j:J)printf(" %d",j);printf(" |");for(int i=0;i<m;i++){printf(" ");for(int j=0;j<m;j++){int v=0,s=0;if(i!=j)K(i,j,v,s);printf("%c",i==j||v<0?'0':Y.bv[v]*s>0?'+':'-');}}printf("\n");fflush(stdout);}}
}
void rec(int i,double lam,C pos,int rot){ // J[0..i-1] are chosen; piece q lies between the creases q-1 and q
 if(lam>LM+1e-9)return;if(i==M){if(rot%N)return;double l=lam+fabs(ct[J[0]]+ct[J[M-1]])/2;if(l>LM+1e-9)return;C p=0,dir=1;for(int q=0;q<M;q++){p+=dir*(fabs(ct[J[q]]+ct[J[(q+M-1)%M]])/2);dir*=polar(1.,2*M_PI*J[q]/N);}if(abs(p)>1e-7)return;
  vector<int> a=J;for(int f=0;f<4;f++){vector<int> b=a;if(f&1)for(int&x:b)x=N-x;if(f&2)reverse(b.begin(),b.end());for(int r=0;r<M;r++){rotate(b.begin(),b.begin()+1,b.end());if(b<a)return;}}solve(l);return;}
 for(int j=(i?J[0]:1);j<N;j++){double w=i?fabs(ct[j]+ct[J[i-1]])/2:0;if(i&&w<1e-9)continue;J[i]=j;rec(i+1,lam+w,pos,rot+j);}
}
int main(int c,char**v){N=atoi(v[1]);M=atoi(v[2]);LM=atof(v[3]);nmin=c>4?atoi(v[4]):1;ct.resize(N);for(int j=1;j<N;j++)ct[j]=1/tan(M_PI*j/N);J.resize(M);rec(0,0,0,0);printf("E N=%d m=%d closed %ld solved %ld cut off %ld knotted %ld\n",N,M,closed_,solved,cut_,knots_);}
