// Exhaustive list of stacks of paper bands over one polygon, and the links they form. Integers only.
//   stacks tri m c | sq m c | right m c   [threads] [all]     m layers, c bands (c = 0: any number)
// Every layer lies over the same polygon and joins two of its sides; layers are joined by folds along the sides. Folds along one side are arcs in one page of an
// open book whose axis meets the layers: arcs of one page are nested or disjoint. Layers are numbered 0 .. m-1 from below.
//   tri    equilateral triangle of height 1, length 1/sqrt(3) for each layer; a band meets the sides in cyclic order 0 1 2 0 1 2 ...
//   sq     unit square, sides 0 1 2 3 in cyclic order, length 1 for each layer (a layer that joins adjacent sides is folded along a diagonal)
//   right  right isosceles triangle with legs 1, sides 0 = leg, 1 = hypotenuse, 2 = leg, length 1/2 for each layer; a band meets the sides in the order 0 1 2 1 ...
// Stacks that split at some height are skipped (their link is split) unless c = 0. For three bands with all linking numbers 0 the program computes
// Milnor's number mu(123); it is +-1 for the Borromean rings. For c > 0 and without `all` only one stack in every class under rotation of the axis is visited: the sequence
// of side pairs must be its own smallest rotation; it starts with the pair 01, or for sq with 02 if no layer joins adjacent sides. For sq also 01 must be the most frequent pair of adjacent sides.
// (The first version of 27 December missed the case 02, that is, all square stacks without diagonal folds.) Stacks with mu != 0 are printed once up to rotation of the axis, reflection and symmetries of the pages:
//   M mu | bands' sizes | page:a-b ...
#include <algorithm>
#include <atomic>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <mutex>
#include <set>
#include <string>
#include <thread>
#include <vector>
using namespace std;
enum { TRI, SQ, RIGHT };
int kind, M, CC, P, NL, D, W[9]; bool red; mutex mx; set<vector<int>> seen; map<vector<int>, long> hist;
// a job fixes the side pairs of the first D layers
struct S {
  int st[4][24], sz[4] = {0, 0, 0, 0}, mate[96], arc[24][4], pg[24][2], done = 0, let[24], per[25], cnt[6] = {0}; long leaves = 0, lk0 = 0, mu1 = 0; map<vector<int>, long> h; set<vector<int>> cand;
  // which layers may be joined by an arc of page p: tri and right need different types, except the legs of right
  bool fits(int p, int i, int j) const { if (kind == SQ) return true; if (kind == RIGHT && p != 1) return true; return pg[i][0] + pg[i][1] != pg[j][0] + pg[j][1]; }
  void leaf() {
    leaves++; int comp[24], ord[24][2], cs[8] = {0}, c = 0; memset(comp, -1, sizeof comp);
    // ord[i] = (page of arrival, page of departure) for the chosen orientation
    static thread_local vector<int> seq[8]; for (auto &v : seq) v.clear();
    for (int s = 0; s < M; s++) if (comp[s] < 0) { int i = s, in = pg[s][0]; do { int out = pg[i][0] + pg[i][1] - in; comp[i] = c; ord[i][0] = in; ord[i][1] = out; seq[c].push_back(i); cs[c]++; i = arc[i][out]; in = out; } while (i != s); c++; }
    // projection to a plane through the axis: pages u over, d under, on the same side; tri and right: 0 over 1, page 2 alone; sq: 0 over 3 on the left, 1 over 2 on the right
    int part[24][8]; int tot[8][8] = {{0}}; struct Ev { int o, sg, at; }; static thread_local vector<Ev> ev[8]; for (auto &v : ev) v.clear();
    for (int k = 0; k < c; k++) for (int i : seq[k]) { // arc from i to j on page p
      int p = ord[i][1], j = arc[i][p], o = kind == SQ ? (p == 3 ? 0 : p == 2 ? 1 : -1) : (p == 1 ? 0 : -1); for (int q = 0; q < c; q++) part[i][q] = tot[k][q];
      if (o < 0) continue; int lo = min(i, j), hi = max(i, j), dir = i < j ? 1 : -1, side = o == 1 ? -1 : 1;
      for (int t = i + dir; t != j; t += dir) { if (pg[t][0] != o && pg[t][1] != o) continue; int w = arc[t][o]; if (w > lo && w < hi) continue; // w is outside: one crossing
        int up = ord[t][1] == o ? (w > t ? 1 : -1) : (t > w ? 1 : -1), lower = min(t, w) < lo ? 1 : -1, sg = up * dir * lower * side, start = ord[t][1] == o ? t : w, q = comp[t]; ev[k].push_back({q, sg, start}); tot[k][q] += sg; } }
    vector<int> key; for (int a = 0; a < c; a++) for (int b = a + 1; b < c; b++) { if (tot[a][b] != tot[b][a]) { printf("linking numbers disagree\n"); exit(1); } }
    if (!CC) { // statistics for bands: sizes, largest number of partners, sorted |lk|
      vector<int> l; int deg = 0; for (int a = 0; a < c; a++) { int d = 0; for (int b = 0; b < c; b++) if (b != a && tot[a][b]) d++; deg = max(deg, d); for (int b = a + 1; b < c; b++) if (tot[a][b]) l.push_back(abs(tot[a][b])); }
      sort(l.begin(), l.end()); key = {c, *max_element(cs, cs + c), deg}; key.insert(key.end(), l.begin(), l.end()); h[key]++; return; }
    if (c != 3) return; if (tot[0][1] || tot[0][2] || tot[1][2]) return; lk0++;
    int mu[2]; for (int z = 0; z < 2; z++) { int A = z, B = z + 1, C = (z + 2) % 3; long m = 0, a = 0; // mu(ABC); the cyclic shift is a check
      for (auto &e : ev[C]) { if (e.o == A) { a += e.sg; m += e.sg * part[e.at][B]; } else if (e.o == B) m += e.sg * a - e.sg * part[e.at][A]; } mu[z] = m; }
    if (mu[0] != mu[1]) { printf("mu(123) = %d, mu(231) = %d\n", mu[0], mu[1]); exit(1); }
    if (!mu[0]) return; mu1++; cand.insert(canon(abs(mu[0]))); }
  vector<int> canon(int mu) const {
    vector<int> best; int np = kind == TRI ? 6 : kind == SQ ? 8 : 2;
    for (int r = 0; r < M; r++) for (int f = 0; f < 2; f++) for (int g = 0; g < np; g++) { vector<int> v(2 * M);
      for (int i = 0; i < M; i++) { int x = ((f ? M - 1 - i : i) + r) % M, a[2]; for (int k = 0; k < 2; k++) { int p = pg[i][k], q = kind == RIGHT ? (g ? 2 - p : p) : ((g & 1 ? P - p : p) + (g >> 1)) % P, w = arc[i][p], y = ((f ? M - 1 - w : w) + r) % M; a[k] = q * 32 + y; }
        v[2 * x] = min(a[0], a[1]); v[2 * x + 1] = max(a[0], a[1]); }
      if (best.empty() || v < best) best = v; }
    best.push_back(mu); return best; }
  void half(int i, int k, int first) { // decide page number k of layer i: open an arc or close the last open one
    if (k == 2) { next(i + 1, first); return; }
    int p = pg[i][k], e = 4 * i + p;
    if (sz[p]) { int j = st[p][sz[p] - 1], f = 4 * j + p; if (j != i && fits(p, i, j)) { int x = mate[e], y = mate[f]; bool cl = x == f;
        if (!(cl && CC && done == CC)) { sz[p]--; arc[i][p] = j; arc[j][p] = i; if (cl) done++; else { mate[x] = y; mate[y] = x; } half(i, k + 1, first); if (cl) done--; else { mate[x] = e; mate[y] = f; } st[p][sz[p]++] = j; } } }
    if (sz[p] < M - 1 - i) { st[p][sz[p]++] = i; half(i, k + 1, first); sz[p]--; } }
  void layer(int i, int a, int b, int first) { pg[i][0] = a; pg[i][1] = b; mate[4 * i + a] = 4 * i + b; mate[4 * i + b] = 4 * i + a; half(i, 0, first); }
  void next(int i, int first) { int o = 0; for (int p = 0; p < P; p++) o += sz[p]; if (o > 2 * (M - i)) return;
    if (i == M) { if (CC && done != CC) return; if (red && (M % per[M] || (kind == SQ && max({cnt[2], cnt[3], cnt[5]}) > cnt[0]))) return; leaf(); return; }
    if (CC && i && (!o || done == CC)) return;
    int c = 0; for (int a = 0; a < P; a++) for (int b = a + 1; b < P; b++) { if (kind == RIGHT && a == 0 && b == 2) continue; int l = c++;
      if (i < D && first / W[i] % NL != l) continue;
      if (red) { if (!i) { if (l > (kind == SQ ? 1 : 0)) continue; per[1] = 1; } else { int q = per[i], w = let[i - q]; if (l < w) continue; per[i + 1] = l == w ? q : i + 1; } }
      let[i] = l; cnt[l]++; layer(i, a, b, first); cnt[l]--; } }
};
int main(int n, char **v) {
  if (n < 4) return 1; kind = v[1][0] == 't' ? TRI : v[1][0] == 's' ? SQ : RIGHT; M = atoi(v[2]); CC = atoi(v[3]); P = kind == SQ ? 4 : 3; red = CC && !(n > 5); int T = n > 4 ? atoi(v[4]) : 4; NL = kind == SQ ? 6 : kind == TRI ? 3 : 2; D = min(M, kind == SQ ? 4 : kind == TRI ? 6 : 8); W[D - 1] = 1; for (int i = D - 1; i; i--) W[i - 1] = W[i] * NL; atomic<int> job{0}; vector<thread> th; long L = 0, Z = 0, U = 0;
  for (int t = 0; t < T; t++) th.emplace_back([&] { for (int j; (j = job++) < W[0] * NL;) { S s; s.next(0, j); lock_guard<mutex> g(mx); L += s.leaves; Z += s.lk0; U += s.mu1; for (auto &x : s.h) hist[x.first] += x.second; seen.insert(s.cand.begin(), s.cand.end()); } });
  for (auto &t : th) t.join();
  for (auto &x : seen) { printf("M %d |", x.back()); for (int i = 0; i < M; i++) for (int k = 0; k < 2; k++) { int p = x[2 * i + k] / 32, j = x[2 * i + k] % 32; if (i < j) printf(" %d:%d-%d", p, i, j); } printf("\n"); }
  for (auto &x : hist) { printf("H bands %d, largest band %d, most partners %d, linking numbers", x.first[0], x.first[1], x.first[2]); for (size_t i = 3; i < x.first.size(); i++) printf(" %d", x.first[i]); printf(": %ld\n", x.second); }
  printf("E %s layers %d bands %d: stacks %ld, all linking numbers 0: %ld, mu != 0: %ld, up to symmetry %zu\n", v[1], M, CC, L, Z, U, seen.size());
}
