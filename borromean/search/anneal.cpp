// Simulated annealing for three folded strips of width 1 whose centre lines have linking numbers 0 and mu(123) = +-1. Floating point; finds candidates, proves nothing.
//   anneal SECONDS SEED STEPS m1 m2 m3     m_k = number of pieces of band k (2, 3, ...; odd = Moebius band)
//   anneal 0 0 0 m1 m2 m3 heights... x y ...     evaluates one state
// State: three closed polygons (centre lines) and one order of all pieces by height. Energy = length + weight * (violation of (0) and (a), see SMOOTHING.md) . Steps that change the link invariants are refused.
// Output: "S length violation | m1 m2 m3 | heights | x y of all vertices"; piece i of a band runs from its vertex i to its vertex i+1. squeeze_link.py finishes the work.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <random>
#include <vector>
using namespace std; struct V { double x, y; }; static V operator+(V a, V b) { return {a.x + b.x, a.y + b.y}; } static V operator-(V a, V b) { return {a.x - b.x, a.y - b.y}; } static V operator*(V a, double t) { return {a.x * t, a.y * t}; }
static double cr(V a, V b) { return a.x * b.y - a.y * b.x; } static double dt(V a, V b) { return a.x * b.x + a.y * b.y; }
mt19937_64 rng; double U() { return (rng() >> 11) * (1.0 / 9007199254740992.0); } double G() { static normal_distribution<double> d; return d(rng); }
const int X = 40; int N, m[3], off[4], nx[X], pr[X], bd[X]; struct St { V v[X]; int z[X]; };
const double DEL = .004; // creases must keep this distance from the layers between their ends. With DEL = 0 the program finds false links of length 8 whose creases coincide
const double STEP = .3; // every crossing costs at least this much: otherwise bands of length 0 cross each other for free
struct Val { double L, viol, top; };
int invariants(const St &s, const V *d, int lk[3]) { // returns mu(123) if the linking numbers vanish
  struct C { int c, sg; double tu; int oi; double to; }; static vector<C> un[3]; for (auto &u : un) u.clear(); int tot[3][3] = {{0}};
  for (int i = 0; i < N; i++) for (int j = i + 1; j < N; j++) { if (bd[i] == bd[j]) { continue; } double c = cr(d[i], d[j]); if (fabs(c) < 1e-12) continue; V r = s.v[j] - s.v[i]; double a = cr(r, d[j]) / c, b = cr(r, d[i]) / c; if (a <= 0 || a >= 1 || b <= 0 || b >= 1) continue;
      bool iu = s.z[i] > s.z[j]; int sg = (c > 0) == iu ? 1 : -1; int lo = iu ? j : i, up = iu ? i : j; un[bd[lo]].push_back({bd[up], sg, lo + (iu ? b : a), up, up + (iu ? a : b)}); tot[bd[lo]][bd[up]] += sg; }
  lk[0] = tot[0][1]; lk[1] = tot[0][2]; lk[2] = tot[1][2]; if (lk[0] || lk[1] || lk[2] || tot[1][0] || tot[2][0] || tot[2][1]) return 0;
  auto before = [&](int k, double t, int l) { int q = 0; for (auto &u : un[k]) if (u.c == l && u.tu < t) q += u.sg; return q; };
  auto &w = un[2]; sort(w.begin(), w.end(), [](const C &a, const C &b) { return a.tu < b.tu; }); int mu = 0, a = 0; for (auto &u : w) { if (u.c == 0) { a += u.sg; mu += u.sg * before(0, u.to, 1); } else mu += u.sg * a - u.sg * before(1, u.to, 0); } return mu; }
Val eval(const St &s, double lim) { // lim: stop as soon as the violation is larger
  V d[X], e[X]; double l[X], k[X]; Val r{0, 0, 0}; for (int i = 0; i < N; i++) { d[i] = s.v[nx[i]] - s.v[i]; l[i] = hypot(d[i].x, d[i].y); if (l[i] < 1e-9) return {1e9, 1e9, 9}; e[i] = d[i] * (1 / l[i]); r.L += l[i]; }
  for (int i = 0; i < N; i++) { double c = cr(e[pr[i]], e[i]), q = dt(e[pr[i]], e[i]); if (1 - q < 1e-6) return {1e9, 1e9, 9}; k[i] = c / (2 * (1 - q)); } // crease at vertex i
  V P[X][4]; for (int i = 0; i < N; i++) { double a = k[i], b = k[nx[i]], u = fabs(a + b) + DEL - l[i]; if (u > 0) r.viol += u; V n{-e[i].y * .5, e[i].x * .5}; V E = s.v[nx[i]]; P[i][0] = s.v[i] + e[i] * a - n; P[i][1] = E - e[i] * b - n; P[i][2] = E + e[i] * b + n; P[i][3] = s.v[i] - e[i] * a + n; }
  for (int i = 0; i < N; i++) { int j = nx[i], lo = min(s.z[i], s.z[j]), hi = max(s.z[i], s.z[j]); if (hi - lo < 2) continue; V A = P[i][1], B = P[i][2]; V c = B - A; double cl = hypot(c.x, c.y);
    V cn{-c.y / cl, c.x / cl}; double ca = dt(cn, A);
    for (int q = 0; q < N; q++) if (s.z[q] > lo && s.z[q] < hi) { double mn = 1e9, mx = -1e9; for (auto &p : P[q]) { double t = dt(cn, p) - ca; mn = min(mn, t); mx = max(mx, t); } double g = max(mn, -mx); // the line of the crease
        if (g < DEL) { V f[2] = {{-e[q].y, e[q].x}, {0, 0}}; double t0 = dt(f[0], A - s.v[q]), t1 = dt(f[0], B - s.v[q]); g = max(g, max(min(t0, t1) - .5, -max(t0, t1) - .5)); // the edges of the paper of q
          for (int h = 0; h < 2 && g < DEL; h++) { V a = P[q][h ? 1 : 3], b = P[q][h ? 2 : 0], w = b - a; double wl = hypot(w.x, w.y); V n{w.y / wl, -w.x / wl}; double o = dt(n, a); g = max(g, min(dt(n, A), dt(n, B)) - o); } } // its two creases
        g -= DEL; if (g < -1e-9) { r.viol += min(-g, .7) + STEP * min(1., -g * 250); if (r.viol > lim) return {r.L, r.viol, 9}; } } }
  int lk[3]; int mu = invariants(s, d, lk); int bad = abs(lk[0]) + abs(lk[1]) + abs(lk[2]); r.top = bad ? 1 + .5 * bad : abs(mu) == 1 ? 0 : 1; return r; }
int main(int ac, char **av) {
  double sec = atof(av[1]); rng.seed(atoi(av[2])); long IT = atol(av[3]); for (int k = 0; k < 3; k++) { m[k] = atoi(av[4 + k]); off[k + 1] = off[k] + m[k]; } N = off[3];
  for (int k = 0; k < 3; k++) for (int i = 0; i < m[k]; i++) { int a = off[k] + i; bd[a] = k; nx[a] = off[k] + (i + 1) % m[k]; pr[a] = off[k] + (i + m[k] - 1) % m[k]; }
  if (ac > 7) { St s; for (int i = 0; i < N; i++) s.z[i] = atoi(av[7 + i]); for (int i = 0; i < N; i++) s.v[i] = {atof(av[7 + N + 2 * i]), atof(av[8 + N + 2 * i])}; Val q = eval(s, 1e8); printf("length %.6f violation %.6f wrong link %.1f\n", q.L, q.viol, q.top); return 0; } // evaluate one state
  auto t0 = chrono::steady_clock::now(); auto el = [&] { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); }; long runs = 0, good = 0;
  while (el() < sec) { St s; for (int tr = 0;; tr++) { for (int k = 0; k < 3; k++) { V c{.5 * G(), .5 * G()}; double r = 1 + 2 * U(); // large polygons first: there the strips are thin and hardly touch
      if (m[k] == 2) { double a = 6.2832 * U(); V u{cos(a) * r, sin(a) * r}; s.v[off[k]] = c + u; s.v[off[k] + 1] = c - u; } else for (int i = 0; i < m[k]; i++) s.v[off[k] + i] = c + V{r * G(), r * G()}; } iota(s.z, s.z + N, 0); shuffle(s.z, s.z + N, rng); Val q = eval(s, 1e8); if (q.L < 1e8 && q.top == 0) break; if (tr > 2000000) return 1; }
    runs++; double w = 1; Val c = eval(s, 1e8); St b = s; double be = 1e9; Val bv = c; double sc[3] = {.2, .2, .2};
    for (long it = 0; it < IT; it++) { double f = (double)it / IT, T = 1.2 * pow(.0004, f); w = 3 * pow(12, f); double E = c.L + w * c.viol; St y = s; double r = U(); int kind = -1;
      if (r < .34) { kind = 0; int i = rng() % N; y.v[i] = y.v[i] + V{sc[0] * G(), sc[0] * G()}; }
      else if (r < .44) { kind = 0; int i = rng() % N, j = nx[i]; V t{sc[0] * G(), sc[0] * G()}; y.v[i] = y.v[i] + t; y.v[j] = y.v[j] + t; }
      else if (r < .54) { kind = 1; int k = rng() % 3; V t{sc[1] * G(), sc[1] * G()}; for (int i = off[k]; i < off[k + 1]; i++) y.v[i] = y.v[i] + t; }
      else if (r < .64) { kind = 2; int k = rng() % 3; V o{0, 0}; for (int i = off[k]; i < off[k + 1]; i++) o = o + y.v[i] * (1. / m[k]); double g = 1 - fabs(G()) * sc[2] * .3, a = G() * sc[2]; V R{cos(a) * g, sin(a) * g}; for (int i = off[k]; i < off[k + 1]; i++) { V t = y.v[i] - o; y.v[i] = o + V{t.x * R.x - t.y * R.y, t.x * R.y + t.y * R.x}; } }
      else if (r < .70) { kind = 0; for (int i = 0; i < N; i++) y.v[i] = y.v[i] + V{sc[0] * .3 * G(), sc[0] * .3 * G()}; }
      else if (r < .85) { int a = rng() % (N - 1); for (int i = 0; i < N; i++) if (y.z[i] == a) y.z[i] = a + 1; else if (y.z[i] == a + 1) y.z[i] = a; }
      else if (r < .95) { int i = rng() % N, a = y.z[i], g = rng() % N; for (int j = 0; j < N; j++) if (j != i) { if (a < y.z[j] && y.z[j] <= g) y.z[j]--; else if (g <= y.z[j] && y.z[j] < a) y.z[j]++; } y.z[i] = g; }
      else { int i = rng() % N, j = rng() % N; swap(y.z[i], y.z[j]); }
      double lim = (E + 12 * T) / w; Val q = eval(y, lim); double F = q.L + w * q.viol; bool ok = q.top == 0 && (F <= E || U() < exp((E - F) / T)); if (kind >= 0) sc[kind] = min(.6, max(1e-6, sc[kind] * (ok ? 1.02 : .99))); if (ok) { s = y; c = q; }
      if (c.top == 0 && f > .8) { double z = c.L + 30 * c.viol; if (z < be) { be = z; b = s; bv = c; } }
      if (!(it & 4095) && el() > sec) break; }
    if (be < 1e8 && bv.viol < .05) { good++; printf("S %.6f %.6f | %d %d %d |", bv.L, bv.viol, m[0], m[1], m[2]); for (int i = 0; i < N; i++) printf(" %d", b.z[i]); printf(" |"); for (int i = 0; i < N; i++) printf(" %.8f %.8f", b.v[i].x, b.v[i].y); puts(""); fflush(stdout); } }
  printf("E %d %d %d runs %ld, kept %ld\n", m[0], m[1], m[2], runs, good); }
