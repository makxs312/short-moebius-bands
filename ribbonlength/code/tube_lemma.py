"""Exact check of the tube lemma (Lemma 5 of the paper) on polygonal data.

Data: vertices (F_j, h_j), integers, with |F_{j+1}-F_j| <= |h_{j+1}-h_j|.
For each x the lazy curve Gamma(x) starts at h_0 and is moved only when an
edge of the tube |g - h| <= |x - F| pushes it.  T(x) = number of reversals.
Claim (in the x variable): integral T dx <= 2 Var(h).

All lines that occur are y = const or y = +-x + integer, so every breakpoint
is a half-integer.  We store 2*x and 2*y as Python ints: no rounding at all.

Two independent evaluations:
  A. propagate the whole piecewise linear function x -> Gamma(x), with the
     last direction of motion and the reversal count on every piece;
  B. fix x, clamp a number into the tube vertex by vertex.
Besides the final inequality we test, on every monotone interval, each of the
estimates (i)-(iii) of the proof, the claim that a pushed point is not loaded
(called "in Phi" below), and the bookkeeping with Phi.
"""
import random, sys

def step(segs, F0, h0, F1, h1):
    """One monotone interval. segs: list of (a, b, ya, slope, last, T), doubled
    coordinates. Returns new segs and the exact statistics of the proof."""
    up = h1 > h0
    sg = 1 if up else -1           # reflect y so that the push is always upward
    A0, A1, H0, H1 = 2*F0, 2*F1, 2*sg*h0, 2*sg*h1
    cuts = sorted({A0, A1})
    out = []
    st = dict(turn_left_bad=0, turn_right_bad=0, turn_mid=0, phi_new_mid=0,
              turn_left_phi=0, turn_right_phi=0, turns=0, pushed_in_phi=0)
    for (a, b, ya, sl, last, T) in segs:
        ya, sl, last = sg*ya, sg*sl, sg*last
        pts = [a] + [c for c in cuts if a < c < b] + [b]
        for p, q in zip(pts, pts[1:]):
            yp = ya + sl*(p-a)
            # tube edge on [p,q]: H1 - |x-A1| is linear there
            e = 1 if q <= A1 else -1
            lp = H1 - abs(p-A1); lq = H1 - abs(q-A1); yq = yp + sl*(q-p)
            # before the step the point must be inside the tube
            for (x, y) in ((p, yp), (q, yq)):
                assert H0-abs(x-A0) <= y <= H0+abs(x-A0)
            dp, dq = lp-yp, lq-yq            # pushed where > 0
            parts = []
            if dp <= 0 and dq <= 0: parts = [(p, q, False)]
            elif dp >= 0 and dq >= 0: parts = [(p, q, True)]
            else:
                num = dp*(q-p); den = dp-dq
                assert num % den == 0        # breakpoints are half-integers
                m = p + num//den
                parts = [(p, m, dp > 0), (m, q, dq > 0)]
            for (c, d, push) in parts:
                if c == d: continue
                L = d-c
                in_phi0 = last != 0 and ((c < A0) == (sl*last < 0)) and sl != 0
                mid = min(A0, A1) <= c and d <= max(A0, A1)
                if push:
                    turned = last == -1
                    out.append((c, d, sg*(H1-abs(c-A1)), sg*e, sg*1, T+turned))
                    # a pushed point is never in Phi afterwards
                    nsl, nlast = e, 1
                    if (c < A1) == (nsl*nlast < 0): st['pushed_in_phi'] += L
                    if turned:
                        st['turns'] += L
                        if mid: st['turn_mid'] += L
                        elif d <= min(A0, A1):
                            if sl == 1: assert in_phi0; st['turn_left_phi'] += L
                            else: assert sl == -1; st['turn_left_bad'] += L
                        else:
                            if sl == -1: assert in_phi0; st['turn_right_phi'] += L
                            else: assert sl == 1; st['turn_right_bad'] += L
                else:
                    out.append((c, d, sg*(yp+sl*(c-p)), sg*sl, sg*last, T))
                    if mid and last != 0:
                        assert sl != 0
                        if (c < A1) == (sl*last < 0): st['phi_new_mid'] += L
    # merge equal neighbours
    res = []
    for s in out:
        if res:
            a, b, ya, sl, last, T = res[-1]
            if b == s[0] and (sl, last, T) == s[3:] and ya+sl*(b-a) == s[2]:
                res[-1] = (a, s[1], ya, sl, last, T); continue
        res.append(s)
    return res, st

def phi(segs, F):
    A = 2*F; tot = 0
    for (a, b, ya, sl, last, T) in segs:
        if last == 0: continue
        assert sl in (1, -1)                 # moved points have slope +-1
        for (c, d) in ((a, min(b, A)), (max(a, A), b)):
            if c < d and (c < A) == (sl*last < 0): tot += d-c
    return tot

def run(P, check=True):
    """P: list of (F,h). Returns (2*integral of T, 2*Var h) as ints."""
    R = max(abs(F)+abs(h-P[0][1]) for F, h in P)+2
    segs = [(-2*R, 2*R, 2*P[0][1], 0, 0, 0)]
    ph = 0; var = 0; total = 0
    for (F0, h0), (F1, h1) in zip(P, P[1:]):
        dh, dF = abs(h1-h0), abs(F1-F0)
        assert dF <= dh
        if dh == 0: continue
        segs, st = step(segs, F0, h0, F1, h1)
        var += dh; total += st['turns']
        if check:
            s = 1 if h1 > h0 else -1
            lo, hi = min(F0, F1), max(F0, F1)
            # items 1 and 2 of the proof (doubled lengths): F1>=F0 as in the text,
            # or mirrored
            assert st['turn_left_bad']  <= dh - dF if F1 >= F0 else st['turn_left_bad'] <= dh + (F0-F1)
            assert st['turn_right_bad'] <= dh + (F1-F0) if F1 >= F0 else st['turn_right_bad'] <= dh - dF
            assert st['turn_left_bad'] + st['turn_right_bad'] <= 2*dh
            # item 3
            assert st['turn_mid'] + st['phi_new_mid'] <= 2*dF
            # item 4
            assert st['pushed_in_phi'] == 0
            ph1 = phi(segs, F1)
            # one-interval inequality
            assert st['turns'] <= 2*dh + 2*dF - (ph1-ph), (st, dh, dF, ph, ph1)
            ph = ph1
    assert total == sum((b-a)*T for a, b, _, _, _, T in segs)
    assert total <= 4*var
    return total, 2*var, segs

def brute(P, x4):
    """Evaluation B at x = x4/4 with x4 odd: returns (4*g, T).  Breakpoints are
    half-integers, so an odd x4 is never one of them.  (At a breakpoint itself T
    may differ from both sides; that is a null set.)"""
    g = 4*P[0][1]; last = 0; T = 0
    for F, h in P[1:]:
        w = abs(x4-4*F); lo, hi = 4*h-w, 4*h+w
        n = min(max(g, lo), hi)
        if n != g:
            d = 1 if n > g else -1
            if last and d != last: T += 1
            last = d
        g = n
    return g, T

def rand_path(rng, n, size, mode):
    P = [(rng.randint(-size, size), 0)]
    s = 1
    for _ in range(n):
        dh = rng.randint(1, size)
        if mode == 0: d = rng.choice((-1, 1))*dh          # random signs
        elif mode == 1: d = s*dh; s = -s                   # zigzag
        else: d = s*dh; s = -s if rng.random() < .7 else s
        c = rng.random()
        dF = rng.randint(-dh, dh) if c < .5 else rng.choice((-dh, dh, 0))
        F, h = P[-1]; P.append((F+dF, h+d))
    return P

if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    rng = random.Random(483)
    worst = (0, None); pts = 0; ivals = 0
    for i in range(N):
        n = rng.choice((2, 3, 5, 8, 13, 21, 40, 80)); size = rng.choice((1, 2, 5, 30, 1000))
        P = rand_path(rng, n, size, i % 3)
        tot, var2, segs = run(P)
        ivals += n
        for _ in range(5):                                  # A against B
            a, b, ya, sl, last, T = rng.choice(segs)
            x4 = 2*rng.randint(a, b-1)+1
            assert brute(P, x4) == (2*ya+sl*(x4-2*a), T); pts += 1
        if tot/var2 > worst[0]: worst = (tot/var2, n)
    print(f'{N} random polygonal paths, {ivals} monotone steps, {pts} cross-checked points')
    print('all assertions passed: estimates (i)-(iii), bookkeeping with Phi, integral T <= 2 Var(h)')
    print('largest (integral T dx)/Var(h) seen: %.4f with %d edges  (proved bound 2)' % worst)
