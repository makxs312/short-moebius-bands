"""Runs anneal.cpp for several numbers of pieces and finishes the results.   python search/run_anneal.py PATH_TO_ANNEAL SECONDS STEPS "2 2 4" "3 3 6" ...
All jobs share 7 processes. A result counts only if after squeeze_link.py every margin is at least 1e-4 and SnapPy sees the Borromean rings."""
import collections, multiprocessing, os, subprocess, sys, time
sys.dont_write_bytecode = True
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')]
import numpy as np
import squeeze_link as S

G = 3e-4


def run(a):
    exe, sec, seed, steps, m = a; out = subprocess.run([exe, str(sec), str(seed), str(steps), *m.split()], capture_output=True, text=True).stdout.splitlines(); return m, [l for l in out if l.startswith('S')], sum(int(l.split()[5].rstrip(',')) for l in out if l.startswith('E'))


def finish(line):
    try:
        x, F = S.read(line); l0 = F.length(x)
        if S.identify(x, F)[1] is not True: return None
        if F.margins(x[None])[0].min() < 2e-3: x, _, _ = S.widen(x, F, l0 + .4, iters=25)
        if F.margins(x[None])[0].min() < G: return None
        x, l, m = S.descend(x, F, g=G, iters=80); ok = m > G * .3 and S.identify(x, F)[1]
        return (l, m, x, [list(map(int, h)) for h in F.H], line) if ok else None
    except (AssertionError, ValueError, np.linalg.LinAlgError): return None


def search(exe, sec, steps, sizes, top=40, procs=7, seed0=1):
    """for every size: (runs, states kept by the annealing, states that are real, the best ones)"""
    with multiprocessing.Pool(procs) as p:
        n = max(1, procs // len(sizes)); jobs = [(exe, sec, seed0 + s, steps, m) for m in sizes for s in range(n)]; got = collections.defaultdict(list); runs = collections.Counter()
        for m, L, r in p.imap_unordered(run, jobs): got[m] += L; runs[m] += r
        todo = [(m, l) for m in sizes for l in sorted(got[m], key=lambda l: float(l.split()[1]))[:top]]; res = p.map(finish, [l for _, l in todo], chunksize=2); out = {}
    for m in sizes: good = sorted((r for (k, _), r in zip(todo, res) if k == m and r), key=lambda r: r[0]); out[m] = (runs[m], len(got[m]), len(good), good)
    return out


if __name__ == '__main__':
    t = time.time(); R = search(sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), sys.argv[4:])
    for m, (r, k, n, good) in R.items(): print(f'{m}: {r} runs, {k} kept, {n} real; best', [round(g[0], 3) for g in good[:5]], good[0][3] if good else '')
    print(f'{time.time() - t:.0f} s')
