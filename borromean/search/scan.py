"""Annealing over many numbers of pieces.   python search/scan.py ANNEAL OUT.jsonl SECONDS_PER_JOB STEPS JOBS_PER_SIZE MIN_TOTAL MAX_TOTAL [PROCESSES] [LARGEST_BAND]
Appends the best real results of every size to OUT.jsonl (length, margin, x, heights) and prints one line per size."""
import json, multiprocessing, os, sys, time
sys.dont_write_bytecode = True
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__)), os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')]
import run_anneal as A


def one(a):
    exe, sec, seed, steps, m = a; _, L, n = A.run((exe, sec, seed, steps, m)); L.sort(key=lambda l: float(l.split()[1])); good = [r for r in map(A.finish, L[:4]) if r]; return m, n, len(L), sorted(good, key=lambda r: r[0])[:2]


if __name__ == '__main__':
    exe, out, sec, steps, per, lo, hi = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]); procs = int(sys.argv[8]) if len(sys.argv) > 8 else 7; big = int(sys.argv[9]) if len(sys.argv) > 9 else 99
    sizes = [f'{a} {b} {c}' for n in range(lo, hi + 1) for a in range(2, n) for b in range(a, n) for c in [n - a - b] if b <= c <= big]; seed = int(time.time()) % 10 ** 6; jobs = [(exe, sec, seed + i, steps, m) for i, m in enumerate(m for _ in range(per) for m in sizes)]; best, cnt, t0 = {}, {}, time.time()
    with multiprocessing.Pool(procs) as p, open(out, 'a') as f:
        for m, n, k, good in p.imap_unordered(one, jobs):
            c = cnt.setdefault(m, [0, 0, 0]); c[0] += n; c[1] += k; c[2] += len(good)
            for l, g, x, h, _ in good: f.write(json.dumps(dict(l=float(l), margin=float(g), x=list(map(float, x)), h=h)) + '\n'); best.setdefault(m, []).append(float(l))
            f.flush()
    for m in sorted(sizes, key=lambda m: min(best.get(m, [99]))): print(m, 'runs, kept, real', cnt[m], 'best', [round(v, 3) for v in sorted(best.get(m, []))[:4]])
    print(f'{time.time() - t0:.0f} s, {len(jobs)} jobs')
