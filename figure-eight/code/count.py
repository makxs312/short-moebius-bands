"""Enumerate the two finite book models. No geometric minimality inference."""

from collections import Counter, deque
from functools import lru_cache
from hashlib import sha256

from diagrams import ABC, REFERENCES, check, match, moves, pd_read

TARGETS = {k: pd_read(REFERENCES[k]) for k in ("3_1", "4_1", "5_2")}


def anchored(n):
    """Generate bottom-to-top permutations with bottom label 0, without interleaving."""
    p = []
    stacks = [[], [], []]

    def visit(mask):
        if len(p) == n:
            yield bytes(p)
            return
        for i in range(n if p else 1):
            if mask >> i & 1:
                continue
            a, b = (i - 1) % n, (i + 1) % n
            prev, nxt = stacks[a % 3], stacks[i % 3]
            first, second = mask >> a & 1, mask >> b & 1
            if (first and prev[-1] != a) or (second and nxt[-1] != i):
                continue
            if first:
                prev.pop()
            else:
                prev.append(a)
            if second:
                nxt.pop()
            else:
                nxt.append(i)
            p.append(i)
            yield from visit(mask | (1 << i))
            p.pop()
            if first:
                prev.append(a)
            else:
                prev.pop()
            if second:
                nxt.append(i)
            else:
                nxt.pop()

    yield from visit(0)


def projection(n, rank, page):
    """Straight chords. Pages p and p+1 project to the disk, with p higher."""
    visits = [[] for _ in rank]
    signs = []
    for i in range(page, n, 3):
        a, b = rank[i], rank[(i + 1) % n]
        for j in range((page + 1) % 3, n, 3):
            if (j - i) % n == 1:
                continue
            c, d = rank[j], rank[(j + 1) % n]
            inside = (c - a) % n < (b - a) % n
            if inside == ((d - a) % n < (b - a) % n):
                continue
            x = ABC[len(signs)]
            signs.append(1 if inside else -1)
            visits[i].append((min((c - a) % n, (d - a) % n), x))
            visits[j].append((min((a - c) % n, (b - c) % n), x.lower()))
    return "".join(x for part in visits for _, x in sorted(part)), tuple(signs)


@lru_cache(maxsize=8192)
def reduce_diagram(word, sgns):
    """Find an explicit path to a reference. Abort on an unresolved input."""
    todo = deque([(word, dict(zip(ABC, sgns)))])
    seen = set()
    while todo and len(seen) < 20000:
        state = todo.popleft()
        w, signs = state
        if w in seen:
            continue
        seen.add(w)
        if not w:
            return "0_1"
        for name, ref in TARGETS.items():
            if len(w) == len(ref[0]) and match(state, ref, allow_turn=True):
                return name
        for _, other in moves(w, signs):
            if other[0] not in seen:
                todo.append(other)
    raise ValueError(("unresolved", word, sgns))


def count(n):
    counts = Counter()
    digest = sha256()
    total = 0
    for p in anchored(n):
        digest.update(p)
        rank = [0] * n
        for h, i in enumerate(p):
            rank[i] = h
        diagrams = [projection(n, rank, k) for k in range(3)]
        state = min(diagrams, key=lambda d: len(d[0]))
        counts[reduce_diagram(*state)] += 3
        total += 1
    check(sum(counts.values()) == 3 * total, "weights")
    return total, digest.hexdigest(), dict(sorted(counts.items()))


if __name__ == "__main__":
    for n in (9, 12):
        anchors, key, results = count(n)
        print(f"n={n} anchored={anchors} sha256={key}", flush=True)
        print(f"quotient={3 * anchors}", results, flush=True)
