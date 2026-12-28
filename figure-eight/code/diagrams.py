"""Finite checks for the folded-ribbon examples. Standard library, Python 3.12+."""

import json
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from string import ascii_uppercase

HERE = Path(__file__).resolve().parent
ABC = ascii_uppercase + "ΨΩΓΔΕΖ"
REFERENCES = json.loads((HERE / "atlas.json").read_text())


def check(ok, *why):
    if not ok:
        raise ValueError(why)


def pd_read(code):
    """Read PD tuples in counterclockwise order starting at under-in."""
    m = 2 * len(code)
    dist = [None] * m
    signs = {}
    for x, (a, b, c, d) in zip(ABC, code, strict=False):
        check(a % m + 1 == c and (b % m + 1 == d or d % m + 1 == b), "PD")
        signs[x] = 1 if d % m + 1 == b else -1
        dist[a - 1] = x.lower()
        dist[(d if signs[x] == 1 else b) - 1] = x
    check(all(dist), "missing PD slot")
    return "".join(dist), signs


def pd_write(word, signs):
    def next_arc(k):
        return k % len(word) + 1

    code = []
    for x in signs:
        a, d = word.index(x.lower()) + 1, word.index(x) + 1
        b, d = (next_arc(d), d) if signs[x] == 1 else (d, next_arc(d))
        code.append([a, b, next_arc(a), d])
    return code


def normalize(word):
    labels = {}
    result = []
    for c in word:
        v = labels.setdefault(c.upper(), ABC[len(labels)])
        result.append(v if c.isupper() else v.lower())
    return "".join(result), labels


def match(diagram, ref, allow_mirror=True, allow_turn=False):
    """Find a complete oriented ribbon-graph isomorphism to the PD reference."""
    word, signs = diagram
    other, target = ref
    if len(word) != len(other):
        return None
    canonical, _ = normalize(other)
    for mirror in range(1 + int(allow_mirror)):
        for turn in range(1 + int(allow_turn)):
            for reverse in range(2):
                for first in range(len(word)):
                    step = -1 if reverse else 1
                    rotated = "".join(
                        word[(first + i * step) % len(word)] for i in range(len(word))
                    )
                    if turn:
                        rotated = rotated.swapcase()
                    trial, _ = normalize(rotated)
                    if trial != canonical:
                        continue
                    rename = {a: b.upper() for a, b in zip(rotated.upper(), other, strict=True)}
                    if all(signs[x] * (-1) ** mirror == target[y] for x, y in rename.items()):
                        return {
                            "first": first + 1,
                            "step": step,
                            "reflect_plane": bool(mirror ^ turn),
                            "swap_heights": bool(turn),
                            "rename": rename,
                            "aligned_word": rotated,
                        }
    return None


def build(order, a):
    """Corners have coordinates (a_i, -a_{i-1}) after the common affine change."""
    n = len(order)
    check(n in (9, 12, 15) and sorted(order) == list(range(n)), "order")
    check(len(a) == n and all(type(v) is int and v > 0 for v in a), "positive offsets")
    unit = F(n, 300 * sum(a))
    check(2 * unit * max(a) < 1, "end windows")
    rank = [order.index(i) for i in range(n)]
    intervals = [sorted([rank[i], rank[(i + 1) % n]]) for i in range(n)]
    support = [a[i] + a[i - 1] for i in range(n)]
    q = [1 + unit * (a[i] + a[i - 1] + a[i - 2]) for i in range(n)]
    check(min(q) > 1 and sum(q) == F(n * 101, 100), "length")
    for i, (l, r) in enumerate(intervals):
        for j in range(i % 3, n, 3):
            if i == j:
                continue
            u, v = intervals[j]
            check((l < u < r) == (l < v < r), "interleave", i, j)
            check(a[i] != a[j] and support[i] != support[j], "repeat", i, j)
            if l < u < r:
                check(support[i] > support[j], "wrong nesting", i, j)

    # A different page contributes a positive term from just one offset.
    mid = []
    for i, (l, r) in enumerate(intervals):
        for j in order[l + 1 : r]:

            def gap(k, i=i):
                group = (k - i) % 3
                if not group:
                    return support[i] - support[k]
                return support[i] + (a[k] if group == 1 else a[k - 1])

            value = F(min(gap(j), gap(j - 1)), 2) * unit
            check(value > 0, "zero clearance", i, j)
            mid.append([i, j, str(value)])

    # End of i runs right, start of j runs up, with j=k+1.
    crossings = {}
    for p in range(3):
        for i, k in permutations(range(p, n, 3), 2):
            if a[i] > a[k] and a[i - 1] < a[k - 1]:
                j = (k + 1) % n
                crossings[tuple(sorted((i, j)))] = (i, j)
    check(0 < len(crossings) < len(ABC), "crossing count")
    events = [[] for i in order]
    names = {}
    signs = {}
    for x, pair in zip(ABC, sorted(crossings)):
        i, j = crossings[pair]
        signs[x] = 1 if rank[i] > rank[j] else -1
        names[x] = [i, j]
        events[i].append((1, a[j - 1], x if signs[x] == 1 else x.lower()))
        events[j].append((0, -a[i - 1], x if signs[x] == -1 else x.lower()))
    words = ["".join(c for _, _, c in sorted(visits)) for visits in events]
    return {
        "order": order,
        "offsets": a,
        "unit": str(unit),
        "twice_support_shift": support,
        "intervals": intervals,
        "q": [str(v) for v in q],
        "gaps": mid,
        "minimum_gap": str(min(F(v) for _, _, v in mid)),
        "crossing_incoming_outgoing": names,
        "panel_words": words,
        "word": "".join(words),
        "signs": signs,
    }


def faces(word, signs):
    """Each dart is (visit, direction). Follow edge then take next CCW port."""
    rot = {}
    m = len(word)
    check(set(word) == set(signs) | {x.lower() for x in signs} and m == 2 * len(signs), "alphabet")
    for letter, sgn in signs.items():
        o, u = word.index(letter), word.index(letter.lower())
        cycle = [(o, 1), (u, sgn), (o, -1), (u, -sgn)]
        rot.update(zip(cycle, cycle[1:] + cycle[:1]))
    seen = set()
    result = []
    for origin in rot:
        if origin in seen:
            continue
        face = []
        edge = origin
        while edge not in seen:
            seen.add(edge)
            i, d = edge
            face.append(i if d == 1 else (i - 1) % m)
            edge = rot[((i + d) % m, -d)]
        check(edge == origin, "face walk")
        result.append(face)
    check(len(result) == len(signs) + 2, "not spherical")
    return result


def moves(word, signs):
    m = len(word)
    for face in faces(word, signs):
        kind = len(face)
        if kind > 3:
            continue
        vertices = {word[i].upper() for i in face} | {word[(i + 1) % m].upper() for i in face}
        if len(vertices) != kind:
            continue
        arcs = sorted(word[i] + word[(i + 1) % m] for i in face)
        levels = sorted(sum(c.isupper() for c in edge) for edge in arcs)
        if kind == 2 and (levels != [0, 2] or sum(signs[x] for x in vertices) != 0):
            continue
        if kind == 3 and levels != [0, 1, 2]:
            continue
        if kind < 3:
            new = "".join(c for c in word if c.upper() not in vertices)
            sig = {x: s for x, s in signs.items() if x not in vertices}
        else:
            tmp = list(word)
            check(len({c for e in arcs for c in e}) == 6, "overlapping slide")
            for i in face:
                j = (i + 1) % m
                tmp[i], tmp[j] = tmp[j], tmp[i]
            new, sig = "".join(tmp), signs.copy()
        yield " ".join(arcs), (new, sig)
