"""Check each numerical witness and its prescribed Reidemeister moves."""

import argparse
import json
from fractions import Fraction

from diagrams import HERE, REFERENCES, build, check, faces, match, moves, pd_read, pd_write

EXAMPLES = json.loads((HERE / "examples.json").read_text())


def replay(order, a, path, label):
    g = build(order, a)
    n = len(order)
    check(len(path) <= 64 and Fraction(g["unit"]) * sum(a) == Fraction(n, 300), "normalization")
    state = g["word"], g["signs"]
    states = []
    for requested in path:
        choices = [end for name, end in moves(*state) if name == requested]
        check(len(choices) == 1, "invalid or ambiguous face", requested, state[0])
        state = choices[0]
        states.append({"face": requested, "after": state[0]})
    faces(*state)
    mapping = match(state, pd_read(REFERENCES[label]), allow_turn=True)
    check(mapping, "endpoint mismatch", label)
    if label == "4_1" and order == EXAMPLES[label]["order"]:
        check(
            not mapping["swap_heights"] and not mapping["reflect_plane"] and mapping["step"] == 1,
            "expected the oriented reference",
        )
    return {**g, "steps": states, "atlas": mapping, "label": label}


def reject(fn, *args):
    try:
        fn(*args)
    except ValueError:
        return
    raise ValueError("bad control accepted")


def controls():
    for pd in REFERENCES.values():
        state = pd_read(pd)
        check(pd_write(*state) == pd, "PD round trip")
        faces(*state)
    e = EXAMPLES["4_1"]
    p = e["order"].copy()
    p[:2] = reversed(p[:2])
    reject(build, p, e["a"])
    reject(build, e["order"], [1] * len(p))
    reject(replay, e["order"], e["a"], ["AB ab"] + e["moves"][1:], "4_1")
    trefoil = EXAMPLES["3_1"]
    reject(replay, trefoil["order"], trefoil["a"], trefoil["moves"], "4_1")
    rev_path = [" ".join(sorted(w.swapcase() for w in move.split())) for move in e["moves"]]
    replay(e["order"][::-1], e["a"], rev_path, "4_1")
    check(any(state[0] == "" for _, state in moves("Aa", {"A": 1})), "curl")
    check(not list(moves(*pd_read(REFERENCES["3_1"]))), "alternating bigon")
    check(101**2 * 3 < 25**2 * 7**2 and 4**2 * 3 < 8**2, "comparison")


def records():
    check(set(REFERENCES) == set(EXAMPLES), "input labels")
    return {k: replay(e["order"], e["a"], e["moves"], k) for k, e in EXAMPLES.items()}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--controls", action="store_true")
    args = parser.parse_args()
    controls()
    if args.controls:
        print(
            "PASS reference diagrams, illegal fold order, equal offsets, incorrect move, wrong label, mirror"
        )
        return
    result = records()
    if args.json:
        print(json.dumps(result, ensure_ascii=False, sort_keys=True))
        return
    print("knot    n    bound     min-gap(s=1)    crossings    moves    atlas")
    for k, r in result.items():
        a = r["atlas"]
        transform = ("P" if a["reflect_plane"] else "") + (
            "H" if a["swap_heights"] else ""
        ) or "identity"
        print(
            f"{k:7} {len(r['order']):2}   {len(r['order']) // 3}sqrt(3)  {r['minimum_gap']:14}  "
            f"{len(r['signs']):6}    {len(r['steps']):6}    {transform}"
        )
    print(
        "PASS  P reflects the plane, H reverses height. Traversal may be cyclically shifted or reversed."
    )


if __name__ == "__main__":
    main()
