"""Optional: SnapPy recognises the core links of the ribbons of run_all.py.  Needs the package snappy (not exact: SnapPy
finds an isometry of the complements from floating point data, but the isometry that it returns is combinatorial).
     python3 -B snappy_check.py     writes snappy_results.txt"""
from pathlib import Path

import snappy
from spherogram import Link, RationalTangle

from build import Step, plat, ribbon, two_bridge
from run_all import THREE, TWO
from verify import check, diagram, pd_code

NAMES = {"4_1": "4_1", "5_2": "5_2", "6_1": "6_1", "6_3": "6_3", "Whitehead link": "L5a1", "Borromean rings": "L6a4",
         "8_18": "8_18", "P(-2,3,7)": "K12n242"}


def exterior(R):
    return Link([list(x) for x in pd_code(diagram(check(R)))]).exterior()


def isometric(M, N):
    for _ in range(50):
        try:
            if M.is_isometric_to(N):
                return True
        except RuntimeError:
            pass
        M.randomize()
        N.randomize()
    return "not found"


out = [f"SnapPy {snappy.__version__}"]
st = Step(168, 97)
for name, p, q, _, _ in TWO:
    M = exterior(ribbon(*two_bridge(p, q), st))
    N = RationalTangle(q, p).denominator_closure().exterior()
    refs = [("rational link " + f"{q}/{p}", N)] + ([(NAMES[name], snappy.Manifold(NAMES[name]))] if name in NAMES else [])
    if M.volume() < 1:
        out.append(f"{name:16s} volume 0, not hyperbolic; {M.fundamental_group()}")
        continue
    iso = [f"{n}: {isometric(M, X)}" for n, X in refs]
    out.append(f"{name:16s} volume {float(M.volume()):.6f}  isometric to " + ", ".join(iso))
for name, caps, w, _, _ in THREE:
    M = exterior(ribbon(*plat(6, caps, w), st))
    if name in NAMES:
        N = snappy.Manifold(NAMES[name])
        out.append(f"{name:16s} volume {float(M.volume()):.6f}  isometric to {NAMES[name]}: {isometric(M, N)}")
    else:
        out.append(f"{name:16s} volume 0, not hyperbolic; {M.fundamental_group()}")
text = "\n".join(out) + "\n"
(Path(__file__).resolve().parent / "snappy_results.txt").write_text(text)
print(text)
