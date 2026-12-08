"""Stress the engine: malformed input, invariants, identities, scale.

    python3 tests/test_stress.py

Five groups, each exiting non-zero on any failure.

  crashes     every malformed or odd input, including random strings, must
              come back as a reported error, never as a traceback
  bounds      Thm 5 and Thm 6 must bound the circuits they describe, and
              Cor 1 and Cor 2 must bound them in turn, over random polynomials
  identities  k*x and x added k times must agree, products and sums must
              commute, a plaintext constant must not change the noise
  reports     every report must be finite and internally consistent, and
              every prime of a chain must really be an NTT-friendly prime
              above its bound, distinct from the others and from t
  scale       a deep circuit, a large degree and a large ring must stay fast
"""

import math
import random
import sys
import time
import traceback
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bgv_noise_repo import (CircuitSyntaxError, Params, estimate_circuit,  # noqa: E402
                            estimate_polynomial, polyeval)
from bgv_noise_repo.analysis import _is_prime  # noqa: E402

CLEAN = (CircuitSyntaxError, ValueError, KeyError, TypeError, ZeroDivisionError)

MALFORMED = [
    "", "   ", "\n\n", "out =", "= x", "x +", "((", "))", "out = )", "out = *x",
    "out = x**", "out = x ** y", "out = x ** -1", "out = x ** 0", "out = rot()",
    "out = rot(3)", "out = ms()", "out = ms(3)", "out = foo(x)", "out = 1 + 2",
    "out = 5", "a = 1", "a = 1\nout = a", "out = (1+2)*3", "import os",
    "__import__('os')", "out = x.__class__", "lambda: 1", "out = x if x else x",
    "for i in x: pass", "out = [x]", "out = {x}", "out = x @ x", "out = x / x",
    "out = x % x", "out = x // x", "out = ~x", "out = x < x", "out = x and x",
    "out = --x", "out = 0*x", "out = x - x", "out = x*0", "out = rot(x, 0)",
    "out = rot(x, -5)", "out = " + "x+" * 500 + "x", "out = x ** 100000",
    "out = " + "(" * 200 + "x" + ")" * 200, "a" * 300,
]
MALFORMED_POLY = [
    "", " ", "x", "0", "0x", "0*x", "x^0", "x^-1", "x^", "^2", "2^x", "xx",
    "x x", "2x3", "x^2.5", "1/x", "x+", "+", "-", "--x", "x^999999",
    "1000000000*x^3", "3", "x^2 - x^2", "SM(x)", "BSGS()", "SM(",
    "x^" + "9" * 20,
]


def crashes() -> int:
    bad = []

    def run(fn, arg):
        try:
            fn(arg, Params())
        except CLEAN:
            pass
        except Exception:
            bad.append(f"{arg!r}: {traceback.format_exc(limit=1).splitlines()[-1]}")

    for src in MALFORMED:
        run(estimate_circuit, src)
    for spec in MALFORMED_POLY:
        run(estimate_polynomial, spec)

    rnd = random.Random(1)
    alphabet = list("abxy01239+-*^()=, \n") + ["rot(", "ms(", "**", "out", ";"]
    for _ in range(2000):
        src = "".join(rnd.choice(alphabet) for _ in range(rnd.randint(1, 40)))
        run(estimate_circuit, src)
        run(estimate_polynomial, src)

    print(f"  {len(MALFORMED) + len(MALFORMED_POLY)} malformed inputs and 4000 random "
          f"strings: {len(bad)} tracebacks")
    for b in bad[:5]:
        print("    -", b)
    return len(bad)


def bounds() -> int:
    rnd = random.Random(2026)
    bad, checked = [], 0
    degrees = [2, 3, 4, 5, 7, 8, 9, 15, 16, 17, 20, 31, 32, 33, 50, 64, 72, 100, 128]
    for _ in range(400):
        kappa = rnd.choice(degrees)
        terms = {kappa: rnd.choice([1, 1, 2, 3, 10, 16, 128, -7])}
        for _ in range(rnd.randint(0, 6)):
            terms[rnd.randint(1, kappa)] = rnd.choice([1, -1, 2, 5, 10, 100])
        p = Params(n=1 << rnd.choice([12, 13, 14, 15]), margin=rnd.random() < 0.5)
        r = estimate_polynomial(terms, p)
        checked += 1
        for name, closed, simulated in [
            ("Thm 5 under its own circuit", polyeval.theorem5(terms, p).value,
             r["SM"]["variance"]),
            ("Thm 6 under its own circuit", polyeval.theorem6(terms, p).value,
             r["BSGS"]["variance"]),
            ("Cor 1 under Thm 5", polyeval.corollary1(terms, p).value,
             polyeval.theorem5(terms, p).value),
            ("Cor 2 under Thm 6", polyeval.corollary2(terms, p).value,
             polyeval.theorem6(terms, p).value),
        ]:
            if simulated > closed * (1 + 1e-9):
                bad.append(f"{name}: {simulated / closed:.4f} on {terms}")
    print(f"  {checked} random polynomials, each against four bounds: {len(bad)} violations")
    for b in bad[:5]:
        print("    -", b)
    return len(bad)


def identities() -> int:
    p = Params()
    bad = []

    def V(src):
        return estimate_circuit(src, p)["variance"]

    for a, b in [("a*b", "b*a"), ("a+b", "b+a"), ("c*rot(c,5)", "rot(c,5)*c"),
                 ("x*x + 3*x", "3*x + x*x"), ("(a*b)*c", "c*(a*b)")]:
        if abs(V(f"out = {a}") - V(f"out = {b}")) > 1e-9 * V(f"out = {a}"):
            bad.append(f"{a} and {b} disagree")
    for k in range(1, 9):
        lhs, rhs = V(f"out = {k}*x"), V("out = " + " + ".join(["x"] * k))
        if abs(lhs - rhs) > 1e-9 * lhs:
            bad.append(f"{k}*x gives {lhs:.6e}, x added {k} times gives {rhs:.6e}")
    for src in ["out = x*x", "out = c*rot(c,5)", "out = a+b"]:
        if abs(V(src) - V(src + " + 7")) > 1e-9 * V(src):
            bad.append(f"a plaintext constant changed the noise of {src}")
    print(f"  commutativity, k*x against repeated addition, plaintext constants: "
          f"{len(bad)} failures")
    for b in bad[:5]:
        print("    -", b)
    return len(bad)


def reports() -> int:
    rnd = random.Random(7)
    bad = []
    sources = ["out = c*c", "out = c**7", "out = a*b", "out = c*rot(c,5)",
               "y = x*x + 128*x\nout = y*rot(y,5)", "out = x**31",
               "out = (a+b)*(a-b)", "out = 10*x + x*x*x",
               "u = a*b\nv = rot(u,3)\nout = u*v"]
    count = 0
    for e in (12, 13, 14, 15, 16):
        for src in sources:
            p = Params(n=1 << e, t=rnd.choice([257, 65537, 786433]))
            r = estimate_circuit(src, p)
            count += 1
            where = f"n=2^{e} t={p.t} {src.splitlines()[-1]}"
            if not math.isfinite(r["log2_variance"]) or r["variance"] <= 0:
                bad.append(f"{where}: variance {r['variance']}")
            if not math.isfinite(r["failure_probability_log2"]):
                bad.append(f"{where}: failure probability not finite")
            if abs(r["min_log2_q"] - r["noise_bound_bits"] - 1) > 1e-9:
                bad.append(f"{where}: the smallest modulus is not twice the noise bound")
            for key in ("chain", "chain_uniform"):
                ch = r[key]
                if ch["num_moduli"] != r["depth"] + 2:
                    bad.append(f"{where}: {key} has {ch['num_moduli']} moduli "
                               f"at depth {r['depth']}")
                if ch["log2_q_ntt"] < ch["log2_q"] - 1e-9:
                    bad.append(f"{where}: {key} primes below their own bounds")
                seen = set()
                for row, bound in zip(ch["primes_ntt"], ch["primes_bits"]):
                    v = row["prime"]
                    if not _is_prime(v):
                        bad.append(f"{where}: {v} is not prime")
                    if (v - 1) % (2 * p.n):
                        bad.append(f"{where}: {v} is not 1 mod 2n")
                    if v == p.t or v in seen:
                        bad.append(f"{where}: {v} repeated, or equal to t")
                    seen.add(v)
                    if math.log2(v) < bound["bits"] - 1e-9:
                        bad.append(f"{where}: {row['name']} below its bound")
    print(f"  {count} reports, every chain checked prime by prime: {len(bad)} violations")
    for b in bad[:5]:
        print("    -", b)
    return len(bad)


def scale() -> int:
    cases = [
        ("depth 30 at n = 2^16", 2.0,
         lambda: estimate_circuit("out = x ** 1000000000", Params(n=1 << 16))),
        ("degree 999999", 2.0, lambda: estimate_polynomial("x^999999", Params())),
        ("dense degree 500", 2.0,
         lambda: estimate_polynomial({d: (d % 97) + 1 for d in range(1, 501)}, Params())),
        ("300 multiplications", 3.0,
         lambda: estimate_circuit("out = " + "*".join(["x"] * 300), Params())),
        ("200 rotations", 3.0,
         lambda: estimate_circuit(
             "out = " + "*".join(f"rot(x,{2 * i + 3})" for i in range(200)), Params())),
        ("500 additions", 2.0,
         lambda: estimate_circuit("out = " + "+".join(["x*x"] * 500), Params())),
    ]
    bad = []
    for label, budget, fn in cases:
        start = time.time()
        fn()
        spent = time.time() - start
        mark = "ok" if spent <= budget else f"SLOW, budget {budget}s"
        print(f"  {label:26} {spent:6.2f}s  {mark}")
        if spent > budget:
            bad.append(label)
    return len(bad)


def main() -> int:
    bad = 0
    for title, fn in [("Malformed input", crashes), ("Closed forms against circuits", bounds),
                      ("Identities", identities), ("Report invariants", reports),
                      ("Scale", scale)]:
        print(f"\n{title}")
        bad += fn()
    print()
    print("nothing broke" if bad == 0 else f"{bad} failures")
    return bad


if __name__ == "__main__":
    raise SystemExit(main())
