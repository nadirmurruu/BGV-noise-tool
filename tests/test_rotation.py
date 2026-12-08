"""Which theorem charges each ciphertext-ciphertext product.

    python3 tests/test_rotation.py

[MMU26] Thm 4, (2+eps) n Vms^2, covers one configuration: a ciphertext c and a
ciphertext reached from c by rotations.  Consecutive rotations are composed
into one, so c * rot(rot(c,3),5) is c times the single rotation x -> x^15 and
is still Thm 4; so is y * rot(y,3) with y itself a rotation, since y is a
ciphertext of its own once its key switch is done.  Two rotations of one
ciphertext are not of that form, since neither is reached from the other, and
writing a rotation twice makes two of them: they are a product of dependent
ciphertexts, Thm 3, (4+eps) n Vms^2, and so is any other product whose
operands share an input, even when a rotation appears inside one of them, a
sum, a product, a plaintext scalar or a plaintext constant having ended the
chain.  Each circuit below ends with the product under test; the script checks
both the theorem the engine names and the variance it assigns, and exits
non-zero on any mismatch.
"""

import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bgv_noise_repo import Circuit, Params, build  # noqa: E402

GROUPS = [
    ("a ciphertext times a rotation of itself: Thm 4", "Thm 4", [
        "out = c * rot(c, 5)",
        "out = rot(c, 5) * c",
        "out = c * rot(c, 8191)",
        "y = x*x + 128*x\nout = y * rot(y, 5)",
        "u = a*b\nv = rot(u, 3)\nout = u * v",
    ]),
    ("the same, with modulus switches in between: still Thm 4", "Thm 4", [
        "out = ms(c) * rot(c, 5)",
        "out = c * rot(ms(c), 5)",
        "out = c * ms(rot(c, 5))",
    ]),
    ("consecutive rotations are one rotation: still Thm 4", "Thm 4", [
        "out = c * rot(rot(c, 3), 5)",
        "out = c * rot(rot(rot(c, 3), 5), 7)",
        "out = rot(rot(c, 3), 5) * c",
        "out = c * rot(c, 15)",                 # the same automorphism, in one step
    ]),
    ("a rotation of a rotation, named: Thm 4 with that one as c", "Thm 4", [
        "y = rot(c, 5)\nout = y * rot(y, 3)",
        "y = rot(c, 3)\nout = rot(y, 5) * y",
        "y = rot(c, 5)\nz = ms(y)\nout = z * rot(z, 3)",
        "y = rot(rot(c, 3), 5)\nout = y * rot(y, 7)",
    ]),
    ("a rotation by the identity is not applied: Thm 2", "Thm 2", [
        "out = c * rot(c, 1)",
        "y = rot(c, 3)\nout = c * rot(y, 10923)",  # 3 * 10923 = 1 mod 2n, n = 2^13
    ]),
    ("two rotations of one ciphertext: Thm 3, not Thm 4", "Thm 3", [
        "out = rot(c, 3) * rot(c, 5)",
        "out = rot(c, 5) * rot(c, 3)",
        "out = rot(c, 5) * rot(c, 5)",          # two separate key switchings
        # written twice, the two rot(c,3) are different ciphertexts
        "out = rot(c, 3) * rot(rot(c, 3), 5)",
    ]),
    ("a rotation inside an operand is not enough: Thm 3", "Thm 3", [
        "y = rot(c, 5)\nout = (c + y) * y",
        "y = rot(c, 5)\nout = y * (c + y)",
        "y = rot(c, 5)\nout = (c - y) * y",
        "y = rot(c, 5)\nout = (c * y) * y",
        "out = (3*c) * rot(c, 5)",
        "out = (c*c) * rot(c, 5)",
    ]),
    ("no rotation at all, in either order: Thm 3", "Thm 3", [
        "out = (a*b) * a",
        "out = (a*b) * b",
        "out = a * (a*b)",
        "out = b * (a*b)",
        "out = (a + b) * b",
    ]),
    ("the same ciphertext twice, a switch aside: Thm 2", "Thm 2", [
        "out = c * c",
        "out = ms(c) * c",
        "y = rot(c, 5)\nout = y * y",
        "y = rot(c, 5)\nout = ms(y) * y",
    ]),
    ("no input in common: Thm 1", "Thm 1", [
        "out = a * b",
        "out = a * rot(b, 5)",
    ]),
]


def factor(theorem: str, p: Params) -> float:
    return {"Thm 1": p.factor_independent, "Thm 2": p.factor_square,
            "Thm 3": p.factor_dependent, "Thm 4": p.factor_rotation}[theorem]


def check(src: str, expected: str, p: Params) -> tuple[bool, str]:
    circuit = Circuit(p)
    out = build(src, circuit)
    last = [s for s in circuit.trace if s.op == "mul"][-1]
    got = re.search(r"\((Thm \d)", last.detail).group(1)
    F = out.var / (p.n * p.Vms ** 2)
    ok = got == expected and abs(F - factor(expected, p)) < 1e-12
    return ok, f"{got}, {F:.2f} n Vms^2"


def main() -> int:
    p = Params()
    bad = 0
    for title, expected, circuits in GROUPS:
        print(f"\n{title}")
        for src in circuits:
            ok, got = check(src, expected, p)
            bad += not ok
            print(f"  {src.replace(chr(10), '; '):40} {got:22} "
                  f"{'ok' if ok else 'WRONG, expected ' + expected}")
    print()
    print("every product uses the right theorem" if bad == 0
          else f"{bad} products use the wrong theorem")
    return bad


if __name__ == "__main__":
    raise SystemExit(main())
