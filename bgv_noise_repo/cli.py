"""Command line interface: bgv-noise."""

from __future__ import annotations

import argparse
import json
import sys

from . import (Comparison, estimate_circuit, estimate_polynomial,
               parse_command)
from .params import Params
from .dsl import CircuitSyntaxError
from .polyeval import parse_poly


def build_params(a: argparse.Namespace) -> Params:
    return Params(
        n=a.n, t=a.t, sigma=a.sigma,
        key="hamming" if a.hamming else "ternary",
        h=a.hamming, D=a.D, alpha=a.alpha,
        margin=not a.no_margin,
    )


def _fmt_params(p: Params) -> str:
    s = p.summary()
    return (f"n = {s['n']}   t = {s['t']}   sigma = {s['sigma']}   key = {s['key']}\n"
            f"log2 Vclean = {s['log2_Vclean']:.2f}   log2 Vms = {s['log2_Vms']:.2f}   "
            f"D = {s['D']}   alpha = {s['alpha']}   eps = {s['eps']:g}")


def _print_trace(report: dict) -> None:
    print(f"\n  {'operation':10} {'detail':52} {'lvl':>3} {'log2 var':>9}")
    print("  " + "-" * 78)
    for s in report["trace"]:
        # a variance of exactly zero (0*x, x - x) has no logarithm
        var = "zero" if s["log2_var"] is None else f"{s['log2_var']:.2f}"
        mark = "" if s.get("used", True) else "  (unused)"
        print(f"  {s['op']:10} {s['detail'][:52]:52} {s['level']:3} {var:>9}{mark}")


def _print_report(report: dict, trace: bool) -> None:
    if trace:
        _print_trace(report)
    print(f"\n  multiplicative depth      {report['depth']}"
          f"    ({report['multiplications']} ciphertext multiplication" + ("s" if report["multiplications"] != 1 else "") + ")")
    if report.get("unused_steps"):
        print(f"  {'':26}({report['unused_steps']} steps of the trace do not affect the"
              " output and are not counted)")
    print(f"  log2 Var(nu)              {report['log2_variance']:.2f}"
          f"    ( = {report['ratio_to_Vms_bits']:.2f} bits above Vms )")
    print(f"  noise bound D*sqrt(2V)    2^{report['noise_bound_bits']:.2f}")
    print(f"  smallest safe modulus q   2^{report['min_log2_q']:.2f}"
          f"    (decryption failure <= 2^{report['failure_probability_log2']:.1f})")
    ch = report["chain"]
    primes = "  ".join(f"{d['name']}:{d['bits']:.1f}" for d in ch["primes_bits"])
    ntt = "  ".join(f"{d['name']}:{d['bits']:.1f}" for d in ch["primes_ntt"])
    print(f"  {'modulus chain, Sec. 6.2':30} {ch['num_moduli']} primes,"
          f" log2 q = {ch['log2_q']:.1f}")
    print(f"  {'':30} {primes}")
    print(f"  {'the same as NTT primes':30} log2 q = {ch['log2_q_ntt']:.1f}")
    print(f"  {'':30} {ntt}")
    uni = report["chain_uniform"]
    sizes = "  ".join(f"{d['name']}:{d['bits']:.1f}" for d in uni["primes_bits"])
    print(f"  {'one size, intermediate primes':30} log2 q = {uni['log2_q']:.1f}"
          f"    as NTT primes {uni['log2_q_ntt']:.1f}")
    print(f"  {'':30} {sizes}")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        prog="bgv-noise",
        description="Average-case noise estimation for BGV circuits and polynomials.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""examples:
  bgv-noise "BSGS(16x^5 - 20x^3 + 5x)"
  bgv-noise "SM(x^7)" -n 32768
  bgv-noise "16x^5 - 20x^3 + 5x" --compare
  bgv-noise --poly "16x^5 - 20x^3 + 5x"
  bgv-noise --circuit "y = x*x + 128*x; out = y * rot(y,5)" --trace
  bgv-noise --circuit-file mycircuit.txt -n 16384 --json
""")
    ap.add_argument("command", nargs="?",
                    help='SM(f) or BSGS(f), e.g. "BSGS(16x^5 - 20x^3 + 5x)"; '
                         "a bare polynomial or circuit works too")
    ap.add_argument("--circuit", help="circuit source, e.g. 'y = x*x; out = y*rot(y,5)'")
    ap.add_argument("--circuit-file", help="read the circuit from a file")
    ap.add_argument("--poly", help="polynomial, e.g. '16x^5 - 20x^3 + 5x'")
    ap.add_argument("--method", choices=["sm", "bsgs", "both"], default="both",
                    help="polynomial evaluation algorithm (default: both)")
    ap.add_argument("-n", type=int, default=1 << 13, help="ring dimension (default 8192)")
    ap.add_argument("-t", type=int, default=65537, help="plaintext modulus (default 65537)")
    ap.add_argument("--sigma", type=float, default=3.19, help="error std deviation")
    ap.add_argument("--hamming", type=int, default=None,
                    help="use a ternary key of this Hamming weight instead of Vs=2/3")
    ap.add_argument("-D", type=float, default=8.0, help="tail parameter (default 8)")
    ap.add_argument("--alpha", type=float, default=0.01, help="Lemma 3 parameter (default 0.01)")
    ap.add_argument("--no-margin", action="store_true", help="drop the eps = 6 alpha margin")
    ap.add_argument("--compare", action="store_true",
                    help="for a polynomial: print only the SM against BSGS table")
    ap.add_argument("--trace", action="store_true", help="print the step-by-step noise trace")
    ap.add_argument("--json", action="store_true", help="machine readable output")
    a = ap.parse_args(argv)

    if a.command:
        cmd = parse_command(a.command)
        if cmd:
            a.method, a.poly = cmd[0], cmd[1]
        elif "=" in a.command or any(f"{f}(" in a.command for f in ("rot", "ms", "fresh")):
            a.circuit = a.command
        else:
            # a bare polynomial, unless it does not read as one: "x*x" or
            # "x*y + 3" are circuits written without an assignment
            try:
                parse_poly(a.command)
                a.poly = a.command
            except ValueError:
                a.circuit = a.command

    if not (a.circuit or a.circuit_file or a.poly):
        ap.error('give a command such as "BSGS(x^7)", or one of --circuit, '
                 "--circuit-file, --poly")

    if a.compare:
        a.method = "both"

    try:
        p = build_params(a)
    except ValueError as exc:                    # e.g. -n 1000, not a power of two
        print(f"error: {exc}", file=sys.stderr)
        return 2
    try:
        if a.poly:
            result = estimate_polynomial(a.poly, p, method=a.method)
        else:
            # ';' separates statements: strip, or the next line looks indented
            src = ("\n".join(part.strip() for part in a.circuit.split(";"))
                   if a.circuit else open(a.circuit_file).read())
            result = estimate_circuit(src, p)
    except (CircuitSyntaxError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2

    if a.json:
        print(json.dumps(result, indent=2, default=str))
        return 0

    print(_fmt_params(p))
    if a.poly:
        if "SM" in result and "BSGS" in result:
            print()
            print(Comparison(a.poly, result, p))
            if a.compare:
                return 0
        else:
            print(f"\nf(x) = {a.poly}")
        for method in ("SM", "BSGS"):
            if method not in result:
                continue
            print(f"\n{'=' * 80}\n{method}"
                  f"{'  (square and multiply)' if method == 'SM' else '  (baby-step giant-step)'}")
            _print_report(result[method], a.trace)
            print("\n  closed-form bounds from the paper:")
            for name, b in result[method]["closed_form"].items():
                value = "    n/a" if b["log2_variance"] is None else f"{b['log2_variance']:7.2f}"
                print(f"    {name:12} log2 Var = {value}   {b['formula']}")
                if b["note"]:
                    print(f"    {'':12} {b['note']}")
    else:
        _print_report(result, a.trace)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
