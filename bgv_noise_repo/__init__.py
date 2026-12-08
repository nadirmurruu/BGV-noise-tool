"""Average-case BGV noise estimation, following Marcolla, Murru and Urani,
"From Dependent Ciphertexts to Sharp Bounds for Polynomial Evaluation in BGV",
cited throughout this package as [MMU26].

Quick use:

    from bgv_noise_repo import Params, estimate_circuit, estimate_polynomial
    estimate_circuit("y = x*x + 128*x\nout = y*rot(y,5)", Params(n=2**13))
    estimate_polynomial("16x^5 - 20x^3 + 5x", Params(n=2**13))
"""

import re

from .params import Params
from .circuit import Circuit, Ct
from .dsl import build, CircuitSyntaxError
from .analysis import analyze, modulus_chain
from . import polyeval


def estimate_circuit(source: str, params: Params | None = None) -> dict:
    p = params or Params()
    circuit = Circuit(p)
    out = build(source, circuit)
    return analyze(circuit, out, p)


def estimate_polynomial(spec: str, params: Params | None = None, method: str = "both") -> dict:
    """Estimate the noise of evaluating a polynomial, by circuit simulation and
    by the closed-form bounds of the paper."""
    p = params or Params()
    if method not in ("sm", "bsgs", "both"):
        raise ValueError(f"method must be 'sm', 'bsgs' or 'both', got {method!r}")
    coeffs = polyeval.parse_poly(spec) if isinstance(spec, str) else spec
    # the closed forms are stated over the monomials that carry noise; the
    # circuits get the whole polynomial, constant term included, since they
    # evaluate it
    degrees = {d: c for d, c in coeffs.items() if d >= 1}
    if not degrees:
        raise ValueError("the polynomial must have at least one non-constant term")

    result = {"polynomial": spec, "coefficients": dict(sorted(coeffs.items()))}
    if method in ("sm", "both"):
        circuit, out = polyeval.sm_circuit(coeffs, p)
        result["SM"] = analyze(circuit, out, p)
        result["SM"]["closed_form"] = {
            "theorem5": _bound(polyeval.theorem5(degrees, p), p),
            "corollary1": _bound(polyeval.corollary1(degrees, p), p),
        }
    if method in ("bsgs", "both"):
        circuit, out = polyeval.bsgs_circuit(coeffs, p)
        result["BSGS"] = analyze(circuit, out, p)
        result["BSGS"]["closed_form"] = {
            "theorem6": _bound(polyeval.theorem6(degrees, p), p),
            "corollary2": _bound(polyeval.corollary2(degrees, p), p),
        }
    if method == "both":
        result["choice"] = polyeval.compare_algorithms(degrees, p)
    return result


# ---------------------------------------------------------------------------
# "SM(f)" and "BSGS(f)": one command that names the algorithm and the polynomial
# ---------------------------------------------------------------------------

_COMMAND = re.compile(r"^\s*(SM|BSGS)\s*\(([\s\S]*)\)\s*$", re.IGNORECASE)


def parse_command(text: str):
    """Recognise 'BSGS(16x^5 - 20x^3 + 5x)'.
    Returns (method, polynomial) with method in {'sm', 'bsgs'}, or None if the
    text is not one of those commands.
    """
    m = _COMMAND.match(text or "")
    if not m:
        return None
    return m.group(1).lower(), m.group(2).strip()


class PolyEstimate(dict):
    """The report for one algorithm; prints a short summary in a REPL."""

    def __init__(self, spec, method, report, params):
        super().__init__(report)
        self.spec, self.method, self.params = spec, method, params

    @property
    def factor(self) -> float:
        """F in Var = F * n * Vms^2."""
        p = self.params
        return self["variance"] / (p.n * p.Vms ** 2)

    def __repr__(self) -> str:
        lines = [
            f"{self.method}({self.spec})   n = {self.params.n}, t = {self.params.t}",
            f"  multiplicative depth     {self['depth']}",
            f"  log2 Var(nu)             {self['log2_variance']:.2f}"
            f"   ( = {self.factor:.2f} n Vms^2 )",
            f"  noise bound D sqrt(2V)   2^{self['noise_bound_bits']:.2f}",
            f"  smallest safe modulus    2^{self['min_log2_q']:.2f}"
            f"   (failure <= 2^{self['failure_probability_log2']:.1f})",
            f"  modulus chain            {self['chain']['num_moduli']} primes,"
            f" log2 q = {self['chain']['log2_q']:.1f}",
        ]
        for name, b in self.get("closed_form", {}).items():
            value = "  n/a" if b["log2_variance"] is None else f"{b['log2_variance']:.2f}"
            lines.append(f"  {name:11}              log2 Var = {value}"
                         f"   {b['formula']}")
        return "\n".join(lines)


def _one_method(spec: str, method: str, params: Params | None, kwargs: dict) -> PolyEstimate:
    p = params or Params(**kwargs)
    report = estimate_polynomial(spec, p, method=method)[method.upper()]
    return PolyEstimate(spec, method.upper(), report, p)


def SM(spec: str, params: Params | None = None, **kwargs) -> PolyEstimate:
    """Noise of evaluating `spec` by square-and-multiply.

        SM("16x^5 - 20x^3 + 5x")
        SM("x^7", n=2**15)
    """
    return _one_method(spec, "sm", params, kwargs)


def BSGS(spec: str, params: Params | None = None, **kwargs) -> PolyEstimate:
    """Noise of evaluating `spec` by baby-step giant-step.

        BSGS("10x^20 + 10x^15")
        BSGS("128x^72 + x^64", n=2**14)
    """
    return _one_method(spec, "bsgs", params, kwargs)


# ---------------------------------------------------------------------------
# SM against BSGS, side by side
# ---------------------------------------------------------------------------

def _factor(report, params) -> float:
    """F in Var = F n Vms^2."""
    return report["variance"] / (params.n * params.Vms ** 2)


# label, how to read it out of a report, decimals, unit
COMPARISON_ROWS = [
    ("multiplicative depth",      lambda r, p: r["depth"], 0, ""),
    ("ciphertext multiplications", lambda r, p: r["multiplications"], 0, ""),
    ("log2 Var(nu)",              lambda r, p: r["log2_variance"], 2, "bits"),
    ("factor F in F n Vms^2",     _factor, 2, ""),
    ("noise bound D sqrt(2V)",    lambda r, p: r["noise_bound_bits"], 2, "bits"),
    ("smallest safe modulus q",   lambda r, p: r["min_log2_q"], 2, "bits"),
    ("moduli in the chain",       lambda r, p: r["chain"]["num_moduli"], 0, ""),
    ("log2 q, Sec. 6.2 bounds",   lambda r, p: r["chain"]["log2_q"], 1, "bits"),
    ("log2 q, NTT primes",        lambda r, p: r["chain"]["log2_q_ntt"], 1, "bits"),
]


class Comparison:
    """The two algorithms on one polynomial, quantity by quantity."""

    def __init__(self, spec, result, params):
        self.spec, self.result, self.params = spec, result, params
        self.sm = PolyEstimate(spec, "SM", result["SM"], params)
        self.bsgs = PolyEstimate(spec, "BSGS", result["BSGS"], params)
        self.choice = result.get("choice")

    @property
    def rows(self):
        """(label, SM value, BSGS value, BSGS - SM, decimals, unit) for each quantity."""
        out = []
        for label, read, digits, unit in COMPARISON_ROWS:
            a = read(self.result["SM"], self.params)
            b = read(self.result["BSGS"], self.params)
            out.append((label, a, b, b - a, digits, unit))
        return out

    def better(self, label: str) -> str:
        """'SM', 'BSGS' or 'equal' for one quantity."""
        for name, a, b, d, digits, _unit in self.rows:
            if name == label:
                if abs(d) < 0.5 * 10 ** -digits:
                    return "equal"
                return "BSGS" if b < a else "SM"
        raise KeyError(label)

    def table(self) -> str:
        rows = self.rows
        w = max(len(r[0]) for r in rows)
        head = f"  {'quantity':{w}}  {'SM':>10}  {'BSGS':>10}  {'BSGS - SM':>13}"
        lines = [head, "  " + "-" * (len(head) - 2)]
        for label, a, b, d, digits, unit in rows:
            if abs(d) < 0.5 * 10 ** -digits:
                diff = "equal"
            else:
                diff = f"{d:+.{digits}f}" + (f" {unit}" if unit else "")
            lines.append(f"  {label:{w}}  {a:>10.{digits}f}  {b:>10.{digits}f}  {diff:>13}")
        return "\n".join(lines)

    def __repr__(self) -> str:
        c = self.choice
        if not c:
            verdict = ""
        else:
            axes = ", ".join(f"{k}: {v}" for k, v in c["axes"].items())
            lead = ("Sec. 5.2: " + c["recommended"] if c["recommended"] != "depends"
                    else "Sec. 5.2: it depends")
            verdict = f"{lead}   ({axes})\n  {c['why']}"
        return (f"f(x) = {self.spec}   n = {self.params.n}, t = {self.params.t}\n"
                f"{verdict}\n\n{self.table()}\n\n"
                "  a negative difference means baby-step giant-step is the cheaper one;\n"
                "  Sec. 5.2 weighs depth, noise and the number of ciphertext\n"
                "  multiplications, so no single number decides it")


def compare(spec: str, params: Params | None = None, **kwargs) -> Comparison:
    """SM against BSGS on one polynomial.
        compare("16x^5 - 20x^3 + 5x")
        compare("128x^72 + x^64", n=2**14).better("log2 Var(nu)")
    """
    p = params or Params(**kwargs)
    return Comparison(spec, estimate_polynomial(spec, p, method="both"), p)


def estimate(text: str, params: Params | None = None, **kwargs):
    """Whatever was typed: an SM()/BSGS() command, or a circuit."""
    p = params or Params(**kwargs)
    cmd = parse_command(text)
    if cmd:
        method, spec = cmd
        return _one_method(spec, method, p, {})
    return estimate_circuit(text, p)


def _bound(b, p: Params) -> dict:
    """log2_variance is None when the theorem does not apply (degree 1)."""
    return {"log2_variance": b.log2, "formula": b.formula, "note": b.note}


__all__ = [
    "Params", "Circuit", "Ct", "build", "CircuitSyntaxError",
    "analyze", "modulus_chain", "polyeval",
    "estimate_circuit", "estimate_polynomial",
    "SM", "BSGS", "compare", "estimate", "parse_command",
    "PolyEstimate", "Comparison",
]
