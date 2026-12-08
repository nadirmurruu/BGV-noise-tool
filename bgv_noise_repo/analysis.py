from __future__ import annotations

from math import ceil, log2, sqrt

from .circuit import Circuit, Ct
from .params import Params

_SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def _is_prime(m: int) -> bool:
    """Deterministic Miller-Rabin for every 64-bit integer."""
    if m < 2:
        return False
    for q in _SMALL_PRIMES:
        if m % q == 0:
            return m == q
    d, r = m - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in _SMALL_PRIMES:
        x = pow(a, d, m)
        if x in (1, m - 1):
            continue
        for _ in range(r - 1):
            x = x * x % m
            if x == m - 1:
                break
        else:
            return False
    return True


def ntt_prime(bound: float, p: Params, used: set[int]) -> int:
    """Smallest NTT-friendly prime above `bound`, [MMU26] Sec. 6.2.

    NTT-friendly means congruent to 1 modulo 2n; the primes of a chain must be
    distinct and different from the plaintext modulus.  For the last prime of
    the chain the bound is far below 2n, so the first candidate 2n+1 already
    decides it: this is why the chains the paper reports are several bits
    larger than the real-valued bounds.
    """
    k = max(1, ceil((bound - 1) / (2 * p.n)))
    while True:
        candidate = 2 * p.n * k + 1
        if (candidate > bound and candidate != p.t and candidate not in used
                and _is_prime(candidate)):
            return candidate
        k += 1


def modulus_chain(circuit: Circuit, out: Ct, p: Params, mode: str = "per-level") -> dict:
    """Select the prime chain p_0, ..., p_{M+1} as in [MMU26] Sec. 6.2.

    With multiplicative depth M the chain has M+2 primes.  A modulus switch to
    level l consumes the prime p_{M+2-l}; the switch to level M+1 is the final
    one, applied after the last multiplication.

        p_0      > 2 D sqrt(2 Vms)             correctness at the last level
        p_{M+1}  > sqrt(V_1 / (alpha Vms))     the switch out of the fresh level
        p_l      > sqrt(V / (alpha Vms))       Eq. (10) at the corresponding switch

    V_1 is Vclean, as in the paper, when fresh ciphertexts are modulus switched; it is
    larger when a ciphertext is scaled or summed before its first modulus switch.
    Without multiplications, M = 0, this switch is also the final one, and V_1 is the variance of the output.

    Only the steps the output depends on count (Circuit.used_steps): a value
    the circuit computes and never uses is not evaluated in the chain.

    mode = "per-level"  V is the variance actually entering that modulus switch, which
                        is what the paper means by "the variance estimate
                        obtained from our bounds prior to modulus switching,
                        determined by the structure of the evaluating circuit".
                        Each prime is as small as Eq. (10) allows.  
    mode = "uniform"    The intermediate primes p_1, ..., p_M all get the same
                        size, so that the chain can be instantiated in
                        practice with primes of one size.  That size is the
                        largest of the intermediate primes that "per-level"
                        selects, so no prime is ever smaller than required.
                        p_0 and p_{M+1} keep their own sizes: p_0 is fixed by
                        Vms, p_{M+1} by the fresh level, which is usually far
                        less noisy.

    Each bound is also realised as the smallest NTT-friendly prime above it,
    which is what a library would actually instantiate.
    """
    M = out.level
    pre: dict[int, float] = {}
    for step in circuit.used_steps(out):
        if step.op == "modswitch" and step.var_before is not None:
            pre[step.level] = max(pre.get(step.level, 0.0), step.var_before)
    pre[M + 1] = out.var                      # final modulus switch

    primes: list[tuple[str, float, str]] = [
        ("p_0", p.min_modulus(p.Vms), "2D sqrt(2 Vms), correctness"),
    ]
    intermediate: list[tuple[str, float, str]] = []
    for level in range(M + 1, 0, -1):         # level 1 -> p_{M+1}, ..., level M+1 -> p_1
        index = M + 2 - level
        if level == 1:
            V1 = pre.get(1, p.Vclean)
            if V1 > p.Vclean:
                why = "variance entering level 1 (above Vclean)"
            else:
                V1, why = p.Vclean, "Vclean"
            primes.append((f"p_{index}", p.min_prime(V1), why))
            continue
        V = pre.get(level, p.factor_square * p.n * p.Vms ** 2)
        intermediate.append((f"p_{index}", p.min_prime(V),
                             f"variance entering level {level}"))

    if mode == "uniform" and intermediate:
        # one size for p_1, ..., p_M: the largest that per-level asks for
        largest = max(intermediate, key=lambda row: row[1])
        why = f"largest per-level prime, {largest[0]}"
        intermediate = [(name, largest[1], why) for name, _value, _why in intermediate]

    primes.extend(intermediate)
    primes.sort(key=lambda row: int(row[0].split("_")[1]))

    def bits_of(value: float) -> float:
        """A bound below 1 constrains nothing, and log2 of it is not a size:
        it happens when a level carries no noise at all, as after x - x."""
        return log2(value) if value > 1 else 0.0

    rows = [{"name": n, "bits": bits_of(value), "from": w} for n, value, w in primes]

    used: set[int] = set()
    realised = []
    for name, value, _why in primes:
        prime = ntt_prime(max(value, 1.0), p, used)
        used.add(prime)
        realised.append({"name": name, "prime": prime, "bits": log2(prime)})

    return {
        "mode": mode,
        "depth": M,
        "num_moduli": M + 2,
        "primes_bits": rows,
        "log2_q": sum(r["bits"] for r in rows),
        "primes_ntt": realised,
        "log2_q_ntt": sum(r["bits"] for r in realised),
    }


def analyze(circuit: Circuit, out: Ct, p: Params) -> dict:
    """Full report for one circuit."""
    V = out.var
    if V <= 0:
        # e.g. 0*x, or x - x: the critical quantity cancels exactly
        raise ValueError("the critical quantity of this circuit is identically "
                         "zero, so there is no noise to estimate")
    used = circuit.used_steps(out)
    used_uids = {s.uid for s in used}
    report = {
        "params": p.summary(),
        "trace": [
            {
                "op": s.op,
                "detail": s.detail,
                "level": s.level,
                "log2_var": log2(s.var) if s.var > 0 else None,
                "log2_var_before": (log2(s.var_before)
                                    if s.var_before and s.var_before > 0 else None),
                "used": s.uid in used_uids,       # does the output depend on it
            }
            for s in circuit.trace
        ],
        "depth": out.level,
        # the operations the output depends on; the trace above lists them all
        "multiplications": sum(1 for s in used if s.op == "mul"),
        "rotations": sum(1 for s in used if s.op == "rotate"),
        "unused_steps": len(circuit.trace) - len(used),
        "variance": V,
        "log2_variance": log2(V),
        "noise_bound_bits": log2(p.D * sqrt(2 * V)),        # D sqrt(2V) >= ||nu||_inf
        "min_log2_q": log2(p.min_modulus(V)),
        "ratio_to_Vms_bits": log2(V / p.Vms),
        "chain": modulus_chain(circuit, out, p, "per-level"),
        "chain_uniform": modulus_chain(circuit, out, p, "uniform"),
    }
    report["failure_probability_log2"] = _log2_failure(p, V, p.min_modulus(V))
    return report


def _log2_failure(p: Params, V: float, q: float) -> float:
    """log2 of the decryption failure bound n(1 - erf(D)) = n erfc(D)."""
    from math import erfc
    D = q / (2 * sqrt(2 * V))
    tail = erfc(D)
    return log2(p.n * tail) if tail > 0 else float("-inf")
