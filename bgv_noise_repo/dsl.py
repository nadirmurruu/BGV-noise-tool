"""A tiny, safe expression language for describing a circuit.

Example
-------
    y = x*x + 128*x
    out = y * rot(y, 5)

Undeclared names are automatically fresh input ciphertexts.  Supported:
`+`, `-`, `*`, `**` or `^` (square-and-multiply), integer scalars, `rot(c, k)`,
`ms(c)` (explicit modulus switch) and `fresh(name)`.  Statements go one per
line or are separated by `;`; leading spaces are ignored.

`^` means a power, as in the usual notation, so 3*x^2 is 3 * (x^2).  Python
reads `^` as XOR, which binds more loosely than `+` and `*` (3*x^2 would be
(3x)^2 and x^2 + 1 would be x^3), so it is rewritten as `**` before parsing.

Adding an integer, as in x + 1, adds a plaintext constant: the noise does not
change, but the result is a different ciphertext, see circuit.py.  The
addition is deterministic, so x + 1 written twice is the same ciphertext:
(x + 1) * rot(x + 1, 5) is a ciphertext times its rotation, like x * rot(x, 5).

`rot(c, k)` is the automorphism x -> x^k (k odd, 5 when omitted) followed by
one key switch.  Two conventions hold, see circuit.py:

  consecutive rotations are one rotation: rot(rot(c, 3), 5) is the single
    rotation rot(c, 15), with one key switch;
  a rotation by k = 1 mod 2n is the identity and is not applied.

A ciphertext times a rotation of itself, c * rot(c, 5), is charged with
Thm 4; two rotations of the same ciphertext, rot(c, 3) * rot(c, 5), are two
possibly dependent ciphertexts, Thm 3.

Only the node types listed below are accepted, so arbitrary Python cannot be
executed.
"""

from __future__ import annotations

import ast

from .circuit import Circuit, Ct


class CircuitSyntaxError(ValueError):
    pass


def build(source: str, circuit: Circuit) -> Ct:
    """Evaluate `source` and return the output ciphertext."""
    # '^' is a power here, not Python's XOR, see the module docstring; and the
    # language has no blocks, so indentation carries no meaning
    lines = source.replace("^", "**").replace(";", "\n").splitlines()
    source = "\n".join(line.strip() for line in lines)
    try:
        tree = ast.parse(source.strip(), mode="exec")
    except SyntaxError as exc:                       # pragma: no cover - message passthrough
        raise CircuitSyntaxError(f"syntax error: {exc.msg} (line {exc.lineno})") from exc

    env: dict[str, Ct] = {}
    last: Ct | None = None

    for stmt in tree.body:
        if isinstance(stmt, ast.Assign):
            if len(stmt.targets) != 1 or not isinstance(stmt.targets[0], ast.Name):
                raise CircuitSyntaxError("only simple assignments 'name = ...' are allowed")
            value = _eval(stmt.value, env, circuit)
            name = stmt.targets[0].id
            if isinstance(value, int):
                raise CircuitSyntaxError(f"'{name}' is a number, not a ciphertext")
            value.label = name
            env[name] = value
            last = value
        elif isinstance(stmt, ast.Expr):
            last = _eval(stmt.value, env, circuit)
        else:
            raise CircuitSyntaxError(f"unsupported statement: {type(stmt).__name__}")

    if last is None:
        raise CircuitSyntaxError("the circuit is empty")
    if isinstance(last, int):
        raise CircuitSyntaxError("the circuit must end with a ciphertext, not a scalar")
    return env.get("out", last)


def _eval(node: ast.AST, env: dict, circuit: Circuit):
    if isinstance(node, ast.Constant):
        if isinstance(node.value, int):
            return node.value
        raise CircuitSyntaxError(f"only integer constants are allowed, got {node.value!r}")

    if isinstance(node, ast.Name):
        if node.id in env:
            return env[node.id]
        ct = circuit.input(node.id)          # undeclared name -> fresh ciphertext
        env[node.id] = ct
        return ct

    if isinstance(node, ast.BinOp):
        left = _eval(node.left, env, circuit)
        right = _eval(node.right, env, circuit)
        if isinstance(node.op, ast.Add):
            return _binary(left, right, "+")
        if isinstance(node.op, ast.Sub):
            return _binary(left, right, "-")
        if isinstance(node.op, ast.Mult):
            return _binary(left, right, "*")
        if isinstance(node.op, ast.Pow):            # '**', and '^' rewritten by build()
            if not isinstance(right, int):
                raise CircuitSyntaxError("the exponent must be an integer")
            if isinstance(left, int):
                return left ** right
            return left ** right
        raise CircuitSyntaxError(f"unsupported operator: {type(node.op).__name__}")

    if isinstance(node, ast.UnaryOp):
        operand = _eval(node.operand, env, circuit)
        if isinstance(node.op, ast.USub):
            return -operand
        if isinstance(node.op, ast.UAdd):
            return operand
        raise CircuitSyntaxError(f"unsupported unary operator: {type(node.op).__name__}")

    if isinstance(node, ast.Call):
        if not isinstance(node.func, ast.Name):
            raise CircuitSyntaxError("unsupported call")
        fname = node.func.id
        args = [_eval(a, env, circuit) for a in node.args]
        if fname == "rot":
            if not args or isinstance(args[0], int):
                raise CircuitSyntaxError("rot() needs a ciphertext")
            k = args[1] if len(args) > 1 else 5
            return circuit.rotate(args[0], k)
        if fname == "ms":
            if not args or isinstance(args[0], int):
                raise CircuitSyntaxError("ms() needs a ciphertext")
            return circuit.modswitch(args[0])
        if fname in ("fresh", "input"):
            name = node.args[0].id if node.args and isinstance(node.args[0], ast.Name) else None
            return circuit.input(name)
        raise CircuitSyntaxError(f"unknown function {fname}()")

    raise CircuitSyntaxError(f"unsupported expression: {type(node).__name__}")


def _binary(left, right, op: str):
    if isinstance(left, int) and isinstance(right, int):
        return {"+": left + right, "-": left - right, "*": left * right}[op]
    if op == "+":
        return left + right
    if op == "-":
        return left - right
    return left * right
