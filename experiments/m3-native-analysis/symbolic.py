"""Expand one scalar torn mechanical balance from local compiler info JSON."""
import ast
import json
import operator
import re
import sys
import sympy as sp
from build import OUT

IDENT = re.compile(r"[a-zA-Z_$][\w.$]*(?:\[\d+(?:,\d+)*\])?")
OPS = {ast.Add:operator.add, ast.Sub:operator.sub, ast.Mult:operator.mul,
       ast.Div:operator.truediv, ast.Pow:operator.pow}


def parse(text, bindings):
    values = {}
    def token(match):
        name = match[0]
        if name in ("sin", "cos"):
            return name
        key = f"v{len(values)}"
        values[key] = bindings.get(name, sp.Symbol(name))
        return key
    def visit(node):
        if isinstance(node, ast.Name):
            return values[node.id]
        if isinstance(node, ast.Constant):
            return sp.Rational(str(node.value))
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return -visit(node.operand)
        if isinstance(node, ast.BinOp) and type(node.op) in OPS:
            return OPS[type(node.op)](visit(node.left), visit(node.right))
        if isinstance(node, ast.Call) and node.func.id in ("sin", "cos") and len(node.args)==1:
            return getattr(sp,node.func.id)(visit(node.args[0]))
        raise ValueError(f"Unsupported scalar expression {text}")
    return visit(ast.parse(IDENT.sub(token,text).replace("^","**"), mode="eval").body)


def derivative_name(name):
    if name.startswith("der(") and name.endswith(")"):
        return "$DER." + derivative_name(name[4:-1])
    return name


def balance(file):
    eqs = [e for e in json.loads(file.read_text())["equations"] if e.get("section")=="regular"]
    blocks = [e for e in eqs if e["tag"]=="tornsystem"]
    residuals = [e for e in eqs if e["tag"]=="residual"]
    if len(blocks)!=1 or len(residuals)!=1 or len(blocks[0]["defines"])!=1:
        raise ValueError(f"Requires one scalar torn balance; found {len(blocks)} blocks and {len(residuals)} residuals")
    bindings = {}
    for eq in eqs:
        if eq["tag"]=="residual":
            return sp.trigsimp(parse(eq["equation"][0],bindings))
        if eq["tag"] in ("assign","torn"):
            name, = eq["defines"]
            bindings[derivative_name(name)] = parse(eq["equation"][0],bindings)
    raise ValueError("Missing residual")


if __name__ == "__main__":
    case = sys.argv[1] if len(sys.argv)>1 else "PendulumRest"
    residual = balance(OUT / case / (case+"_info.json"))
    print("Native reduced balance =", residual)
    if case=="PendulumRest":
        # Identify apparatus axes and replace the exported parameter names by textbook notation.
        q,w,a,m,L,g,k = sp.symbols("q w a m L g k",real=True)
        params = {"joint.phi":q,"joint.w":w,"joint.z":a,"bob.I":0,"bob.m":m,"base.phi":0,
                  "rod.r[1]":0,"rod.r[2]":L,"planarWorld.constantGravity[1]":0,
                  "planarWorld.constantGravity[2]":-g,"spring.phi_rel0":0,"spring.c":k}
        residual = sp.simplify(residual.subs({sp.Symbol(n):v for n,v in params.items()}))
        accel, = sp.solve(residual,a)
        assert sp.simplify(accel-(m*g*L*sp.sin(q)-k*q)/(m*L**2))==0
        print("Static balance =",residual.subs(a,0))
        print("Jacobian =",sp.Matrix([w,accel]).jacobian([q,w]))
