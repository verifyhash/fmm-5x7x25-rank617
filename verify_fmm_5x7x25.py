#!/usr/bin/env python3
"""Exhaustive exact check of the matrix multiplication schemes in tensors/.

File format: first line "n m p r"; then r lines "U | V | W", each part a list of "row,col,coef"
(0-based, exact rationals).  Scheme: for A (n x m), B (m x p), C = A.B (n x p),
  M_t = (sum U_t[i][j] A[i][j]) * (sum V_t[j][k] B[j][k]),   C[i][k] = sum_t W_t[i][k] M_t.

The check compares every one of the (n*m)*(m*p)*(n*p) coefficients of sum_t U_t (x) V_t (x) W_t with
the matrix multiplication tensor (all Brent equations), in exact integer arithmetic.  The tensor is
processed one output entry C[i][k] at a time.  Inside a slice, the m*p coefficients belonging to one
A-entry are held in a single Python integer written in base 2^L with signed digits; L is set
using a rigorous bound on the absolute value of every digit that can occur, so two such integers
are equal exactly when all their digits are equal.

Then a fail-closed mutation test: schemes with one coefficient changed, one coefficient removed, or
one product removed are checked against all Brent equations as well (the unaffected part of the
expansion is reused, the affected part is recomputed) and must all be rejected.
Standard library only.
"""
import os, sys
from fractions import Fraction

# file: n, m, p, rank, best catalogue rank
EXPECTED = {
    "mm_5x7x25_rank617.txt": (5, 7, 25, 617, 619),
}


def parse(path):
    with open(path) as f:
        lines = f.read().split("\n")
    n, m, p, r = (int(x) for x in lines[0].split())
    terms = []
    for line in lines[1:]:
        if not line.strip():
            continue
        parts = line.split("|")
        if len(parts) != 3:
            raise ValueError("bad line")
        term = []
        for part, (rows, cols) in zip(parts, ((n, m), (m, p), (n, p))):
            d = {}
            for tok in part.split():
                a, b, x = tok.split(",")
                a, b, x = int(a), int(b), Fraction(x)
                if not (0 <= a < rows and 0 <= b < cols) or (a, b) in d or x == 0:
                    raise ValueError("bad entry")
                d[(a, b)] = x
            term.append(d)
        terms.append(term)
    if len(terms) != r:
        raise ValueError("rank line does not match number of products")
    return n, m, p, terms


def _gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def to_integers(terms):
    """Multiply each factor family by the least common multiple of its denominators."""
    scale = [1, 1, 1]
    for t in terms:
        for q in range(3):
            for x in t[q].values():
                d = x.denominator
                scale[q] = scale[q] * d // _gcd(scale[q], d)
    its = [[{k: int(x * scale[q]) for k, x in t[q].items()} for q in range(3)] for t in terms]
    return its, scale[0] * scale[1] * scale[2]


def mutants(its):
    """Deterministic family of slightly damaged schemes: (label, index, replacement term or None)."""
    r = len(its)
    for idx in sorted({0, r - 1}):
        for part in range(3):
            key = sorted(its[idx][part])[0]
            for mode in ("bump", "drop"):
                t2 = [dict(d) for d in its[idx]]
                if mode == "bump":
                    t2[part][key] += 1
                else:
                    del t2[part][key]
                yield "%s term %d part %d" % (mode, idx, part), idx, t2
        yield "remove term %d" % idx, idx, None


def check(n, m, p, its, unit, muts):
    """Returns (scheme_is_matmul, [mutant_is_matmul ...]); every Brent equation is evaluated."""
    def big(d):
        return max([abs(x) for x in d.values()] or [0]) + 1
    bound = unit + sum(big(U) * big(V) * big(W) for U, V, W in its)
    bound += sum(big(t[0]) * big(t[1]) * big(t[2]) for _, _, t in muts if t is not None)
    L = (2 * bound + 2).bit_length() + 1          # every digit has absolute value < 2^(L-1)

    def pack(V):
        return sum(x << (L * (j * p + k)) for (j, k), x in V.items())

    Us = [[(i * m + j, x) for (i, j), x in t[0].items()] for t in its]
    Vp = [pack(t[1]) for t in its]
    by_w = {}
    for t, term in enumerate(its):
        for key, w in term[2].items():
            by_w.setdefault(key, []).append((t, w))
    mU = [None if t is None else [(i * m + j, x) for (i, j), x in t[0].items()] for _, _, t in muts]
    mV = [None if t is None else pack(t[1]) for _, _, t in muts]
    base_ok = True
    mut_ok = [True] * len(muts)
    for i in range(n):
        for k in range(p):
            acc = {}
            get = acc.get
            for t, w in by_w.get((i, k), ()):
                wv = w * Vp[t]
                for ka, xa in Us[t]:
                    acc[ka] = get(ka, 0) + xa * wv
            want = {i * m + j: unit << (L * (j * p + k)) for j in range(m)}
            bad = set(ka for ka, v in acc.items() if v != want.get(ka, 0))
            bad.update(ka for ka in want if ka not in acc)
            if bad:
                base_ok = False
            for q, (_, idx, new) in enumerate(muts):
                old_w = its[idx][2].get((i, k))
                new_w = None if new is None else new[2].get((i, k))
                delta = {}
                if old_w is not None:
                    wv = old_w * Vp[idx]
                    for ka, xa in Us[idx]:
                        delta[ka] = delta.get(ka, 0) - xa * wv
                if new_w is not None:
                    wv = new_w * mV[q]
                    for ka, xa in mU[q]:
                        delta[ka] = delta.get(ka, 0) + xa * wv
                for ka in bad.union(delta):
                    if get(ka, 0) + delta.get(ka, 0) != want.get(ka, 0):
                        mut_ok[q] = False
                        break
    return base_ok, mut_ok


def main():
    here = os.path.join(os.path.dirname(os.path.abspath(__file__)), "tensors")
    files = sorted(os.listdir(here))
    if files != sorted(EXPECTED):
        print("[VERIFY FAIL] unexpected file list", files)
        return 1
    for name in files:
        n, m, p, r, cat = EXPECTED[name]
        n2, m2, p2, terms = parse(os.path.join(here, name))
        if (n2, m2, p2, len(terms)) != (n, m, p, r) or not r < cat:
            print("[VERIFY FAIL] header mismatch in", name)
            return 1
        its, unit = to_integers(terms)
        muts = list(mutants(its))
        ok, mut_ok = check(n, m, p, its, unit, muts)
        if not ok:
            print("[VERIFY FAIL] not a matrix multiplication scheme:", name)
            return 1
        for (label, _, _), accepted in zip(muts, mut_ok):
            if accepted:
                print("[VERIFY FAIL] mutant accepted:", name, label)
                return 1
        ints = all(x.denominator == 1 for t in terms for d in t for x in d.values())
        print("OK <%d,%d,%d> rank %d (catalogue %d), all %d Brent equations hold, %d/%d mutants rejected, %s coefficients"
              % (n, m, p, r, cat, (n * m) * (m * p) * (n * p), len(muts), len(muts), "integer" if ints else "rational"))
        sys.stdout.flush()
    print("[VERIFY PASS]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
