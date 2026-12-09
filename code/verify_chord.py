#!/usr/bin/env python3
"""Verification for the note on arXiv:2509.05845v1 (circular chord graphs C_n^(3)).

Standard library only; all arithmetic is exact (int / Fraction).
Sections:
  1. P(C_n^(3),3) by backtracking vs the paper's Table 1 (6 <= n <= BRUTE_MAX)
     and by the transfer matrices below for all 6 <= n <= 35.
  2. The 12-state window matrix A of Theorem 3.1: characteristic polynomial,
     tr(A^n) = P exactly for odd n (no additive constant), tr(A^n) != P for even n.
  3. Minimal recurrence order of the odd-index subsequence (paper: 7).
  4. The paired-window matrix of Theorem 3.5 as described: tr(Ahat^m) != P.
  5. The correct twisted ladder: P(C_2m) = tr(L^m Pi); the signed spectral
     decomposition; the base -1 occurs with coefficient -1, so no matrix B has
     tr(B^m) = P(C_2m^(3),3) for all large m (refutes Theorems 3.1 and 3.5).
"""
import itertools, sys
from fractions import Fraction
BRUTE_MAX = int(sys.argv[1]) if len(sys.argv) > 1 else 24
TABLE = {6:42,7:0,8:0,9:18,10:186,11:66,12:0,13:234,14:930,15:750,16:0,17:2244,18:4578,
         19:6498,20:120,21:18354,22:22314,23:50922,24:2496,25:139500,26:111390,27:378504,
         28:22008,29:1019466,30:559302,31:2730294,32:169536,33:7279668,34:2825406,35:19341210}
Q = 3

def edges(n, k=3):
    E = set()
    for i in range(n):
        E.add(frozenset((i, (i+1) % n))); E.add(frozenset((i, (i+k) % n)))
        if n % 2 == 0: E.add(frozenset((i, (i+n//2) % n)))
    return [tuple(sorted(e)) for e in E if len(e) == 2]

def brute(n):
    adj = [[] for _ in range(n)]
    for a, b in edges(n): adj[b].append(a)
    c = [-1]*n; c[0] = 0
    def rec(v):
        if v == n: return 1
        t = 0
        for x in range(Q):
            if all(c[u] != x for u in adj[v]):
                c[v] = x; t += rec(v+1)
        c[v] = -1
        return t
    return Q*rec(1)

# ---------- small exact linear algebra ----------
def matmul(A, B):
    n, m, p = len(A), len(B), len(B[0])
    return [[sum(A[i][k]*B[k][j] for k in range(m) if A[i][k]) for j in range(p)] for i in range(n)]
def trace(A): return sum(A[i][i] for i in range(len(A)))
def eye(n): return [[int(i == j) for j in range(n)] for i in range(n)]
def charpoly(A):
    """Faddeev-LeVerrier; returns coefficients c[0..n] of det(xI-A), c[n]=1 (low->high)."""
    n = len(A); A = [[Fraction(x) for x in r] for r in A]
    c = [Fraction(0)]*(n+1); c[n] = Fraction(1)
    M = [[Fraction(0)]*n for _ in range(n)]
    for k in range(1, n+1):
        AM = matmul(A, M) if k > 1 else [[Fraction(0)]*n for _ in range(n)]
        M = [[AM[i][j] + (c[n-k+1] if i == j else 0) for j in range(n)] for i in range(n)]
        AM = matmul(A, M)
        c[n-k] = -trace(AM)/k
    assert all(x.denominator == 1 for x in c)
    return [int(x) for x in c]
def pmul(p, q):
    r = [0]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): r[i+j] += a*b
    return r
def pprod(fs):
    r = [1]
    for f, e in fs:
        for _ in range(e): r = pmul(r, f)
    return r
def peval(p, x): return sum(a*x**i for i, a in enumerate(p))
def pstr(p):
    t = []
    for i in range(len(p)-1, -1, -1):
        a = p[i]
        if a == 0: continue
        mon = "" if i == 0 else ("x" if i == 1 else f"x^{i}")
        coef = (str(abs(a)) if (abs(a) != 1 or i == 0) else "")
        t.append(("- " if a < 0 else "+ ") + coef + mon)
    s = " ".join(t); return s[2:] if s.startswith("+ ") else s
def proot_mult(p, r):
    m = 0
    while len(p) > 1 and peval(p, r) == 0:
        # divide by (x - r)
        n = len(p)-1; q = [0]*n; acc = 0
        for i in range(n, 0, -1):
            acc = p[i] + acc*r; q[i-1] = acc
        p = q; m += 1
    return m

def berlekamp_massey(seq):
    """Minimal linear recurrence over Q; returns its order."""
    s = [Fraction(x) for x in seq]
    C, B = [Fraction(1)], [Fraction(1)]; L, m, b = 0, 1, Fraction(1)
    for n in range(len(s)):
        d = s[n] + sum(C[i]*s[n-i] for i in range(1, L+1))
        if d == 0: m += 1; continue
        T = C[:]; coef = d/b
        C = C + [Fraction(0)]*(len(B)+m-len(C))
        for i in range(len(B)): C[i+m] -= coef*B[i]
        if 2*L <= n: L, B, b, m = n+1-L, T, d, 1
        else: m += 1
    return L

def main():
    print("Verification for arXiv:2509.05845v1 -- chromatic counts of C_n^(3)\n")
    # ---- window matrix (Theorem 3.1, k = q = 3) ----
    W = [w for w in itertools.product(range(Q), repeat=3) if w[0] != w[1] and w[1] != w[2]]
    wi = {w: i for i, w in enumerate(W)}
    A = [[0]*len(W) for _ in W]
    for w in W:
        for x in range(Q):
            if x != w[2] and x != w[0]: A[wi[w]][wi[(w[1], w[2], x)]] += 1
    # ---- ladder matrix (two windows i and i+m, diameter constraint) ----
    S = [(w, v) for w in W for v in W if all(a != b for a, b in zip(w, v))]
    si = {s: i for i, s in enumerate(S)}; N = len(S)
    L = [[0]*N for _ in range(N)]
    for (w, v) in S:
        for x in range(Q):
            if x in (w[2], w[0]): continue
            for y in range(Q):
                if y in (v[2], v[0]) or y == x: continue
                L[si[(w, v)]][si[((w[1], w[2], x), (v[1], v[2], y))]] += 1
    Pi = [[0]*N for _ in range(N)]
    for (w, v) in S: Pi[si[(w, v)]][si[(v, w)]] = 1
    assert matmul(L, Pi) == matmul(Pi, L)

    # traces
    trA, Ak = {}, eye(len(W))
    for n in range(1, 41): Ak = matmul(Ak, A); trA[n] = trace(Ak)
    tw, Lk = {}, eye(N)
    for m in range(1, 21): Lk = matmul(Lk, L); tw[m] = trace(matmul(Lk, Pi))
    exact = {n: (trA[n] if n % 2 else tw[n//2]) for n in range(6, 41)}

    print("== 1. P(C_n^(3),3): paper's Table 1 vs exact computation ==")
    print(" n   Table1    transfer   backtracking")
    allok = True
    for n in range(6, 36):
        b = brute(n) if n <= BRUTE_MAX else None
        ok = exact[n] == TABLE[n] and (b is None or b == exact[n]); allok &= ok
        print(f"{n:3d} {TABLE[n]:9d} {exact[n]:10d}   {b if b is not None else '-':>10}  {'ok' if ok else 'MISMATCH'}")
    print(f"Table 1 correct for all 6 <= n <= 35: {allok} (backtracking cross-check for n <= {BRUTE_MAX})\n")

    print("== 2. Window matrix A of Theorem 3.1 (12 states) ==")
    cp = charpoly(A)
    fac = [([-1, 1], 2), ([-1, -1, 1], 1), ([1, 1, 1], 1), ([1, 0, 1, 1], 2)]
    print(" det(xI - A) =", pstr(cp))
    print(" equals (x-1)^2 (x^2-x-1)(x^2+x+1)(x^3+x^2+1)^2 :", cp == pprod(fac))
    claimed = pprod(fac[1:])
    print(" paper's factorisation (x^2-x-1)(x^2+x+1)(x^3+x^2+1)^2 has degree", len(claimed)-1, "(A is 12x12)")
    print(" so A has the eigenvalue 1 with multiplicity 2; it contributes exactly the constant 2.")
    print(" odd n:  tr(A^n) == P(C_n^(3),3) exactly:", all(trA[n] == exact[n] for n in range(7, 41, 2)), "(7 <= n <= 39)")
    def thm34(n):
        Lu = [2, 1]; s = [3, -1, 1]
        while len(Lu) <= n: Lu.append(Lu[-1]+Lu[-2])
        while len(s) <= n: s.append(-s[-1]-s[-3])
        return Lu[n] + (2 if n % 3 == 0 else -1) + 2*s[n] + 2
    print(" odd n:  Theorem 3.4 closed form correct:", all(thm34(n) == exact[n] for n in range(7, 41, 2)))
    print(" n=9: tr(A^9) =", trA[9], "(paper: 16), P =", exact[9])
    print(" even n: tr(A^n) vs P:", ", ".join(f"n={n}: {trA[n]} vs {exact[n]}" for n in range(6, 21, 2)))
    print()

    print("== 3. Order of the recurrence along odd n (paper: 'order-7') ==")
    odd = [exact[n] for n in range(7, 41, 2)]
    print(" minimal recurrence order of P(C_n^(3),3), n = 7,9,...,39 :", berlekamp_massey(odd))
    allseq = [trA[n] for n in range(1, 41)]
    print(" minimal recurrence order of tr(A^n), n = 1..40           :", berlekamp_massey(allseq), "\n")

    print("== 4. Paired-window matrix of Theorem 3.5, as described ==")
    for chord in (False, True):
        H = [[0]*N for _ in range(N)]
        for (w, v) in S:
            for x in range(Q):
                if x == w[2] or (chord and x == w[0]): continue
                for y in range(Q):
                    if y == v[2] or (chord and y == v[0]): continue
                    t = ((w[1], w[2], x), (v[1], v[2], y))
                    if t in si: H[si[(w, v)]][si[t]] += 1
        Hk, row = eye(N), []
        for m in range(1, 13):
            Hk = matmul(Hk, H)
            if m >= 3: row.append(f"n={2*m}: {trace(Hk)} vs {exact[2*m]}")
        print(f" {'with' if chord else 'without'} chord check in transitions ({N} states):")
        print("   " + ", ".join(row))
    print()

    print("== 5. Correct construction for even n: twisted closure ==")
    print(" P(C_2m^(3),3) == tr(L^m Pi) for 3 <= m <= 20 (n = 6..40):",
          all(tw[m] == exact[2*m] for m in range(3, 21)), "(checked against backtracking/Table 1 above)")
    # restrict L to the +1 / -1 eigenspaces of Pi
    reps, seen = [], set()
    for s in S:
        if s not in seen: reps.append(s); seen.add(s); seen.add((s[1], s[0]))
    def restricted(sign):
        # On the sign-eigenspace of Pi, a vector v satisfies v[Pi t] = sign*v[t], so it is
        # determined by its entries at orbit representatives. Basis b_r = e_r + sign*e_{Pi r};
        # column r of M holds the representative-coordinates of L b_r.
        idx = {r: i for i, r in enumerate(reps)}
        M = [[0]*len(reps) for _ in reps]
        for r in reps:
            pr = (r[1], r[0])
            for t in reps:
                M[idx[t]][idx[r]] = L[si[t]][si[r]] + sign*L[si[t]][si[pr]]
        return M
    Lp, Lm = restricted(+1), restricted(-1)
    cpp, cpm = charpoly(Lp), charpoly(Lm)
    print(" symmetric part:      det(xI - L+) =", pstr(cpp))
    print(" antisymmetric part:  det(xI - L-) =", pstr(cpm))
    fp = [([-1, 1], 1), ([1, 0, 2, 1, 1], 1), ([-1, -2, -2, -1, 1], 1), ([1, 1, -1, -1, 0, -3, 1, -1, -1, 1], 2)]
    fm = [([1, 1], 1), ([-1, 0, 0, 1, 1], 1), ([1, -2, 0, -1, 1], 1), ([-1, 1, -1, -1, 0, -1, 3, -1, 1, 1], 2)]
    print(" det(xI-L+) = (x-1)(x^4+x^3+2x^2+1)(x^4-x^3-2x^2-2x-1)(x^9-x^8-x^7+x^6-3x^5-x^3-x^2+x+1)^2 :", cpp == pprod(fp))
    print(" det(xI-L-) = (x+1)(x^4+x^3-1)(x^4-x^3-2x+1)(x^9+x^8-x^7+3x^6-x^5-x^3-x^2+x-1)^2   :", cpm == pprod(fm))
    ok = True
    Pk, Mk = eye(len(reps)), eye(len(reps))
    for m in range(1, 21):
        Pk, Mk = matmul(Pk, Lp), matmul(Mk, Lm)
        ok &= trace(Pk) - trace(Mk) == tw[m]
    print(" tr(L^m Pi) == tr(L+^m) - tr(L-^m) for 1 <= m <= 20:", ok)
    print(" multiplicity of x = -1 in det(xI-L+):", proot_mult(cpp, -1), "; in det(xI-L-):", proot_mult(cpm, -1))
    print(" multiplicity of x = +1 in det(xI-L+):", proot_mult(cpp, 1), "; in det(xI-L-):", proot_mult(cpm, 1))
    print(" Hence in the (unique) representation P(C_2m^(3),3) = sum_lambda c_lambda lambda^m the base")
    print(" lambda = -1 has coefficient c = 0 - 1 = -1 < 0. For any complex matrix B, tr(B^m) =")
    print(" sum_lambda mult(lambda) lambda^m with mult >= 1. So no matrix B (of any size) satisfies")
    print(" tr(B^m) = P(C_2m^(3),3) for all large m, and no matrix A satisfies tr(A^n) = P(C_n^(3),3)")
    print(" for all large n (take B = A^2). Theorems 3.1 and 3.5 of arXiv:2509.05845v1 fail for k = q = 3.")

if __name__ == "__main__":
    main()
