---
title: "No Trace Formula for 3-Colourings of Even Circular Chord Graphs"
author: "Jack Laclair"
date: "December 2026"
---

## Abstract

Lopez-Bonilla, Allagan, Langley and Clinton study the circular chord graphs $C_n^{(k)}$, obtained from the cycle $C_n$ by adding the chords $\{i,i+k\}$ and, for even $n$, the diameters $\{i,i+n/2\}$. They state that for fixed $(k,q)$ there is a finite matrix $A_{k,q}$ with $P(C_n^{(k)},q)=\operatorname{tr}(A_{k,q}^n)$ for all $n$ (their Theorem 3.1), and that for even $n=2m$ there is a matrix $\widehat A$ of size at most $144$ with $P(C_{2m}^{(3)},3)=\operatorname{tr}(\widehat A^{\,m})$ (their Theorem 3.5). We show that both statements are false for $k=q=3$: there is no complex matrix $B$, of any size, with $\operatorname{tr}(B^m)=P(C_{2m}^{(3)},3)$ for all sufficiently large $m$. The obstruction is an exact decomposition $P(C_{2m}^{(3)},3)=\operatorname{tr}(L_+^m)-\operatorname{tr}(L_-^m)$ in which the eigenvalue $-1$ occurs with coefficient $-1$. The correct count is a twisted trace $\operatorname{tr}(L^m\Pi)$, and the paired-window matrix in the proof of Theorem 3.5 gives, for example, $12$ instead of $42$ at $n=6$. We also show that the characteristic polynomial used in the proof of Theorem 3.4 omits a factor $(\lambda-1)^2$. That factor accounts exactly for the additive constant $2$ that the proof fits to data, so the closed form of Theorem 3.4 is correct. Along odd $n$, the minimal linear recurrence has order $8$, not $7$. Every value in Table 1 of the paper ($6\le n\le35$) is correct.

**Keywords:** chromatic polynomial; circulant graph; transfer matrix; linear recurrence; counterexample.

**2020 Mathematics Subject Classification:** 05C15, 05C30, 05A15.

## 1. Introduction

For $n\ge 6$, let $C_n^{(3)}$ be the graph on $\mathbb Z_n$ with edges $\{i,i+1\}$ and $\{i,i+3\}$, and also $\{i,i+n/2\}$ when $n$ is even. Write $a(n)=P(C_n^{(3)},3)$ for its number of proper 3-colourings. Lopez-Bonilla, Allagan, Langley and Clinton [1] prove or state the following.

- **Theorem 3.1 of [1].** For fixed parameters $(k,q)$ there is a finite matrix $A_{k,q}$ with $P(C_n^{(k)},q)=\operatorname{tr}(A_{k,q}^n)$. The proof uses the automaton on windows $(c_i,\dots,c_{i+k-1})$ of length $k$.
- **Theorem 3.4 of [1].** For odd $n$, $a(n)=L_n+2\cos(2\pi n/3)+2s_n+2$, where $L_n$ is the Lucas sequence and $s_{n+3}=-s_{n+2}-s_n$, $(s_0,s_1,s_2)=(3,-1,1)$. The proof states that the window matrix $A$ has characteristic polynomial $(\lambda^2-\lambda-1)(\lambda^2+\lambda+1)(\lambda^3+\lambda^2+1)^2$, and it fixes the constant $2$ by matching the computed value $a(9)=18$ against $\operatorname{tr}(A^9)=16$. The introduction calls the result "a precise order-7 linear recurrence".
- **Theorem 3.5 of [1].** For $n=2m$ there is a matrix $\widehat A$ of size at most $144$ with $a(2m)=\operatorname{tr}(\widehat A^{\,m})$. The proof uses pairs of compatible windows at positions $i$ and $i+m$.

**Our results.**

1. **Proposition 2.1.** The $12\times12$ window matrix has characteristic polynomial $(\lambda-1)^2(\lambda^2-\lambda-1)(\lambda^2+\lambda+1)(\lambda^3+\lambda^2+1)^2$. Hence $a(n)=\operatorname{tr}(A^n)$ exactly for odd $n$, and $\operatorname{tr}(A^9)=18$. Theorem 3.4 is correct, but its proof needs this repair, and the minimal recurrence has order $8$.
2. **Lemma 3.1.** $a(2m)=\operatorname{tr}(L^m\Pi)$ for an explicit $54\times54$ matrix $L$ and an involution $\Pi$.
3. **Theorem 3.2.** No complex matrix $B$ satisfies $\operatorname{tr}(B^m)=a(2m)$ for all large $m$. Consequently Theorems 3.1 and 3.5 of [1] are false for $k=q=3$ (Corollary 3.3).
4. **Section 4.** All entries of Table 1 of [1] are correct, and the conclusions of Corollary 4.1 of [1] remain valid with a different proof.

All computations are exact and are reproduced by the script `verify_chord.py`, which uses only the Python standard library.

## 2. Odd $n$: the proof of Theorem 3.4

Let $W$ be the set of $12$ triples $(c_0,c_1,c_2)\in\{0,1,2\}^3$ with $c_0\ne c_1\ne c_2$. Let $A$ be the $W\times W$ matrix with $A_{w,w'}=1$ exactly when $w'=(c_1,c_2,x)$ with $x\notin\{c_2,c_0\}$. This is the matrix $A_{3,3}$ of Theorem 3.1 of [1]. For odd $n\ge7$ the graph $C_n^{(3)}$ has no diameters, and its proper 3-colourings correspond bijectively to closed walks of length $n$ in this automaton. Hence
$$a(n)=\operatorname{tr}(A^n)\qquad(n\text{ odd},\ n\ge7),$$
with no additive constant. This identity is confirmed numerically for $7\le n\le39$.

**Proposition 2.1.** $\det(\lambda I-A)=(\lambda-1)^2(\lambda^2-\lambda-1)(\lambda^2+\lambda+1)(\lambda^3+\lambda^2+1)^2$.

*Proof.* Exact computation (Faddeev–LeVerrier over $\mathbb Q$). The expanded polynomial is $\lambda^{12}-3\lambda^{10}+2\lambda^6+3\lambda^4-2\lambda^3-1$. $\square$

The factorisation stated in [1] has degree $10$, but $A$ is a $12\times12$ matrix. The missing double eigenvalue $1$ contributes exactly $2$ to $\operatorname{tr}(A^n)$, so
$$\operatorname{tr}(A^n)=L_n+2\cos(2\pi n/3)+2s_n+2 .$$
This is the formula of Theorem 3.4, now with a complete proof. In particular, $\operatorname{tr}(A^9)=18$, not $16$ as stated in [1]. The constant was described in [1] as arising from "contributions to the coloring count not captured by the transfer-block trace", but no such contributions exist.

The trace sequence has $8$ distinct nonzero eigenvalues, namely $1,\varphi,\psi,\omega,\bar\omega$ and the three roots of $\lambda^3+\lambda^2+1$, so its minimal linear recurrence has order $8$. The same holds along odd indices. Berlekamp–Massey applied to $a(7),a(9),\dots,a(39)$ returns order $8$. The phrases "seven distinct eigenvalues" and "order-7 linear recurrence" in [1] should therefore read eight.

## 3. Even $n$: Theorems 3.1 and 3.5

For even $n$ the diameters are edges, and the window automaton of Theorem 3.1 does not see them. For example, $\operatorname{tr}(A^8)=90$ and $\operatorname{tr}(A^{12})=522$, whereas $a(8)=a(12)=0$. Table 2 compares the values. So the specific matrix in the proof of Theorem 3.1 fails for even $n$. We now show that every matrix fails.

**The correct transfer matrix.** Let $S$ be the set of pairs $(w,v)\in W\times W$ with $w_j\ne v_j$ for $j=0,1,2$, so that $|S|=54$. Let $L$ be the $S\times S$ matrix with $L_{(w,v),(w',v')}=1$ exactly when $w'=(w_1,w_2,x)$ and $v'=(v_1,v_2,y)$ with
$$x\notin\{w_2,w_0\},\qquad y\notin\{v_2,v_0\},\qquad x\ne y.$$
Let $\Pi$ be the permutation matrix of the involution $(w,v)\mapsto(v,w)$. Then $\Pi$ commutes with $L$.

**Lemma 3.1.** For every $m\ge3$, $a(2m)=\operatorname{tr}(L^m\Pi)=\sum_{s\in S}(L^m)_{s,\Pi s}$.

*Proof.* Let $n=2m$, and let $c$ be a proper 3-colouring of $C_n^{(3)}$. Put $s_i=\big((c_i,c_{i+1},c_{i+2}),(c_{i+m},c_{i+m+1},c_{i+m+2})\big)$ with indices mod $n$. Each $s_i$ lies in $S$ because of the diameter edges. Each step $s_i\to s_{i+1}$ is allowed by $L$ because of the edges at $i+3$ and $i+m+3$. Moreover $s_m=\Pi s_0$. Conversely, let $s_0,\dots,s_m$ be a walk with $s_m=\Pi s_0$. The first components determine $c_0,\dots,c_{m+2}$, and the second components determine $c_m,\dots,c_{2m+2}$. These agree on $c_m,c_{m+1},c_{m+2}$, and they give $c_{2m+j}=c_j$ for $j=0,1,2$, because $s_m=\Pi s_0$. As $i$ runs over $0,\dots,m-1$, the step $s_i\to s_{i+1}$ checks the edges $\{i+2,i+3\}$, $\{i,i+3\}$, $\{i+m+2,i+m+3\}$, $\{i+m,i+m+3\}$ and $\{i+3,i+m+3\}$. Together with the conditions in $s_0\in S$, this covers every cycle edge, chord and diameter of $C_n^{(3)}$. So walks of this kind correspond bijectively to proper colourings. $\square$

Lemma 3.1 is confirmed against exhaustive backtracking for $6\le n\le24$ and against Table 1 of [1] for all even $n\le34$. The construction in the proof of Theorem 3.5 of [1] uses the same kind of state space, but closes the walk with $s_m=s_0$ instead of $s_m=\Pi s_0$. That closure condition counts the wrong objects: for $6 \le n \le 24$ it gives $12, 114, 180, 858, \dots$ in place of $42, 0, 186, 0, \dots$ (Table 2). The reading in which the chord condition is imposed in the transitions also gives wrong values.

**Table 2.** Values for even $n$. Here $A$ is the window matrix of Theorem 3.1, $\widehat A$ is the paired-window matrix as described in the proof of Theorem 3.5, and $L,\Pi$ are as in Lemma 3.1.

| $n$ | $a(n)$ (Table 1 of [1]) | $\operatorname{tr}(A^n)$ | $\operatorname{tr}(\widehat A^{\,n/2})$ | $\operatorname{tr}(L^{n/2}\Pi)$ |
|---:|---:|---:|---:|---:|
| 6 | 42 | 42 | 12 | 42 |
| 8 | 0 | 90 | 114 | 0 |
| 10 | 186 | 216 | 180 | 186 |
| 12 | 0 | 522 | 858 | 0 |
| 14 | 930 | 1266 | 1932 | 930 |
| 16 | 0 | 3114 | 7074 | 0 |
| 18 | 4578 | 7728 | 18660 | 4578 |
| 20 | 120 | 19308 | 61098 | 120 |

**Theorem 3.2.** There is no square complex matrix $B$, of any size, such that $\operatorname{tr}(B^m)=a(2m)$ for all sufficiently large $m$.

*Proof.* Since $\Pi^2=I$ and $\Pi L=L\Pi$, the space $\mathbb C^S$ splits into the $L$-invariant eigenspaces $V_\pm=\ker(\Pi\mp I)$, each of dimension $27$. Write $L_\pm=L|_{V_\pm}$. Then $\operatorname{tr}(L^m\Pi)=\operatorname{tr}(L_+^m)-\operatorname{tr}(L_-^m)$. Exact computation gives
$$\det(\lambda I-L_+)=(\lambda-1)(\lambda^4+\lambda^3+2\lambda^2+1)(\lambda^4-\lambda^3-2\lambda^2-2\lambda-1)\,g_+(\lambda)^2,$$
$$\det(\lambda I-L_-)=(\lambda+1)(\lambda^4+\lambda^3-1)(\lambda^4-\lambda^3-2\lambda+1)\,g_-(\lambda)^2,$$
where $g_\pm$ are explicit polynomials of degree $9$ (see `verify_chord.py`), and neither $g_+$ nor $g_-$ vanishes at $\pm1$. By Lemma 3.1, for $m\ge3$,
$$a(2m)=\sum_{\lambda\ne0}\big(\mu_+(\lambda)-\mu_-(\lambda)\big)\lambda^m,\tag{1}$$
where $\mu_\pm(\lambda)$ is the algebraic multiplicity of $\lambda$ as an eigenvalue of $L_\pm$. In particular $\mu_+(-1)-\mu_-(-1)=0-1=-1$.

Now suppose $\operatorname{tr}(B^m)=a(2m)$ for all $m\ge m_0$. Then $\operatorname{tr}(B^m)=\sum_{\lambda\ne0}\mu_B(\lambda)\lambda^m$, where $\mu_B(\lambda)\ge0$ is the algebraic multiplicity of $\lambda$ as an eigenvalue of $B$. Two finite sums $\sum c_\lambda\lambda^m$ over distinct nonzero $\lambda$ that agree for all $m\ge m_0$ have equal coefficients, because the corresponding Vandermonde matrix is invertible. Comparing with (1) gives $\mu_B(-1)=-1$, which is impossible. $\square$

**Corollary 3.3.** Theorems 3.1 and 3.5 of [1] are false for $k=q=3$. If $\operatorname{tr}(A^n)=a(n)$ held for all large $n$, then $B=A^2$ would contradict Theorem 3.2.

The statement "no matrix of size at most 144" in Theorem 3.5 is thus not a matter of size. No matrix of any size works, and the obstruction is the sign. The even-index sequence is a difference of two trace sequences, and such sequences do not have the positivity built into a trace.

## 4. What remains correct

- **Table 1 of [1].** Every value $a(n)$ for $6\le n\le35$ is correct. We checked the odd entries by $\operatorname{tr}(A^n)$, the even entries by Lemma 3.1, and the entries with $n\le24$ by exhaustive backtracking. The worked inclusion–exclusion value $a(10)=216-5\cdot6=186$ in Section 3 of [1] is also correct.
- **Theorem 3.4 of [1].** The closed form is correct, and the asymptotic $a(n)=\varphi^n+O(\rho^n)$ along odd $n$ follows from Proposition 2.1.
- **Corollary 4.1 of [1].** Its proof uses $a(n)=\operatorname{tr}(A^n)$ for all $n\ge6$, which is false. But $(a(n))_{n\ge6}$ is still a linear recurrence sequence, since by Section 2 and Lemma 3.1 it interleaves two linear recurrence sequences. So the Skolem–Mahler–Lech conclusion in part (i) holds. Parts (ii) and (iii) use only odd $n$ and Table 1, which are correct.
- **Chromatic number.** Consistent with Table 3 of [1], $C_n^{(3)}$ is 4-colourable for every $6\le n\le60$.

## 5. Summary

The numerical results of [1] are correct, and the odd-$n$ closed form of Theorem 3.4 holds once the missing double eigenvalue $1$ is included. The two transfer-matrix statements on which the paper's framework rests are false for $k=q=3$. The general trace formula of Theorem 3.1 fails for even $n$, and so does the paired-window trace formula of Theorem 3.5. No trace of matrix powers can reproduce the even-$n$ counts, because they carry a negative eigenvalue multiplicity. The correct statement is the twisted trace $a(2m)=\operatorname{tr}(L^m\Pi)$ of Lemma 3.1.

## References

[1] R. N. Lopez-Bonilla, J. Allagan, S. M. Langley and A. J. Clinton, *Golden ratio growth and phase transitions in chromatic counts of circular chord graphs*, arXiv:2509.05845v1 [math.CO], 2025.

[2] G. Everest, A. van der Poorten, I. Shparlinski and T. Ward, *Recurrence Sequences*, Mathematical Surveys and Monographs 104, American Mathematical Society, 2003.

[3] R. P. Stanley, *Enumerative Combinatorics, Vol. 1*, 2nd ed., Cambridge University Press, 2012, Section 4.7.

## Declaration of generative AI use

During the preparation of this work the author used Claude (Anthropic) to carry out the computations, to write the verification code and to prepare a first draft of the manuscript. The author reviewed and edited the content as needed and takes full responsibility for the content of the publication.
