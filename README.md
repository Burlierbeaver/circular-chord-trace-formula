# No Trace Formula for 3-Colourings of Even Circular Chord Graphs

**Jack Laclair**, University of Oklahoma. December 2026.

This repository contains a short mathematical note and the code that verifies every computational claim in it. The note concerns

> R. N. Lopez-Bonilla, J. Allagan, S. M. Langley and A. J. Clinton, *Golden ratio growth and phase transitions in chromatic counts of circular chord graphs*, arXiv:[2509.05845v1](https://arxiv.org/abs/2509.05845) [math.CO], 2025.

## Abstract

Lopez-Bonilla, Allagan, Langley and Clinton study the circular chord graphs $C_n^{(k)}$, obtained from the cycle $C_n$ by adding the chords $\{i,i+k\}$ and, for even $n$, the diameters $\{i,i+n/2\}$. They state that for fixed $(k,q)$ there is a finite matrix $A_{k,q}$ with $P(C_n^{(k)},q)=\operatorname{tr}(A_{k,q}^n)$ for all $n$ (their Theorem 3.1), and that for even $n=2m$ there is a matrix $\widehat A$ of size at most $144$ with $P(C_{2m}^{(3)},3)=\operatorname{tr}(\widehat A^{\,m})$ (their Theorem 3.5). We show that both statements are false for $k=q=3$: there is no complex matrix $B$, of any size, with $\operatorname{tr}(B^m)=P(C_{2m}^{(3)},3)$ for all sufficiently large $m$. The obstruction is an exact decomposition $P(C_{2m}^{(3)},3)=\operatorname{tr}(L_+^m)-\operatorname{tr}(L_-^m)$ in which the eigenvalue $-1$ occurs with coefficient $-1$. The correct count is a twisted trace $\operatorname{tr}(L^m\Pi)$, and the paired-window matrix in the proof of Theorem 3.5 gives, for example, $12$ instead of $42$ at $n=6$. We also show that the characteristic polynomial used in the proof of Theorem 3.4 omits a factor $(\lambda-1)^2$. That factor accounts exactly for the additive constant $2$ that the proof fits to data, so the closed form of Theorem 3.4 is correct. Along odd $n$, the minimal linear recurrence has order $8$, not $7$. Every value in Table 1 of the paper ($6\le n\le35$) is correct.

## Main results

| Result in the note | Statement |
|---|---|
| Theorem 3.2 | No complex matrix $B$, of any size, satisfies $\operatorname{tr}(B^m) = P(C_{2m}^{(3)},3)$ for all large $m$: the eigenvalue $-1$ occurs with coefficient $-1$. Hence Theorems 3.1 and 3.5 of the preprint fail for $k=q=3$. |
| Lemma 3.1 | The correct even-$n$ count is a twisted trace $P(C_{2m}^{(3)},3) = \operatorname{tr}(L^m\Pi)$ with a $54 \times 54$ matrix $L$; the paired-window matrix as described gives e.g. 12 instead of 42 at $n=6$. |
| Proposition 2.1 | The window matrix has characteristic polynomial $(\lambda-1)^2(\lambda^2-\lambda-1)(\lambda^2+\lambda+1)(\lambda^3+\lambda^2+1)^2$; the omitted double eigenvalue 1 is the constant 2 fitted in the proof of Theorem 3.4, which is correct. The recurrence has order 8, not 7. |
| Section 4 | All values of Table 1 ($6 \le n \le 35$) are correct; the conclusions of Corollary 4.1 survive with a different proof. |

## Repository contents

| Path | Contents |
|---|---|
| `paper/paper.pdf` | The note |
| `paper/paper.tex` | LaTeX (amsart) source |
| `paper/paper.md` | Markdown source used to produce the PDF and Word versions |
| `paper/paper.docx` | Word version |
| `code/` | Verification code (see below) |
| `results/` | Complete output of the verification code |
| `reproduce.sh` | Re-runs the main verification and compares it with the archived output |
| `CITATION.cff` | Citation metadata |

## Verification

| Script | What it computes | Output | Runtime |
|---|---|---|---|
| `code/verify_chord.py` | Backtracking counts, window and ladder transfer matrices, exact characteristic polynomials, Berlekamp-Massey, and the spectral obstruction | `results/verify_chord.txt` | about 1 second |

All counts are exact (integer arithmetic only).

## Reproducing the results

Requirements: Python 3.8 or later; standard library only.

```bash
git clone https://github.com/Burlierbeaver/circular-chord-trace-formula
cd circular-chord-trace-formula
./reproduce.sh
```

## Citation

```bibtex
@misc{laclair2026chord,
  author       = {Laclair, Jack},
  title        = {No Trace Formula for 3-Colourings of Even Circular Chord Graphs},
  year         = {2026},
  howpublished = {\url{https://github.com/Burlierbeaver/circular-chord-trace-formula}}
}
```

## Declaration of generative AI use

During the preparation of this work the author used Claude (Anthropic) to carry out the computations, to write the verification code and to prepare a first draft of the manuscript. The author reviewed and edited the content as needed and takes full responsibility for the content of the publication.

## License

The code in this repository is released under the MIT License (see `LICENSE`). The text of the note is © 2026 Jack Laclair, all rights reserved.
