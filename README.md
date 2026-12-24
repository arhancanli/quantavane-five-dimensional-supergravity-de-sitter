# Maximal supergravity in five dimensions with gauge algebra so(5,1) or so(4,2): no de Sitter critical point with bounded three-form scalars

**Arhan Canli** (Quantavane). Preprint, version 1.0, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. The proof is computer-assisted.

Maximal supergravity in five space-time dimensions has 42 scalar fields. If a part of its symmetry is gauged, a potential V for these fields appears. A critical point with V > 0 would be a de Sitter vacuum, stable or not. Critical points with V ≠ 0 are possible for five gauge algebras only: so(6), so(5,1), so(4,2), so(3,3) and su(3,1) ([earlier paper](https://github.com/arhancanli/quantavane-five-dimensional-supergravity-vacua)). For so(3,3) and su(3,1) points with V > 0 are known. For so(5,1) and so(4,2) none is known to us.

Twenty of the 42 scalars come from three-form fields. Up to symmetries they are described by four numbers X₁ ≥ X₂ ≥ X₃ ≥ |X₄| with X₁ ≥ X₂ + X₃ + X₄.

**Theorem.** For gauge algebra so(5,1) or so(4,2) the potential has no critical point with V > 0 and X₁ ≤ 4. The other scalars are not restricted.

## In plain words
The theorem bounds only the size of the three-form part. In the invariant metric of the scalar manifold in which X has length √(ΣXᵣ²), it covers every point at distance at most 4 from the 22-dimensional submanifold without three-form scalars, and no point at distance more than 8. The number 4 is where the computation ends. It has no physical meaning.

## What is not shown
- **The region X₁ > 4 is open.** So the paper does not show that these two theories have no de Sitter vacuum.
- Critical points with V = 0 are not excluded.
- For so(3,3) the statement is false: it has a known critical point with V > 0 (Günaydin, Romans, Warner 1986).
- su(3,1) and the non-semisimple gaugings are not covered. For the latter V = 0 at every critical point by the earlier paper.
- Nothing follows about quantum corrections, fewer supersymmetries or string theory in general.

## The idea
For a fixed three-form part X the potential is a quadratic form in a symmetric 6 × 6 matrix Y of fixed signature. For given X one can exclude all Y at once, with a suitable combination of the equations. Such a certificate is an inequality with a margin, so it holds on a small box around X. Neighbourhoods of X = 0 and of the ray X = (s, s, 0, 0) and a region of large X are done by hand. The rest is covered by 18 732 boxes with certificates.

## What was known
- The theories and the SO(3,3) point: Günaydin, Romans, Warner (1985, 1986). We could read only the abstracts.
- All critical points with a residual symmetry that contains U(2): Dall'Agata, Inverso, Partipilo ([arXiv:2101.04149](https://arxiv.org/abs/2101.04149)). There is none for so(5,1) and so(4,2).
- SO(6): 32 critical points in numerical searches ([arXiv:2002.12927](https://arxiv.org/abs/2002.12927), [arXiv:2003.03979](https://arxiv.org/abs/2003.03979)), all with V < 0.
- Other dimensions: in D = 4 critical points with V > 0 are known, for example for SO(4,4) and SO(5,3). In D = 6 to 9 there are none in theories with an action ([earlier paper](https://github.com/arhancanli/quantavane-maximal-supergravity-no-de-sitter)).
- We have not found the theorem in the literature. The search (INSPIRE, arXiv titles of December 2026, DataCite, GitHub, on 24 December 2026) was by keywords, titles and lists of citations.

## Repeat the decision
```
pip install numpy==2.5.4 python-flint==0.9.0
cd programs && ./repeat.sh
```
This tests every stored certificate again in ball arithmetic and exact fractions, and then checks that the boxes fill both ranges, X₁ ≤ 2 and 2 ≤ X₁ ≤ 4. It takes about 15 minutes on one core and ends with an error if one box is open.

| Path | What it is |
|---|---|
| `programs/check5.py` | decides the certificates and the covering; a part of the proof |
| `programs/exact27.py` | the closed form of the potential against its definition, all coefficients in exact fractions; a part of the proof |
| `programs/repeat.sh` | the whole decision from the stored records, with controls |
| `programs/check_text.py` | tests the formulas and constants of the paper at sample points |
| `programs/potential27.py` | the same comparison at a random point in floating point |
| `programs/search/` | the programs that found the certificates; not needed for the proof |
| `records/` | the certificates that the covering uses (4.6 MB) |

All records of the search (about 27 MB, more than the covering needs) are attached to the release.

## Status
Not peer reviewed. The proof is not formalized in a proof assistant. It rests on the paper on the five gauge algebras, on proofs by hand, on a closed form of the potential that `exact27.py` compares with the definition in exact fractions, and on `check5.py` with the library FLINT. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text and records: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
