Programs for "Maximal supergravity in five dimensions with gauge algebra so(5,1) or so(4,2): no de Sitter critical point with bounded
three-form scalars".  Python 3.12, numpy 2.5.4, python-flint 0.9.0.

check5.py        decides.  A part of the proof.  Exact fractions and ball arithmetic.
                 certs DIR OUT SECONDS       tests every record of DIR/closed_*.jsonl and writes the keys of the valid ones
                 cover RANGE RAY DIR VDIR    do the valid boxes, together with the regions proved by hand, fill the range?  Exit code 0 only if yes
                 off RANGE RAY DIR VDIR      control: the same without the regions T and U of the theorem near the ray
                 test                        its own tests
repeat.sh        repeats the whole decision from ../records (about 15 minutes on one core)
check_text.py    tests the main formulas of the paper and the constants near the ray at sample points (about two minutes); not a part of the proof
exact27.py       the closed form of the potential against its definition with 27 x 27 matrices, all coefficients in exact fractions; then the table of
                 check5.py against the closed form.  A part of the proof (about a second)
potential27.py   the same comparison at a random point in floating point, written separately; not a part of the proof
search/          the programs that found the records (floating point; they also need scipy, cvxpy, clarabel).  Not needed for the decision.
                 They import check5.py: use PYTHONPATH=.. .  cross5.py compares the two programs and damages records on purpose.

Names in check5.py and in the paper
  box key (k1,i1,...,k4,i4)   the product of the intervals [i_r, i_r+1]/2^(k_r+1) for X_1,...,X_4
  axes 0,1,2,3,4,5            2,3,4,2',3',4'
  region M                    Proposition on small three-form part:  X1 <= 3/4 if X4 >= 0, X1 <= 1/2 otherwise
  region L                    Proposition on large X
  regions T, U, zone "ray"    three parts of the region of the theorem near the ray
  letters in a record         X halving (a = direction), S, E (with q1, q2: records for so(5,1), so(4,2), of kind f = E or G), L, R (ray)
  constants of an E record    ck = kappa c_1, h0 = eta/kappa, zeta, gam, o; tP, tN: beta_l = rho_l (1+g_l/2) + tP Phi/(2 s_1),
                              nu_l = psi s_l (1+g_l/2) + tN Z/2;  ray = 1: ray form
  constants of an S record    p = m_1,...,m_4, w_2, w_3, w_4 ;  mode coth: p = multipliers of coth(X_1) V_1, coth(X_2) V_2, V_1,...,V_4, then w_2, w_3, w_4
  constants of a G record     m, a, b, xi, W (types i and ii), th (type iii)

Records
  ../records/closed_small.jsonl.gz   X1 <= 2:        1667 boxes with records, 2344 halvings
  ../records/closed_large.jsonl.gz   2 <= X1 <= 4:  17065 boxes with records, 108 of kind L, 871 in the zone, 25775 halvings
  These are the records that the covering uses.  The search made more (322235 lines); they are attached to the release and not needed.
