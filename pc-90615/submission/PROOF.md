# Proof: the critical value of the one-dimensional contact process satisfies λ_c ≥ 1.62

Problem PC-90615, extinction side.

## 0. Statement

**Contact process on ℤ.** Every site is occupied or empty. An occupied site becomes empty at rate 1. An empty site becomes occupied at rate
λ·(number of occupied nearest neighbours). λ_c is the infimum of all λ for which the process started from one occupied site survives forever with positive
probability. The survival probability is nondecreasing in λ, so if the process dies out almost surely at some λ, then λ_c ≥ λ.

> **Theorem.** For λ = 81/50 the contact process on ℤ started from any finite set dies out almost surely. Hence **λ_c ≥ 81/50 = 1.62**.

The proof has two parts.

* Sections 1–3, by hand: the process is dominated by a finite Markov chain, a "window" of n sites that ends at the rightmost occupied site. If some function f on the
  2^(n−1) window states makes a certain drift G negative in **every** state, the process dies out.
* Sections 4–6, exact computation: for n = 100 and λ = 81/50 such an f is given explicitly in `cert100.json`, as a product of 99 pairs of integer matrices of size at most
  56. The program `verify.py` proves G < −1/1024 for all 2^99 states (about 6.3·10^29). The states cannot be enumerated. The program covers them with sets
  of states, and every covering step is an inequality between integer matrices.

No simulation and no extrapolation is used. Floating-point numbers only suggest auxiliary matrices, whose properties are then proved with integers.

## 1. Reduction to the right edge

*Graphical representation.* Take independent Poisson processes: recovery marks at each site (rate 1), and arrows y → y+1 and y → y−1 for each site y (rate λ each).
Almost surely all marks have different times, and for each t there are, on both sides of the origin, infinitely many nearest-neighbour pairs without an arrow between
them during [0,t]; so the state of any site at time t depends on finitely many marks. An *active path* from (y,0) to (z,t) goes upwards in time without meeting a
recovery mark of its current site, and may follow arrows. For A ⊂ ℤ let ξ_t^A be the set of all z such that there is an active path from (y,0) to (z,t) for some y ∈ A. Then
ξ^A is the contact process started from A. A ⊂ B implies ξ_t^A ⊂ ξ_t^B, and ξ_t^A is the union of the sets ξ_t^{y}, y ∈ A.

Let r_t = max ξ_t^{(−∞,0]} and l_t = min ξ_t^{[0,∞)}.

**Lemma 1.** P(ξ_t^{0} ≠ ∅) ≤ 2 P(r_t ≥ 0).

*Proof.* If ξ_t^{0} contains a site z, then l_t ≤ z ≤ r_t by monotonicity. If z ≥ 0 then r_t ≥ 0, and if z ≤ 0 then l_t ≤ 0. By reflection symmetry
P(l_t ≤ 0) = P(r_t ≥ 0). ∎

So it is enough to show P(r_t ≥ 0) → 0. Then the process started from one site dies out almost surely, and so does the process started from a finite set, being a
finite union of such processes.

## 2. The window process and the domination lemma

This comparison process is the one used by Ziezold and Grillenberger (1988) with up to 14 sites behind the edge.

Fix n ≥ 3. A state of the window process is (ρ, x) with ρ ∈ ℤ and x = (x_2,…,x_n) ∈ {0,1}^(n−1). *Window site* i (1 ≤ i ≤ n) is the lattice site ρ−i+1, so window site 1 is the
edge ρ. Put x_1 = 1. The state stands for the configuration

    Z(ρ,x) = { ρ−i+1 : 1 ≤ i ≤ n, x_i = 1 }  ∪  { y : y ≤ ρ−n },

that is, all sites beyond the window are regarded as occupied; correspondingly x_i := 1 for i > n. The process starts from ρ = 0, x = (1,…,1), so Z = (−∞,0]. It uses the
marks of the same graphical representation as follows.

* (a) Recovery marks at sites y ≤ ρ−n are ignored.
* (b) A recovery mark at an occupied window site i ≥ 2 makes it empty.
* (c) A recovery mark at the edge ρ removes the edge. The new edge is the next site of Z, at distance k(x) = min{ j ≥ 1 : x_{j+1} = 1 } ∈ {1,…,n}. So ρ → ρ−k(x) and
  x → rec x with (rec x)_i = x_{i+k}; the k sites that newly enter the window are occupied.
* (d) An arrow from a site of Z to an empty window site fills this site.
* (e) An arrow ρ → ρ+1 moves the edge to ρ+1: x → adv x with (adv x)_i = x_{i−1}. The former window site n is now beyond the window and is regarded as occupied.
* All other marks have no effect.

The marks that matter lie within distance n+1 of the edge, so the jump rates are bounded. (ρ_t, X_t) is a continuous-time Markov chain with the transitions

| transition | rate |
|---|---|
| (ρ, x) → (ρ+1, adv x), adv x = (1, x_2, …, x_{n−1}) | λ |
| (ρ, x) → (ρ−k, rec x), k = k(x), rec x = (x_{k+2}, …, x_n, 1, …, 1) with k ones | 1 |
| (ρ, x) → (ρ, x^i) for 2 ≤ i ≤ n with x_i = 1 | 1 |
| (ρ, x) → (ρ, x^i) for 2 ≤ i ≤ n with x_i = 0 | λ (x_{i−1} + x_{i+1}) |

where x^i is x with entry i flipped and x_1 = x_{n+1} = 1.

**Lemma 2 (domination).** Almost surely ξ_t^{(−∞,0]} ⊂ Z(ρ_t, X_t) for all t ≥ 0. In particular r_t ≤ ρ_t.

*Proof.* Two facts follow from the rules. (i) A site y leaves Z only at the time of a recovery mark at y. This is the case in (b) and (c); in (d) and (e) no site leaves Z; and
the shift of the window in (c) and (e) removes no site, since the sites beyond the new window were in Z already in case (c), and window site n is added to Z, if it was empty, in case (e).
(ii) If there is an arrow y → y′ at time s and y ∈ Z just before s, then y′ ∈ Z at time s: either y′ was in Z already, or y′ is an empty window site and (d) applies, or y′ = ρ+1 and (e)
applies. Now let z ∈ ξ_t^{(−∞,0]} and take an active path from (y,0) to (z,t) with y ≤ 0. At time 0, y ∈ Z. Between arrows the current site of the path stays in Z by (i), because the path
meets no recovery mark. At an arrow the new site is in Z by (ii). So z ∈ Z(ρ_t, X_t). ∎

## 3. Negative drift implies extinction

For f : {0,1}^(n−1) → ℝ let G be the generator of the window process applied to the function (ρ,x) ↦ ρ + f(x). It depends on x only:

    G(x) =  λ (1 + f(adv x) − f(x))  +  (f(rec x) − f(x) − k(x))
          + Σ_{2≤i≤n, x_i=1} (f(x^i) − f(x))  +  λ Σ_{2≤i≤n, x_i=0} (x_{i−1} + x_{i+1}) (f(x^i) − f(x)).          (1)

**Lemma 3.** If G(x) < 0 for all x ∈ {0,1}^(n−1), then the contact process with parameter λ dies out, and λ_c ≥ λ.

*Proof.* The set {0,1}^(n−1) is finite, so G ≤ −δ for some δ > 0. Let F = max|f|. The total jump rate is at most Λ = n + 2λn, and each jump changes ρ + f by at most J = n + 2F. Hence
M_t = ρ_t + f(X_t) − f(X_0) − ∫_0^t G(X_s) ds is a martingale with M_0 = 0 and E M_t² ≤ ΛJ²t. On the event {ρ_t ≥ 0} we have M_t ≥ δt − 2F. By Chebyshev's inequality, for t > 2F/δ,

    P(ρ_t ≥ 0) ≤ ΛJ²t / (δt − 2F)²  → 0   (t → ∞).

By Lemma 2, P(r_t ≥ 0) ≤ P(ρ_t ≥ 0) → 0, and Lemma 1 gives P(ξ_t^{0} ≠ ∅) → 0. ∎

(The program below proves the stronger statement G < −1/1024 for all states, so one can take δ = 1/1024.)

**What remains** is to exhibit n and f with G < 0 for λ = 81/50.

> **Proposition 4 (computer-assisted).** Let n = 100, λ = P/Q = 81/50 and f(x) = A_2(x_2) A_3(x_3) ⋯ A_n(x_n), where A_i(b) = a_i(b)/2^q and q and the integer matrices a_i(0), a_i(1) are those
> in `cert100.json`. Then G(x) < −1/1024 for all x ∈ {0,1}^(n−1).

## 4. The drift as a matrix product

A_i(b) is a matrix of size r_{i−1} × r_i with r_1 = r_n = 1, so f(x) is a number. Put D_i = A_i(1) − A_i(0) and p_i = A_2(x_2)⋯A_i(x_i) (a row vector, p_1 = 1).

*Empty state.* For x = 0 we have k = n, rec x = (1,…,1), adv x = (1,0,…,0), and G(0) is evaluated exactly from (1).

*States with k(x) = k ≤ n−1.* Here x_2 = … = x_k = 0, x_{k+1} = 1, and x_{k+2},…,x_n are free: 2^(n−1−k) states. Define row vectors for l ≥ 1, starting from s_1 = t_1 = 0,

    s_l = s_{l−1} A_l(x_l) − Q p_{l−1} D_l + P t_{l−1} A_l(1)          if x_l = 1,
    s_l = s_{l−1} A_l(x_l) + P (x_{l−1} + [l = n]) p_{l−1} D_l         if x_l = 0,
    t_l = 0  if x_l = 1,      t_l = p_{l−1} D_l  if x_l = 0,
    v_l = A_2(1) A_3(x_2) ⋯ A_{l+1}(x_l)   (l < n),      v_n = v_{n−1},
    w_l = A_2(x_{k+2}) ⋯ A_{l−k}(x_l)      (l ≥ k+2),    w_{k+1} = 1.

s_l collects Q times those terms of the two sums in (1) that are complete at site l. For x_i = 1 the term is f(x^i) − f(x) = −p_{i−1} D_i A_{i+1}(x_{i+1})⋯A_n(x_n). For x_i = 0 the part
λ x_{i−1}(f(x^i) − f(x)) is added at site i, and the part λ x_{i+1}(f(x^i) − f(x)) is carried by t_i and added at site i+1 if x_{i+1} = 1; for i = n the occupied neighbour outside the window
gives the summand [l = n]. Moreover v_n = f(adv x) and f(rec x) = w_n A_{n−k+1}(1) ⋯ A_n(1). Therefore

    Q·G(x) = P − Qk + s_n − (P+Q) p_n + P v_n + Q w_n A_{n−k+1}(1)⋯A_n(1).                                   (2)

The row vector u_l = (s_l, p_l, t_l, v_l, w_l) satisfies u_l = u_{l−1} B_l(x_{l−1}, x_l) with explicit matrices B_l(a,b), which depend on k, and (2) reads Q·G(x) = P − Qk + u_n e with the fixed column
vector e = (1, −(P+Q), 0, P, Q·A_{n−k+1}(1)⋯A_n(1)). In `verify.py` these are `Certificate.step`, `Certificate.start` and `Certificate.end`; the block t_l is stored only if x_l = 0, since it vanishes for x_l = 1. For a prefix (x_2,…,x_l), l ≥ k+1, and a completion y = (x_{l+1},…,x_n),

    Q·G(x) = P − Qk + u_l · R_l(x_l, y),      R_l(a, y) = B_{l+1}(a, x_{l+1}) B_{l+2}(x_{l+1}, x_{l+2}) ⋯ B_n(x_{n−1}, x_n) e.       (3)

## 5. Covering all completions

For a column vector c and a symmetric matrix S ⪰ 0 let E(c,S) = { c + v : v vᵀ ⪯ S }. The condition v vᵀ ⪯ S means (u·v)² ≤ u S uᵀ for every row vector u. Hence

    u · z ≤ u · c + (u S uᵀ)^{1/2}      for z ∈ E(c,S).                                                        (4)

**Lemma 5.** Let z′ ∈ E(c′,S′), let B be a matrix, c a vector, d = Bc′ − c and τ > 0. If

    T = S − (1 + 1/τ) B S′ Bᵀ − (1 + τ) d dᵀ ⪰ 0,                                                             (5)

then Bz′ ∈ E(c,S).

*Proof.* Write z′ = c′ + v′, so Bz′ − c = d + Bv′. For every u, (u·d + u·Bv′)² ≤ (1+τ)(u·d)² + (1+1/τ)(uB·v′)² ≤ (1+τ)(u·d)² + (1+1/τ) uBS′Bᵀuᵀ ≤ u S uᵀ. ∎

Fix k and a start site l_0. The *chain* consists of pairs (c_{l,a}, S_{l,a}) for l_0 ≤ l ≤ n, a ∈ {0,1}, with e ∈ E(c_{n,a}, S_{n,a}), such that (5) holds for (c′,S′) = (c_{l+1,b}, S_{l+1,b}),
(c,S) = (c_{l,a}, S_{l,a}) and B = B_{l+1}(a,b), for all l_0 ≤ l < n and all a, b ∈ {0,1}. By Lemma 5 and downward induction on l, R_l(a,y) ∈ E(c_{l,a}, S_{l,a}) for **every** completion y and every l ≥ l_0. By (3) and (4), if a prefix (x_2,…,x_l) of the class with l ≥ l_0 and a = x_l satisfies

    P − Qk + u_l · c_{l,a} + (u_l S_{l,a} u_lᵀ)^{1/2} < −Q/1024,                                                (6)

then G(x) < −1/1024 for every state x that begins with this prefix. The program starts with all 2^(l_0−k−1) prefixes of length l_0 (sites 2 to l_0). A prefix that does not satisfy (6) is replaced by its two extensions by one
site, which are tested with the sets of the next bond, and so on; at l = n the states are complete and Q·G is evaluated exactly. When no prefix is left, G < −1/1024 on the whole class k(x) = k.

## 6. Exact arithmetic

`verify.py` does the following for each k = 1,…,n−1. The classes and the empty state together have 1 + Σ_k 2^(n−1−k) = 2^(n−1) elements, that is, all states.

1. *Prefixes.* The vectors u_l are computed exactly (integers with a common power of 2). If at most 9 sites are free, all states of the class are enumerated and Q·G is evaluated exactly;
   steps 2–5 are then skipped.
2. *Proposal.* c, S and τ are proposed by a floating-point search and rounded to integer multiples of 2^−60, 2^−120 and 2^−20. Nothing is assumed about the quality of the proposal.
3. *Start of the chain.* c_{n,a} is e with the block Q·A_{n−k+1}(1)⋯A_n(1) rounded down to multiples of 2^−60. The rounding error v has entries in [0, 2^−60), and only in this block, so
   v vᵀ ⪯ |v|² I ⪯ m 2^−120 I on this block, where m is the dimension of the block; this diagonal matrix is S_{n,a}.
4. *Inclusions.* (5), multiplied by a positive integer that clears all denominators, says that a symmetric integer matrix T of size m is positive semidefinite. This is proved in four steps.
   (a) T′ = D T D with D = diag(2^{e_1},…,2^{e_m}), e_j ≥ 0 integers. D is invertible, so T ⪰ 0 is equivalent to T′ ⪰ 0.
   (b) T′ = 2^s T″ + R, where T″ is T′/2^s rounded down entry by entry. R is symmetric with entries in [0, 2^s), so |vᵀRv| ≤ 2^s (Σ|v_i|)² ≤ m 2^s |v|², and T′ ⪰ 0 follows from T″ − mI ⪰ 0.
   (c) H is a square integer matrix with det H ≠ 0 modulo the prime 2^61 − 1, so H is invertible, and T″ − mI ⪰ 0 is equivalent to X = H (T″ − mI) Hᵀ ⪰ 0. (D and H are chosen to make X well conditioned.)
   (d) For an integer matrix L, a rounded Cholesky factor of X, E = 2^j X − L Lᵀ is computed exactly, and it is checked that E is symmetric and E_ii g_i ≥ Σ_{j≠i} |E_ij| g_j for certain positive integers g_i.
   Then diag(g) E diag(g) is symmetric and diagonally dominant with nonnegative diagonal, so E ⪰ 0 and X ⪰ 0.
5. *Condition (6).* u = u_l is rounded down to multiples of 2^−80, u = ū + ε with 0 ≤ ε_j < 2^−80. Since |R_j| ≤ |c_j| + S_jj^{1/2} for R ∈ E(c,S), it is enough that
   P − Qk + ū·c + (ū S ūᵀ)^{1/2} + 2^−80 Σ_j (|c_j| + S_jj^{1/2}) < −Q/1024. This is checked by comparing the integers ū S ūᵀ and (−(P − Qk) − ū·c − rounding term − Q/1024)², after checking that the number in brackets is positive.

Result for `cert100.json` (complete output in `check_output.txt`):

    17440 exact matrix checks, largest upper bound for G: -0.000977, 3286 s
    VERIFIED: G(x) < -1/1024 for all 633825300114114700748351602688 states, hence lambda_c >= 81/50

The first line also reflects how the program works: a prefix is accepted as soon as its upper bound is below −1/1024 = −0.000977, so for the sparse classes the printed bounds are close to this threshold. They are not the maxima of G.

This proves Proposition 4, and with Lemma 3 the Theorem. ∎

## 7. Cross-checks (not part of the proof)

* `compare.py`: the matrix form (2) used by `verify.py` and the definition (1), evaluated term by term with separate code, agree as rational numbers at 198 states of `cert100.json`, taken from all classes.
* `spotcheck.py` evaluates (1) for `cert100.json` directly from the definition, in Python integers and without any code of `verify.py`, at 580 states of all classes and along greedy searches that flip single sites to increase G. All values are negative; the largest one is −0.024709, the smallest −0.034905.
* `brute.py` tabulates f for a small certificate (`cert20.json`, n = 20, λ = 3/2) and evaluates (1) for all 2^19 states. The maximum of G is −0.127385; `verify.py` gives the upper bound −0.127171.
* `controls.py` perturbs a certificate for n = 16 at random and compares `verify.py` with a complete enumeration of all states. In 40 cases with 600 classes (440 of them treated with sets), 406 classes contain a state with G ≥ 0 and none of these was accepted; the other 194 classes were all proved, and each reported upper bound was at least the true maximum.
* The value of λ at which the drift vanishes for n = 15 is 1.5388, in agreement with the published bound 1.539 for windows of this size.

## 8. How f was found (not part of the proof)

G(x) = α (constant) is the Poisson equation of the window chain, and α is the asymptotic speed of ρ_t. It was solved approximately by integrating ∂f/∂t = G − α in time, with f kept in the product form above by weighted
least-squares fits (`solver/evo5.cpp`). Result: α ≈ −0.0273 for n = 100 and λ = 1.62. Section 5 bounds the error of this solution uniformly over all states.

## 9. Relation to earlier results

* Ziezold and Grillenberger (1988) obtained λ_c ≥ 1.539 from the same window process with up to 14 sites behind the edge. Sudbury (2001) improved this to 1.5517.
* Physics Commons issue #5250 (posted on 22 December 2026, accepted on 23 December with the status AI-checked) gives λ_c ≥ 1.58 with 25 sites behind the edge, by an integer check of all 2^25 states, and that windows of that size cannot give 1.581 or more. It was posted
  while this work was in progress and was read after the method and the solution for n = 60 were in place; nothing from it is used here.
* Correia (preprint of 16 December 2026, not refereed, https://doi.org/10.5281/zenodo.25263476) proved lower bounds for the critical value of oriented percolation with a test function that is a matrix product, with chains of positive
  semidefinite matrices that control all completions of a prefix at once (windows of up to 60 sites, 2^60 states), and with an adaptive prefix tree. That preprint was read at the beginning of this work. The representation of f and the way in which the
  states are covered here (Sections 4 and 5) follow the idea of that preprint. None of its programs or data were used.
* What is done here: the contact process in continuous time; the quantity that is certified is the additive drift of the edge (Lemma 3 with the window chain of Ziezold and Grillenberger) instead of an operator inequality T v ≤ ρ v
  with v > 0; the decomposition by the distance k(x) with the shifted functions f(adv x) and f(rec x); sets with explicit centres (Lemma 5); the solver and all programs.
* The materials also contain `cert60.json` (n = 60, λ = 8/5, matrices of size at most 44). It proves λ_c ≥ 1.60 in the same way and is checked in a few minutes; its output is in `check_output.txt`.
* The method cannot pass λ_c. Numerical estimates give λ_c ≈ 1.6489.
