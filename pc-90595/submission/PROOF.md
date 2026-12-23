# Proof: the critical probability of oriented bond percolation on ℤ² satisfies p_c ≥ 0.643

Problem PC-90595, extinction side.

## 0. Statement

**Model.** Sites are (y, t) with y + t even, t ≥ 0. Each site has two outgoing bonds, to (y − 1, t + 1) and (y + 1, t + 1). Each bond is open independently with probability p. p_c is the infimum of all p for which the
origin is connected to infinitely many sites by open oriented paths with positive probability. This probability is nondecreasing in p, so if it is 0 at some p, then p_c ≥ p.

> **Theorem.** For p = 643/1000 the origin is almost surely connected to finitely many sites only. Hence **p_c ≥ 643/1000 = 0.643**.

The proof has two parts.

* Sections 1–3, by hand: the process is dominated by a finite Markov chain, a "window" of n sites that ends at the rightmost occupied site. If two functions f and g satisfy two families of strict inequalities, (a) and (b) below,
  then the edge has negative drift in every window state and the process dies out.
* Sections 4–6, exact computation: for n = 120 and p = 643/1000 such functions are given explicitly in `cert120.json.gz`, as products of integer matrices (of size at most 48 for f and 96 for g). The program `verify.py` proves the inequalities for all
  2^121 words and all 2^119 windows (about 2.7·10^36 words and 6.6·10^35 windows). These cannot be enumerated. The program covers them with sets, and every covering step is an inequality between integer matrices.

No simulation and no extrapolation is used. Floating-point numbers only suggest auxiliary matrices, whose properties are then proved with integers.

## 1. Reduction to the right edge

For a set A of even integers let ξ_t^A be the set of all y with y + t even such that an open oriented path leads from (y′, 0) to (y, t) for some y′ ∈ A. A ⊂ B implies ξ_t^A ⊂ ξ_t^B, and ξ_t^A is the union of the sets ξ_t^{y′}, y′ ∈ A.
Each row contains finitely many sites that can be reached from the origin, so the origin is connected to infinitely many sites if and only if ξ_t^{0} ≠ ∅ for all t.

Let r_t = max ξ_t^{(−∞,0]} and l_t = min ξ_t^{[0,∞)}, where the half-lines consist of even integers. Both sets are almost surely nonempty, and r_t ≤ t, l_t ≥ −t.

**Lemma 1.** P(ξ_t^{0} ≠ ∅) ≤ 2 P(r_t ≥ 0).

*Proof.* If ξ_t^{0} contains a site y, then l_t ≤ y ≤ r_t by monotonicity. If y ≥ 0 then r_t ≥ 0, and if y ≤ 0 then l_t ≤ 0. By reflection symmetry P(l_t ≤ 0) = P(r_t ≥ 0). ∎

So it is enough to show P(r_t ≥ 0) → 0 as t → ∞.

## 2. The window process and the domination lemma

The comparison process is that of Belitsky and Ritchie (2006), who used up to 9 sites behind the edge, with one simplification: here every site that enters the window from beyond is counted as occupied, while in their chain such a site is occupied with probability p(2 − p).
This makes the comparison process slightly larger and the formulas simpler. The proofs below are self-contained.

Fix n ≥ 3. A state of the window process at time t is (ρ, x) with ρ + t even and x = (x_2,…,x_n) ∈ {0,1}^(n−1). *Window site* i ≥ 1 is the site ρ − 2(i − 1) of row t. Put x_1 = 1 (the edge ρ is occupied), x_0 = 0 (the site ρ + 2 is empty) and
x_i = 1 for i > n (all sites beyond the window are regarded as occupied). The state stands for the configuration

    Z(ρ,x) = { ρ − 2(i − 1) : i ≥ 1, x_i = 1 }.

The process starts from ρ = 0, x = (1,…,1), so Z = (−∞,0]. It uses the bonds of the percolation model as follows. For 0 ≤ m ≤ n the site ρ + 1 − 2m of row t + 1 has two incoming bonds; they start from the window sites m and m + 1 (for m = 0
the first of them is the empty site ρ + 2). Put

    z_m = 1  if one of these two bonds is open and starts from a site of Z(ρ,x),     z_m = 0  otherwise     (0 ≤ m ≤ n),
    z_m = 1  for m > n.

Let j = j(z) = min{ m ≥ 0 : z_m = 1 } ∈ {0,…,n+1}. The new state is

    ρ′ = ρ + 1 − 2j,      x′_i = z_{j+i−1}   (2 ≤ i ≤ n),                                                      (1)

so that Z(ρ′,x′) = { ρ + 1 − 2m : m ≥ 0, z_m = 1 }; note that x′_i = 1 for i > n, as it should be.

Different sites of row t + 1 have different incoming bonds. Given the state at time t, which is a function of the bonds of earlier rows, the variables z_0,…,z_n are therefore independent, and

    P(z_m = 1 | x) = h(x_m + x_{m+1}),     h(0) = 0,  h(1) = p,  h(2) = 1 − (1 − p)² = p(2 − p).               (2)

(ρ_t, X_t) is a Markov chain, and the law of (ρ_{t+1} − ρ_t, X_{t+1}) depends on X_t only.

**Lemma 2 (domination).** ξ_t^{(−∞,0]} ⊂ Z(ρ_t, X_t) for all t ≥ 0. In particular r_t ≤ ρ_t.

*Proof.* This holds for t = 0. Suppose it holds for t, and let y ∈ ξ_{t+1}^{(−∞,0]}. Then there is an open bond from some y′ ∈ ξ_t^{(−∞,0]} ⊂ Z(ρ_t, X_t) to y. Since y′ ≤ ρ_t, y ≤ ρ_t + 1, so y = ρ_t + 1 − 2m with m ≥ 0. If m ≤ n, then z_m = 1
by definition. If m > n, then z_m = 1 as well. So y ∈ Z(ρ_{t+1}, X_{t+1}). ∎

## 3. Negative drift implies extinction

For f : {0,1}^(n−1) → ℝ let

    Df(x) = E[ 1 − 2j(z) + f(x′) | x ] − f(x),                                                                 (3)

where z has the law (2) and x′ is given by (1).

**Lemma 3.** If Df(x) < 0 for all x ∈ {0,1}^(n−1), then the origin is almost surely connected to finitely many sites only, and p_c ≥ p.

*Proof.* The set of windows is finite, so Df ≤ −δ for some δ > 0. Let F = max|f|. The process M_t = ρ_t + f(X_t) − f(X_0) − Σ_{s<t} Df(X_s) is a martingale with M_0 = 0. Its increments are bounded by J = 2(2n + 1 + 2F), so E M_t² ≤ J²t. On the event
{ρ_t ≥ 0} we have M_t ≥ δt − 2F. By Chebyshev's inequality, P(ρ_t ≥ 0) ≤ J²t/(δt − 2F)² → 0. By Lemma 2, P(r_t ≥ 0) ≤ P(ρ_t ≥ 0) → 0, and Lemma 1 gives P(ξ_t^{0} ≠ ∅) → 0. ∎

The step from x to x′ consists of a random part (x → z) and a deterministic part (z → x′). The two parts are treated separately.

**Lemma 4.** Let f : {0,1}^(n−1) → ℝ, g : {0,1}^(n+1) → ℝ, c ∈ ℝ and ε > 0 satisfy

    (a)   1 − 2j(z) + f(z_{j+1},…,z_{j+n−1}) < g(z) + c − ε      for all z = (z_0,…,z_n) ∈ {0,1}^(n+1)   (z_m = 1 for m > n),
    (b)   E[ g(z) | x ] < f(x) − c − ε                            for all x ∈ {0,1}^(n−1).

Then Df(x) < −2ε for all x.

*Proof.* Take the expectation of (a) under the law (2) and add (b). ∎

> **Proposition 5 (computer-assisted).** Let n = 120, p = P/Q = 643/1000, ε = 2^−14, f(x) = A_2(x_2) ⋯ A_n(x_n) and g(z) = B_0(z_0) ⋯ B_n(z_n), where A_i(b) = a_i(b)/2^q, B_m(b) = b_m(b)/2^q, and q, the integer matrices a_i(b), b_m(b) and the integer
> 2^32·c are those in `cert120.json.gz`. Then (a) and (b) hold.

With Lemmas 3 and 4 this proves the Theorem.

## 4. The inequalities as matrix products

A_i(b) has size r_{i−1} × r_i with r_1 = r_n = 1, and B_m(b) has size s_{m−1} × s_m with s_{−1} = s_n = 1, so f(x) and g(z) are numbers.

*Inequality (a).* For z = 0 we have j = n + 1 and x′ = (1,…,1); this word is checked by one exact evaluation. The other words are z = (0,…,0,1,z_{j+1},…,z_n) with first occupied index j ∈ {0,…,n}; there are 2^(n−j) of them for each j, and 1 + Σ_j 2^(n−j) = 2^(n+1)
is the number of all words. For fixed j let, for j ≤ m ≤ n,

    u_m = ( A_2(z_{j+1}) A_3(z_{j+2}) ⋯ A_{m−j+1}(z_m) ,  B_0(z_0) B_1(z_1) ⋯ B_m(z_m) ),      e = ( A_{n−j+2}(1) ⋯ A_n(1) , −1 )ᵀ.

The first block of u_j is 1, and u_m = u_{m−1} diag( A_{m−j+1}(z_m), B_m(z_m) ). For j = 0 the site z_n is not part of the new window; there A_{n+1} is replaced by the number 1. Then

    1 − 2j + f(z_{j+1},…,z_{j+n−1}) − g(z) − c  =  1 − 2j − c + u_n · e.

*Inequality (b).* By independence,

    E[ g(z) | x ] = G_0(0,1) G_1(1,x_2) G_2(x_2,x_3) ⋯ G_{n−1}(x_{n−1},x_n) G_n(x_n,1),     G_m(a,b) = (1 − h(a+b)) B_m(0) + h(a+b) B_m(1).

Let, for 1 ≤ l ≤ n, u_l = ( G_0(0,1) G_1(1,x_2) ⋯ G_{l−1}(x_{l−1},x_l) , A_2(x_2) ⋯ A_l(x_l) ) and e_a = ( G_n(a,1) , −1 )ᵀ. Then u_l = u_{l−1} diag( G_{l−1}(x_{l−1},x_l), A_l(x_l) ) and

    E[ g(z) | x ] − f(x) + c  =  c + u_n · e_{x_n}.

*Common form.* In both cases the difference of the two sides (without ε) is

    Δ = κ + u_l · R_l(a, y),                                                                                    (4)

where κ is a number, u_l depends on a prefix that ends at site l, a is the value of site l (needed in (b) only), y is the rest of the word, and R_l(a,y) = M_{l+1}(a,y_1) M_{l+2}(y_1,y_2) ⋯ e is a product of the block matrices above. Proposition 5 says Δ < −ε for all words.

## 5. Covering all completions

For a column vector c and a symmetric matrix S ⪰ 0 let E(c,S) = { c + v : v vᵀ ⪯ S }. The condition v vᵀ ⪯ S means (u·v)² ≤ u S uᵀ for every row vector u. Hence

    u · w ≤ u · c + (u S uᵀ)^{1/2}      for w ∈ E(c,S).                                                         (5)

**Lemma 6.** Let w′ ∈ E(c′,S′), let M be a matrix, c a vector, d = Mc′ − c and τ > 0. If

    T = S − (1 + 1/τ) M S′ Mᵀ − (1 + τ) d dᵀ ⪰ 0,                                                               (6)

then Mw′ ∈ E(c,S).

*Proof.* Write w′ = c′ + v′, so Mw′ − c = d + Mv′. For every u, (u·d + u·Mv′)² ≤ (1+τ)(u·d)² + (1+1/τ)(uM·v′)² ≤ (1+τ)(u·d)² + (1+1/τ) uMS′Mᵀuᵀ ≤ u S uᵀ. ∎

Fix one of the inequalities ((b), or (a) for a fixed j) and a start site l_0. The *chain* consists of pairs (c_{l,a}, S_{l,a}) for l_0 ≤ l ≤ n and all values a, with e_a ∈ E(c_{n,a}, S_{n,a}), such that (6) holds for (c′,S′) = (c_{l+1,b}, S_{l+1,b}), (c,S) = (c_{l,a}, S_{l,a}) and
M = M_{l+1}(a,b), for all l_0 ≤ l < n and all a, b. (In (a) the matrices do not depend on a, and there is one pair for each l.) By Lemma 6 and downward induction on l, R_l(a,y) ∈ E(c_{l,a}, S_{l,a}) for **every** completion y and every l ≥ l_0. By (4) and (5), if a prefix that ends at site l ≥ l_0 with
the value a satisfies

    κ + u_l · c_{l,a} + (u_l S_{l,a} u_lᵀ)^{1/2} < −ε,                                                          (7)

then Δ < −ε for every word that begins with this prefix. The program starts with all prefixes that end at site l_0. A prefix that does not satisfy (7) is replaced by its two extensions by one site, which are tested with the sets of the next site, and so on. From time to time, when many prefixes are left or
after some further sites, a new chain is built from site n down to the current site; its sets are adapted to the prefixes that are left, and only these are tested with it. Every chain satisfies (6) at all its sites, so each test is valid. At l = n the words are complete and Δ is evaluated exactly. When no prefix
is left, Δ < −ε for all words.

## 6. Exact arithmetic

`verify.py` treats the word z = 0 of (a), the inequality (b), and (a) for j = 0,…,n.

1. *Prefixes.* The vectors u_l are computed exactly (integers with a common denominator). If at most 9 sites are free, all remaining words are enumerated and Δ is evaluated exactly.
2. *Proposal.* c, S and τ are proposed by a floating-point search and rounded to integer multiples of 2^−64, 2^−128 and 2^−20. Nothing is assumed about the quality of the proposal.
3. *Start of the chain.* c_{n,a} is e_a rounded down to multiples of 2^−64. The rounding error v has entries in [0, 2^−64), so v vᵀ ⪯ |v|² I ⪯ m 2^−128 I, where m is the dimension; this matrix is S_{n,a}.
4. *Inclusions.* (6), multiplied by a positive integer that clears all denominators, says that a symmetric integer matrix T of size m is positive semidefinite. This is proved in four steps.
   (a) T′ = D T D with D = diag(2^{e_1},…,2^{e_m}), e_i ≥ 0 integers. D is invertible, so T ⪰ 0 is equivalent to T′ ⪰ 0.
   (b) T′ = 2^s T″ + R, where T″ is T′/2^s rounded down entry by entry. R is symmetric with entries in [0, 2^s), so |vᵀRv| ≤ 2^s (Σ|v_i|)² ≤ m 2^s |v|², and T′ ⪰ 0 follows from T″ − mI ⪰ 0.
   (c) H is a square integer matrix with det H ≠ 0 modulo the prime 2^61 − 1, so H is invertible, and T″ − mI ⪰ 0 is equivalent to X = H (T″ − mI) Hᵀ ⪰ 0. (D and H are chosen to make X well conditioned.)
   (d) For an integer matrix L, a rounded Cholesky factor of X, E = 2^k X − L Lᵀ is computed exactly, and it is checked that E is symmetric and E_ii g_i ≥ Σ_{i′≠i} |E_ii′| g_i′ for certain positive integers g_i.
   Then diag(g) E diag(g) is symmetric and diagonally dominant with nonnegative diagonal, so E ⪰ 0 and X ⪰ 0.
5. *Condition (7).* u = u_l is rounded down to multiples of 2^−84, u = ū + η with 0 ≤ η_i < 2^−84. Since |w_i| ≤ |c_i| + S_ii^{1/2} for w ∈ E(c,S), it is enough that κ + ū·c + (ū S ūᵀ)^{1/2} + 2^−84 Σ_i (|c_i| + S_ii^{1/2}) < −ε.
   This is checked by comparing the integers ū S ūᵀ and (−κ − ū·c − rounding term − ε)², after checking that the number in brackets is positive.

Result for `cert120.json.gz` (complete output in `check_output.txt`):

    19892 exact matrix checks; largest upper bounds: (a) -0.000062, (b) -0.000063; 1405 s
    VERIFIED: the edge has drift < -1/8192 in all 2^119 windows, hence p_c >= 643/1000

A prefix is accepted as soon as its upper bound is below −ε = −2^−14 ≈ −0.000061, so the printed bounds are close to this threshold where many prefixes were needed. They are not the maxima of the two inequalities.

This proves Proposition 5, and with Lemmas 3 and 4 the Theorem. ∎

## 7. Cross-checks (not part of the proof)

* `compare.py`: the matrix form of the two inequalities used by `verify.py` (Section 4) and their definition, evaluated term by term with separate code, agree as rational numbers at 122 words of (a), taken from all classes j, and at 30 windows of (b).
* `spotcheck.py` evaluates the drift Df(x) for the function f of `cert120.json.gz` directly from its definition (3), in Python integers, without g and without any code of `verify.py`, at 161 windows, among them the end points of greedy searches that flip single sites to increase Df. All values lie between
  −0.006662 and −0.006288; the theorem needs only Df < 0, and Proposition 5 gives Df < −2^−13 ≈ −0.000122.
* `brute.py` evaluates both inequalities for all words and all windows of a small certificate (`cert12.json`, n = 12, p = 0.63). The largest values are −0.0185812 for (a) and −0.0137000 for (b); `verify.py` gives the upper bounds −0.018581 and −0.013700.
* `controls.py` perturbs this small certificate at random and compares `verify.py` with a complete enumeration. In 24 cases with 360 inequalities (120 of them treated with sets), 166 are violated by at least one word and none of these was accepted; the other 194 were all proved, and each reported upper bound was at least the true maximum.

## 8. How f and g were found (not part of the proof)

Df(x) = α (constant) is the Poisson equation of the window chain, and α is the asymptotic speed of ρ_t. It was solved approximately by the iteration f → E[1 − 2j + f(x′) | ·] − const with f and g kept in the product form above by weighted least-squares fits (`solver/op3.cpp`). The weight matters: with a product measure
as weight the errors at sparse words are large or the iteration diverges. The weight used here is a hidden Markov measure whose sites are drawn with one of two densities, 0.5 and 0.05, that alternate along the word; then all words made of dense and sparse stretches count. For n = 120 and p = 0.643, α ≈ −0.00657. The inequalities of
Section 3 bound the error of this solution uniformly over all states.

## 9. Relation to earlier results

* Belitsky and Ritchie (2006, https://arxiv.org/abs/math/0412348) dominate the edge process by a decreasing sequence of random walks "in a strip"; the i-th one keeps i sites behind the edge and regards all sites beyond as occupied. They prove that the resulting lower bounds converge to p_c, and i = 0,…,9 gave
  p_c ≥ 0.63328. The chain of Section 2 is a slightly weaker version of theirs; with 9 sites behind the edge its drift vanishes at p = 0.63314.
* Couronné (2025, https://arxiv.org/abs/2308.11259) obtained p_c ≥ 0.636893 by domination with multitype Galton–Watson trees.
* Correia (preprint of 16 December 2026, not refereed, https://doi.org/10.5281/zenodo.25263476) states p_c ≥ 0.64124381. That proof uses a different finite-window operator (following Couronné's valid paths) and a spectral condition T v ≤ ρ v, with v given as a matrix product on 2^60
  states, chains of positive semidefinite matrices that control all completions of a prefix at once, and an adaptive prefix tree. The representation of f and g and the way in which the words are covered here (Sections 4 and 5) follow the idea of that preprint, which was read before this work. None of its
  programs or data were used, and its result is not used.
* What is done here: the certified quantity is the additive drift of the edge in the chain of Belitsky and Ritchie, split into a random and a deterministic step (Lemma 4), the sets have explicit centres (Lemma 6), and the solver and the programs are new. The same scheme was used for the contact
  process on ℤ (problem PC-90615, folder `pc-90615` of this repository).
* The method cannot pass p_c. The numerical value quoted in the problem is p_c ≈ 0.644700185(5).
