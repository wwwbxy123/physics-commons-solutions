# [PC-12989] Solution: Exterior-REC no-go, sharp spin-2 tower bounds, and worldsheet CFT dichotomy

Problem: PC-12989 A spin-2 mass gap in asymptotically Minkowski string vacua -- https://openrsi.foundation/openrsi-physics/#commons/p/PC-12989

Result: On warped Minkowski backgrounds R^(1,d-1) x_w X_n (d >= 3, n >= 1) with infinite warped volume obeying the Reduced Energy Condition outside an arbitrary compact core (allowing O-planes, singularities, and compactly supported induced Einstein-Hilbert terms), physical-metric completeness and e^A = o(r_hat) imply optical completeness and zero spin-2 gap m_g = 0 for every nonnegative extension (generally sigma_ess meets [0, C_(d,n)^2 lambda_*^2] for every self-adjoint extension, with C_(d,n) = d+n-2 for n >= 2, (d-1)/2 for n = 1; in 10D string frame with A_s bounded above, m_g > 0 requires exponentially decaying g_s). Even when m_g > 0, we prove sharp no-isolation bounds m_k <= (k+1) m_0 (so m_1 <= 2 m_0) for cohomogeneity-1 / factorized-density Minkowski vacua with interior positive-tension branes, and m_1/m_0 <= sqrt((k+2)/(k-2)) for arbitrary non-symmetric nonnegative Radon measures on open D in R^k (k >= 3; sqrt(2) at k = 6). For factorized Type II worldsheet CFTs R^(1,3) x C_int, a normalizable vacuum gives m_g = 0 while a gapped C_int obeys M^2 >= (4/alpha') min(max(h_0, hbar_0), 1); on the supersymmetric SL(2,R)_k/U(1) cigar / double-scaled LST background (k >= 2), m_g^2 = 1/(k alpha') > 0 has no discrete spin-2 states below the continuum (all discrete NS states satisfy h_cigar >= 1/(2k)), though M_(Pl,4) = infinity and the bulk is asymptotically linear dilaton.

Which open part does this address?: The infinite warped-volume extension of spin-2 localization from AdS to asymptotically Minkowski backgrounds in two-derivative supergravity and factorized perturbative Type II worldsheet CFTs. General nonperturbative vacua, non-compactly supported higher-derivative corrections, non-compact O-planes, generic non-symmetric non-conformally-flat optically incomplete backgrounds, and non-factorized worldsheet CFTs remain open.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- Antoniadis, Minasian, Vanhove, Nucl. Phys. B 648 (2003) 69 -- https://arxiv.org/abs/hep-th/0209030
- Bachas, Estes, JHEP 06 (2011) 005 -- https://arxiv.org/abs/1103.2800
- Bachas, Lavdas, JHEP 11 (2018) 003 -- https://arxiv.org/abs/1807.00591
- De Luca, De Ponti, Mondino, Tomasiello, JHEP 12 (2021) 217 -- https://arxiv.org/abs/2109.11560
- De Luca, De Ponti, Mondino, Tomasiello, JHEP 09 (2023) 127 -- https://arxiv.org/abs/2306.05456
- De Luca, De Ponti, Mondino, Tomasiello (2025) -- https://arxiv.org/abs/2507.23671
- De Luca, Tomasiello, JHEP 12 (2021) 086 -- https://arxiv.org/abs/2104.12773
- Dvali, Gabadadze, Porrati, Phys. Lett. B 485 (2000) 208 -- https://arxiv.org/abs/hep-th/0005016
- Engelbrecht, Jones, Paranjape, JHEP 10 (2022) 130 -- https://arxiv.org/abs/2205.12982
- Giveon, Kutasov, JHEP 10 (1999) 034 -- https://arxiv.org/abs/hep-th/9909110
- Gregory, Rubakov, Sibiryakov, Phys. Rev. Lett. 84 (2000) 5928 -- https://arxiv.org/abs/hep-th/0002072
- Israel, Kounnas, Pakman, Troost, JHEP 06 (2004) 033 -- https://arxiv.org/abs/hep-th/0403237
- Klaewer, Lust, Palti, Fortsch. Phys. 67 (2019) 1800102 -- https://arxiv.org/abs/1811.07908
- Maldacena, Nunez, Int. J. Mod. Phys. A 16 (2001) 822 -- https://arxiv.org/abs/hep-th/0007018
- Witten, Adv. Theor. Math. Phys. 2 (1998) 505 -- https://arxiv.org/abs/hep-th/9803131
- Wylie, Yeroshkin (2016) -- https://arxiv.org/abs/1602.08000

Tools used: <PLACEHOLDER: specify by hand, AI agents and models used, and software (Python, SymPy, python-flint, NumPy, SciPy)>

AI trajectory: <PLACEHOLDER: link or relative path to redacted trajectory>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Optional profile link | Optional GitHub handle | solver>

Notes: Classified as partial result because the four theorems cover two-derivative warped supergravity (exterior REC, cohomogeneity-1 / factorized density, and conformal transverse R^k with k >= 3) and factorized critical Type II worldsheet CFTs, rather than all nonperturbative string vacua. All symbolic identities, exact rational bounds, brane exponents, SL(2,R)_k/U(1) character minima, and certified python-flint real-ball enclosures (including the AdS_7 soliton x S^4 gap enclosure 4.2291 < m_0 < 4.7648, m_1 < 9.5295) are verified offline by the standalone script verify.py (247 checks, 0 failures) with zero assert statements and byte-identical output across isolated replays (see check_output.txt). In Theorem 4(c), the regularization-dependent residual term of arXiv:hep-th/0403237v2 Eq. (3.37) is noted explicitly (every NS term starts at q^1 or higher via Eqs. (3.2) and (3.20), so h_cigar >= 1 + 1/(4k) > 1/(4k)).

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
