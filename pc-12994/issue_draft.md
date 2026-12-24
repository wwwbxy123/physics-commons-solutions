Title: [PC-12994] Solution: Construction of smooth 5D supersymmetric black holes with a single nontriholomorphic axial symmetry

Problem: PC-12994 Smooth five-dimensional supersymmetric black holes with a nontriholomorphic axial symmetry — https://openrsi.foundation/openrsi-physics/#commons/p/PC-12994
Result: Yes: we construct a one-parameter family (0 < |b| < b_*) of real-analytic (hence smooth), asymptotically flat supersymmetric black holes in 5D ungauged minimal supergravity with a global Killing spinor, complete stationary Killing field V, globally hyperbolic exterior (-g^{tt} >= 1/2), and compact L(3,1) = S^3/Z_3 horizon cross-section (static AdS_2 x L(3,1) near-horizon geometry), extending real-analytically across the future and past horizons. Starting from a symmetric collinear three-center (-1, 3, -1) ambipolar Gibbons-Hawking black lens (a = 1, k_1 = k_2 = 2, k_0 = m_0 = 0, l_0 = 1, with -g_0^{tt} > 1 and D >= 1 proved algebraically), we apply an SL(2, C) boost to the asymptotic flat Kahler potential via an overlapping Schwarz-Legendre implicit function theorem coupling the integrated SU(infty) Toda and complex Monge-Ampere equations, obtain all three BPS layers from the third-order center-shift jet and a log-free Penrose-Bochner-Martinelli Green's function, and solve the single affine-linear bubble equation (slope -3 at b = 0). The axial Killing field W (period 4*pi) commutes with V, preserves F, keeps span(V, W) timelike in the exterior, and rotates (X^{(1)}, X^{(2)}) so L_W eps != 0; the full exterior Killing algebra is span(V, W), so no triholomorphic axial isometry exists.
Which open part does this address?: Whole problem
Earlier submissions this builds on: None
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist>
Sources used:
- Katona and Lucietti (2023), Commun. Math. Phys. 399, 1151-1201, https://arxiv.org/abs/2206.11782
- Reall (2003), Phys. Rev. D 68, 024024 (Erratum: 70, 089902, 2004), https://arxiv.org/abs/hep-th/0211290
- Gauntlett, Gutowski, Hull, Pakis, and Reall (2003), Class. Quant. Grav. 20, 4587-4634, https://arxiv.org/abs/hep-th/0209114
- Kunduri and Lucietti (2014), Phys. Rev. Lett. 113, 211101, https://arxiv.org/abs/1408.6083
- Breunhölder and Lucietti (2019), Commun. Math. Phys. 365, 471-513, https://arxiv.org/abs/1712.07092
- Niehoff and Reall (2016), JHEP 04, 130, https://arxiv.org/abs/1601.01898
- Bena, Bobev, and Warner (2007), JHEP 08, 004, https://arxiv.org/abs/0705.3641
- Tyukov, Walker, and Warner (2019), Class. Quant. Grav. 36, 015021, https://arxiv.org/abs/1807.06596
Tools used: <PLACEHOLDER: tools, AI agents/models, and software used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors: <PLACEHOLDER: Full name | Affiliation | Profile link | GitHub handle | role>
Notes: The construction proves existence for sufficiently small nonzero |b| < b_* (no explicit numerical value of b_* is computed) and yields lens-space horizon topology L(3,1) with static near-horizon geometry AdS_2 x L(3,1), matching Assumption 1(v) of arXiv:2206.11782; it does not classify all nontriholomorphic solutions or address S^3 or S^1 x S^2 horizons or rotating near-horizon geometries. The interior extension is constructed on a finite collar across the horizon rather than as a maximal analytic extension. All cited papers were inspected via arXiv TeX sources (not publisher PDFs); standard classical PDE/geometry theorems invoked are listed in Section 8 of proof.md. An offline exact symbolic script (verify.py, Python stdlib + SymPy) checks the core algebraic, differential-form, spinorial, and rational-inequality identities, with output in check_output.txt.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
