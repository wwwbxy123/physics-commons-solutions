Title: [PC-2866] Solution: No wandering Fatou components for slowly recurrent multicritical fibers (partial result)

Problem: PC-2866 Wandering Fatou components over an attracting base point of a regular polynomial skew product — https://openrsi.foundation/openrsi-physics/#commons/p/PC-2866
Result: For a regular polynomial skew product F(z,w) = (p(z), q(z,w)) of degree d >= 2 on CP^2 with p(0) = 0, 0 < |p'(0)| < 1, f_0(w) = q(0,w), Crit'(f_0) = Crit(f_0) cap J(f_0), and K = #Crit'(f_0), we prove (Theorem A) that every Fatou component (in C^2 or CP^2) meeting {p^n(z) -> 0} x C eventually maps into a periodic bulging Fatou component of f_0 (hence does not wander) whenever K = 0 or every c in Crit'(f_0) satisfies liminf_{n->inf} (1/n) log dist(f_0^n(c), Crit'(f_0)) > -alpha_0, where alpha_0 = log(1/|p'(0)|) / (256 L K d A_* M_* (M_* + 2) B_max) is explicit (L | (d-1)! a Puiseux splitting order of d_w q at z = 0, M_* = d^K, and A_* = B_max = 1 when no critical point in J(f_0) maps to another; e.g., alpha_0 = log(1/|p'(0)|)/11520 for d = 3, K = 1, L = 1). No smallness of |p'(0)|, hyperbolicity, exclusion of parabolic/Siegel/Cremer cycles, critical-curve transversality, or first-order non-degeneracy is assumed. Corollary B covers all 0 < |p'(0)| < 1 for Crit'(f_0) empty, subexponential slow recurrence, geometrically finite fibers, Crit'(f_0) disjoint from all omega(c) (c in Crit'(f_0)), all WR fibers (without TCE), and all fibers with finite critical-value Lyapunov limits (without positivity or absence of parabolic cycles).
Which open part does this address?: The multicritical attracting-base regime (for all 0 < |p'(0)| < 1) under the explicit slow-recurrence condition SR(alpha_0) (or K = 0), including parabolic/Siegel/Cremer cycles, non-transverse or singular critical curves, critical-to-critical hits, and vanishing first-order contact (arbitrary finite or infinite contact order). It strictly extends the no-wandering conclusions of Peters–Smit (2018) and Ji (2023) for regular skew products, and settles the SR(alpha_0) subcase of the catalog entry point. The general fast-recurrent multicritical case (liminf <= -alpha_0) remains open.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public repository or gist URL>
Sources used:
- Z. Ji and W. Shen (2026), Comment. Math. Helv. 101(2), 265–304: https://doi.org/10.4171/CMH/606 | https://ems.press/content/serial-article-files/52483 | https://arxiv.org/abs/2209.01715
- Z. Ji (2020), J. Geom. Anal. 30(1), 124–152: https://doi.org/10.1007/s12220-018-00127-6 | https://arxiv.org/abs/1802.05972
- Z. Ji (2023), IMRN 2023(10), 8755–8799: https://doi.org/10.1093/imrn/rnac004 | https://arxiv.org/abs/1909.06084
- H. Peters and I. M. Smit (2018), J. Geom. Anal. 28(1), 84–110: https://doi.org/10.1007/s12220-017-9811-6 | https://arxiv.org/abs/1508.06605
- H. Peters and L. R. Vivas (2016), Math. Z. 283(1–2), 349–366: https://doi.org/10.1007/s00209-015-1600-y | https://arxiv.org/abs/1405.1340
- G. Levin, F. Przytycki, and W. Shen (2016), Invent. Math. 205(2), 363–382: https://doi.org/10.1007/s00222-015-0637-1 | https://arxiv.org/abs/1304.6178
- M. Astorg, X. Buff, R. Dujardin, H. Peters, and J. Raissy (2016), Ann. of Math. (2) 184(1), 263–313: https://doi.org/10.4007/annals.2016.184.1.2 | https://arxiv.org/abs/1411.1188
- J. Milnor (1990), Dynamics in One Complex Variable: Introductory Lectures: https://arxiv.org/abs/math/9201272
- D. Sullivan (1985), Ann. of Math. (2) 122, 401–418: https://doi.org/10.2307/1971308
- R. Dujardin (2023), ICM 2022, Vol. 5, 3460–3482: https://doi.org/10.4171/ICM2022/60 | https://arxiv.org/abs/2109.04185
Tools used: <PLACEHOLDER: tools, AI agents, and models used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: The proof in proof.md is purely analytic and does not rely on computer-assisted steps; verify.py (Python 3 stdlib fractions.Fraction and int only, no floating-point arithmetic, 2,676 checks in check_output.txt) checks parameter inequalities, explicit constants, telescoping identities, the one-iterate index shift noted in Ji–Shen (2026) eq. (6.2) (Remark 5.2), and four explicit parabolic skew-product families (Section 7). Exact source-access disclosures (including which items were checked via arXiv TeX/PDF, abstract, or Crossref metadata) are in proof.md Section 9. Theorem A is incomparable with Ji–Shen (2026) (which covers unicritical w^d + c(z) without slow recurrence) and Ji (2020) (which covers arbitrary f_0 for sufficiently small |p'(0)|), and does not settle the full catalog entry point when a Collet–Eckmann critical point violates SR(alpha_0).
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
