# Work log for PC-90759 (UTC)

All timestamps are in UTC on 2026-12-24. Work was performed by an AI agent.

## Opened sources and SHA-256 digests

### Problem statement and repository checks

- `problem.md` (local copy of `OpenRSI-Foundation/physics-commons#5796`): SHA-256 `4cf96a248e78c245dad56651066c6a8447e91f65f01a9638cc10883799ad3327`.
- `https://github.com/OpenRSI-Foundation/physics-commons` (read-only queries at 2026-12-24T18:10:14Z):
  - `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "90759 in:title" --limit 20` — 0 matching issues.
  - `gh api repos/OpenRSI-Foundation/physics-commons/issues/5796/comments` — 2 automated intake comments by `Schuture` (2026-12-23T19:27:09Z and 2026-12-24T04:51:55Z, accepting as PC-90759); no competing submissions.

### Downloaded arXiv PDFs (extracted to text via `pdftotext`)

| arXiv ID / version | URL | Date on PDF | SHA-256 | Role |
|---|---|---|---|---|
| arXiv:1103.1225v2 | https://arxiv.org/pdf/1103.1225.pdf | 4 Nov 2011 | `d18b4818396cf1df18344f6c398191aea3c70a60462a1d7f72daa175a27d0069` | Cited for context ([Det12]) |
| arXiv:1210.2231v3 | https://arxiv.org/pdf/1210.2231.pdf | 6 May 2013 | `df1e5db57ddafcf4231e59965cc5da4dcf1bc852eae447d11702b48cb06c4f39` | Used in proofs ([NSV], Thm. 1, Eqs. (15)–(16), Lemma 13, Conj. C) |
| arXiv:1402.7010v3 | https://arxiv.org/pdf/1402.7010.pdf | 14 Jul 2014 | `bca56b64b3bbb0b232756290cb709f06a8b5e314544e0f2c44693f2e26df2f6f` | Checked for prior art / background (not cited) |
| arXiv:1403.6024v2 | https://arxiv.org/pdf/1403.6024.pdf | 16 Nov 2015 | `4ee89aa6da438fda9eac1101e989cadc368b10e034dcee02a2f8cd7a9905de8d` | Cited for context ([MT], Eq. (1.3)) |
| arXiv:1707.03068v1 | https://arxiv.org/pdf/1707.03068.pdf | 10 Jul 2017 | `f14ccc89dea306ccbec7d65400b457d1800c7c4bec3bc40a4184fe23675fcff8` | Checked for prior art (not cited) |
| arXiv:1710.02670v3 | https://arxiv.org/pdf/1710.02670.pdf | 4 Sep 2018 | `be2c435fe32e34e00aa980db8093cc7f5d3f0c82a6d4c60ab5121b462b676b6b` | Cited for context ([Mel], Sec. 9) |
| arXiv:1710.02671v4 | https://arxiv.org/pdf/1710.02671.pdf | 11 Nov 2018 | `7ca36251cdfcbcd4f5a4420e3aa9b4779e1cf0338053093a99ed4bd14734713e` | Used in proofs ([BBM], Young tower, Lemma 9.8) |
| arXiv:1811.07775v4 | https://arxiv.org/pdf/1811.07775.pdf | 16 Jun 2020 | `7ec4ea12bfd09e9b15eb409398065cdf4cdc1ddb078fe7dd2e672dbad054c004` | Checked for prior art (maps only; not cited) |
| arXiv:2302.04254v3 | https://arxiv.org/pdf/2302.04254.pdf | 4 Sep 2024 | `df8ff6419b86cd61184f907650e03f963e8f8bdc519707b1f129d5c4cbf01304` | Cited for context ([PT]) |
| arXiv:2302.12363v3 | https://arxiv.org/pdf/2302.12363.pdf | 17 May 2023 | `a0cb384800e5fdd383944c4a01e501c5d3bac4613e39759bed1c8efd64bd3b1d` | Checked for prior art (not cited) |
| arXiv:2308.12101v1 | https://arxiv.org/pdf/2308.12101.pdf | 23 Aug 2023 | `f210b527409e008fa77bda005db904fc976dc6e8d46d74a74d4e3f880d533431` | Checked for prior art (not cited) |
| arXiv:2501.01378v1 | https://arxiv.org/pdf/2501.01378.pdf | 2 Jan 2025 | `66d02125c0ed74eeba1e01c7d9a9f88af6739c110e335df6423d89e20c4c28bd` | Checked for prior art (not cited) |
| arXiv:2606.10155v1 | https://arxiv.org/pdf/2606.10155.pdf | 8 Jun 2026 | `3330b5467c5c7107e58ba7966a0386f2ab51415990399b387ad2f7e571f61798` | Cited for context ([DL], unrefereed preprint) |
| arXiv:2612.34990v1 | https://arxiv.org/pdf/2612.34990.pdf | 21 Dec 2026 | `2f92d87b841c20f7219771f550ae408477580c205905518e8ed18fdf4b0ce6a6` | Cited for context ([CCL], unrefereed preprint) |

### Additional metadata and search queries

- Queried `https://export.arxiv.org/api/query` for prior art on infinite-horizon Lorentz gas flow correlations, stretched-exponential decay, convergence of moments in billiards, and Nándori–Szász–Varjú Conjecture C (including inspecting abstracts of arXiv:2401.08158v5, arXiv:2107.11805v2, and arXiv:2512.11051v2; PDFs not opened and not cited).
- Ran web searches for prior proofs of $d = 2$ $O(t^{-1})$ Hölder flow correlations (including velocity) for the infinite-horizon planar Lorentz gas and of Nándori–Szász–Varjú Conjecture C; none found.

## Chronological log

- **2026-12-24T17:14Z–17:40Z:** Read `problem.md` in full, downloaded the 14 arXiv PDFs above, and checked both directions of (A) and (B). Verified the exact constant in $D^{\mathrm{Det}}_{ij}$, the factor of $2$ between MSD ($2 D^{\mathrm{Det}} t \ln t$) and CLT covariance ($D^{\mathrm{Det}} t \ln t$), the $d = 3$ cubic formula, scaling and sublattice invariance, and agreement between Dettmann Eq. (38) and Marklof–Tóth Eq. (1.3). Noted two minor misprints in the literature: an extra factor of $2$ in NSV Eq. (3) (vs. Eq. (2)) and omitted covolume $V$ in Dettmann Eq. (39).
- **2026-12-24T17:40Z–18:05Z:** Investigated and discarded several approaches (listed below), then designed the five-result unconditional proof: Theorem 1 (logarithmic-step contact-form contraction of $\hat{R}(ib)$ in $d = 2$), Theorem 2 (Conjecture 3 with $O(t^{-1-\delta})$ and $O(t^{-1})$ Hölder mixing in $d = 2$), Corollary 3 (exact VACF and two-term MSD in $d = 2$), Theorem 4 (collision-free VACF, reduction of (A), and map-level tails in $d \ge 2$), and Theorem 5 (NSV Conjecture C and $\mu(\{N(t) = 1\}) = o(t^{-1})$ in $d \ge 3$).
- **2026-12-24T18:05Z–18:20Z:** Re-checked exact statements, hypotheses, and page numbers in [BBM], [NSV], [Det12], [MT], [Mel], and [DL], and checked issue #5796 comments. Replaced reliance on the Euclidean Lipschitz exponent $1$ in [BBM, (9.3)–(9.4)] with a self-contained $p$-metric proof giving exponent $1/2$ (Lemma 4.1), replaced reliance on [BBM, Prop. 9.3, Lemma 8.3] with direct telescoping of $dh = f^*\alpha - \alpha$ (Lemma 4.2), used $b' = \max(10b, b_0)$ in Lemma 5.1 to deduce $\mu_Y(\phi > t) = O(t^{-2})$ directly from [BBM, Lemma 9.8], and derived Lemma 3.1 directly from [NSV, Eqs. (15)–(16)] with the exact spherical Jacobian $|\det B|\,|B\hat{u}|^{-D}$.
- **2026-12-24T18:20Z–18:51Z:** Wrote `verify.py` and `PROOF.md`. First run of `verify.py` passed 37 of 39 checks and flagged 2 test-setup issues: (1) the chosen lattice basis `[[1, 1/2, 0], [0, 1, 0], [0, 0, 2]]` is centered rectangular (symmetric under $x \mapsto -x$), so $D_{12} = 0$ (changed `1/2` to `1/3`); (2) the `(1 - 4b^2)^2` bump had an $O(t^{-3})$ boundary oscillation between $t = 20$ and $t = 40$ (changed to `(1 - 4b^2)^4` and added a direct check of the (W4) shift-integral bound). Also polished `PROOF.md` (renamed $h_1, h_2$ to $h^{(1)}, h^{(2)}$ in Lemma 5.1, renamed the observable to $\phi_1$ in Lemma 5.2, added $\mathbf{1}_{[0, \infty)}(r)$ in (40), added $\lfloor b\ln t\rfloor$ in $G_1$, tightened Lemma 4.1(2) and Theorem 5 Step 3 measurability, corrected [BBM, (1.1)] page reference to p. 5, and clarified the toy-model bound in Section 6).
- **2026-12-24T18:56Z–18:57Z:** Ran `verify.py` in an isolated environment (`env -i PATH=/usr/bin:/bin`, `-I -B -W error`, Python 3.13.18, `sympy` 1.14.0, `mpmath` 1.3.0): 39/39 checks passed (`VERIFIED`), empty stderr, normal and `-O` outputs verified byte-identical to `check_output.txt`, and `--extra` exited with status 2. Completed `README.md`, `log.md`, and hygiene checks (math delimiters, unique `\tag{1}`–`\tag{41}`, citation audit, and SHA-256 verification).

## Failed or abandoned attempts

1. **Disproof of (A) or (B) via normalization, singular $D^{\mathrm{Det}}$, incipient horizons, or grazing-collision persistence:** No discrepancy found. In $d \ge 3$, grazing collisions after a flight of length $t$ have penetration depth $h \sim t^{-2/d}$ and post-collision normal speed $|v'_d| \sim t^{-1/d}$, giving $\tau_1 \sim t^{1/d}$ (turned into Theorem 5) rather than an $\Omega(t^{-1})$ excess.
2. **Unconditional $\Omega(t\ln t)$ lower bound on $\int_M \Delta_i(t)^2\,d\mu$ in $d \ge 3$ from $F(t) \sim C/t$ alone:** Fails in general. The single-flight integral $\int_{\{\tau > t\}} t^2 v_i^2\,d\mu$ gives only $D^{\mathrm{Det}}_{ii} t$, and a stationary renewal walk taking $+R$ ($\mathbb{P}(R > r) \propto r^{-2}$) followed by $R$ unit steps of $-1$ back to $0$ satisfies $F(t) \sim c/t$ yet $\mathbb{E}[\Delta(t)^2] = O(t)$.
3. **Extending arXiv:2612.34990v1 ([CCL]) to $d = 3$ infinite horizon (Milestones 1–2):** Abandoned. That unrefereed 102-page preprint uses finite horizon ($\tau \le \tau_{\max}$) as a standing assumption, including a uniform bound on consecutive near-tangent collisions and uniform cone bounds that fail in infinite horizon; rebuilding the singularity, growth, and coupling arguments plus a 3D analogue of [BBM, Lemma 9.8] was not completed here.
4. **Trivial disproof of Conjecture 3 via overlapping scatterers or $n = 0$:** Excluded by the problem's disjoint-closure and nonempty-scatterer model.
5. **Earlier $d = 2$ proof drafts (Euclidean-Hölder Dolgopyat cone, Egorov-based cancellation, Fuk–Nagaev cutoff at $N = c_0 t$, and [BBM] roof truncation):** Superseded by the shorter, self-contained $L^1$ cylinder-average contraction (Theorem 1), the $N = \lfloor (\ln t)^3\rfloor$ few-return bound (Lemma 5.1(3)), and the direct $a \downarrow 0$ low-frequency argument with the $\mathcal{W}$-norm (Lemma 5.4).
