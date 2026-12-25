# PC-4377 — Large-$N$ Hadronic Dispersive Bootstrap for the QCD Stress-Energy Tensor Incorporating Glueball Mixing

- **Problem:** PC-4377 (`PC-004377`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-4377
- **Field / Type / Verification:** `high_energy / qcd-and-hadrons` | `construction` | `expert` (no checking program for this problem)
- **Claim:** Partial result (self-contained dispersive bootstrap formulation, amplitude/subtraction specification, moment reachability analysis, and separate single-sector bounds combined by the triangle inequality, conditional on assumptions (A1)--(A5) and unmeasured spectral moments in `proof.md`, Table 0; no joint meson--glueball bootstrap computation with mixing is carried out, and the massless-limit STU bound is an approximation only and excluded from the certified finite-mass and QCD results).

## Summary of Result

We formulate a large-$N$ dispersive bootstrap for confining 4D $SU(N)$ QCD with fixed $N_f \ge 2$ massless fundamental Dirac flavors (with explicit remarks on $N_f = 1$ / $m_{\eta'}^2 = O(N_f/N)$ and a separated comparison to the Veneziano limit) probed by the conserved total energy-momentum tensor $T_{\mu\nu}$, conditional on the standard physical inputs (A1)--(A4) (and (A5) for the global $\Lambda = \infty$ sector-resolved decomposition; see `proof.md`, Table 0 and Section 1.5 for the per-result prior-art table):

1. **Projections, Ward identities, and low-energy theorems (`proof.md`, Secs. 1--2):** Exact 4D spin-0 and spin-2 decompositions of $\langle T T \rangle$ ($\Pi_0, \Pi_2$), kinematic-singularity-free pion gravitational form factors $F_2(s) = A(s)$ and $F_0(s) = -\frac{1}{2}(A(s) + 3 D(s)) = -\Theta_\pi(s)/s$, massive $0^{++}$ glueball form factors ($F_2^{(G)}, \Theta_G$), Einstein--Hilbert and curvature-squared counterterms ($R^2 \to 24 s^2 \mathbb{P}^{(0)}$, $C^2 \to 4 s^2 \mathbb{P}^{(2)}$), Ward identities $F_0(0) = F_2(0) = 1$, curved-space $O(p^4)$ $\chi$PT matching to $L_{11}, L_{12}$ (with $L_{13}$ decoupling at $m_q = 0$), and the scheme-dependent $O(N N_f)$ sign reversal of $\rho_0^{(TT),\text{pQCD}}$ ($-4/11$ at fixed $\lambda(\mu_0)$ vs. $+42/1331$ in $\ln L / L^3$ at fixed $\Lambda_{\overline{\mathrm{MS}}}$).
2. **Exact finite-$N$ unitarity matrices (`proof.md`, Sec. 3):** A rotated real-symmetric $(r + 2m) \times (r + 2m)$ KKP Gram matrix $\mathcal{M}_J(s) \succeq 0$ whose principal $(r + m) \times (r + m)$ submatrix $\mathcal{B}_J(s)$ is strictly linear in the absorptive parts for all finite $N$ and all $s > 0$, instantiated for $2 \times 2$ $(T, \pi\pi)$, $3 \times 3$ $(T, \pi\pi, G_0 G_0)$, and $4 \times 4$ $(T, \bar{T}_q(\mu), \pi\pi, G_0 G_0)$, with exact saturation constants $(c_{0,M}, c_{2,M}) = (1/12, 1/24)$ and $(c_{0,G}, c_{2,G}) = (1/3, 1/6)$.
3. **Four-fold obstruction and pinched-weight formulation (`proof.md`, Secs. 4--5):** We prove and address at the formulation level (i) leading-order single-scale decoupling ($\alpha + \beta \le -1/2$), (ii) NLO sign-indefinite $\delta, \delta', \mathrm{Pf}(s - m_M^2)^{-2}$ singularities, the negative $C_1 C_2 = -1$ two-meson cut ($-2 < 0$ for $N_f \ge 3$) in the double-trace amplitude $D(s; t, u)$, non-existence of an all-irrep-nonnegative $s \leftrightarrow u$-odd channel for all $N_f \ge 2$ (identifying the optimal elastic generator $T^{\mathrm{opt}}$ minimizing $\operatorname{Tr}((T^a)^4)$), and the massless-pion IR-log divergence plus $4 m_{\eta'}^2$ threshold, (iii) $O(N^{-1/2})$ accidental or near-degenerate $(p, q)$ glueball--meson mixing, and (iv) the RG-mixing asymmetry of $T = T_q(\mu) + T_g(\mu)$ (asymptotic gluon momentum fraction $1 - N_f / (4 C_F + N_f) \to 1$). Real polynomial congruences with double zeros $W_G(s)^2$ and $W_M(s)^2$ eliminate the listed $\delta, \delta', \mathrm{Pf}$ singularities and turn $(p, q)$ degenerate multiplets into nonnegative simple-pole residue matrices; both finite-$\Lambda$ FESR (with explicit OPE-amplification caveat) and global $\Lambda = \infty$ (under (A5)) formulations are given, supplemented by IR-arc dispersion ($4 m_{\eta'}^2 \ll \mu_{\mathrm{IR}}^2 \ll \min(M^2, M_G^2)$), $3 \times 3$ Schur tightening, the meromorphic $\pi G_0 \to \pi G_0$ fixed-$t$ sum rule (for finite-spin residues and $2k > \alpha_0(t)$), and the LO-positive $\bar{T}_q(\mu)$ sub-bootstrap.
4. **Amplitudes, subtractions, and certified single-sector bounds (`proof.md`, Secs. 5.7, 6.1--6.3, 6.5):** Reachability criterion $2k \ge p + q$ (Table 5.1 and Sec. 6.1); an explicit dyadic $(K+2)$-shell $M_{stu}$ witness (massless external pions, infinite-spin shells, no uniform-in-$K$ UV bound on $F_2$) showing $b_{2,1}^{(G)}$ is unbounded at $\Lambda = \infty$ from $(a_{2,1}^{(0)}, g_{2,0}^{(G)})$ and even under a uniform Adler-function bound (while $b_{0,1}^{(G)}$ is bounded via $\Delta a_{0,0}^{(0)}$, and $b_{2,1}^{(G)}$ is bounded under finite-$\Lambda$ FESR or $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$); and, within the existing planar large-$N$ pion bootstrap framework (arXiv:2203.11950, arXiv:2312.15013), closed-form planar bounds $w_{0,2} + 4 w_{2,2} \le M^4 g_{2,0}^{(1)}$ ($n_{\max} = 2$), $M'^2 \langle \delta_{J,0}/x^2 \rangle_M + (3 m_\rho^2 + M'^2) \langle \delta_{J,2}/x^2 \rangle_M \le g_{1,0}^{(1)}$ (isolated $\rho$, giving $1/(3 m_\rho^2 + M'^2)$), and $w_{0,r} + 5 w_{2,r} \le M^2 g_{1,0}^{(1)}$ ($n_{\max} = 3$, $r \ge 2$), plus 10 exact-rational Bernstein/shifted-Casimir certificates up to $n_{\max} = 6$ reaching $35571/200000 = 0.177855$ (within $0.016\%$ of the $M_{su\text{-pole}}$ witness $(65\ln 2 - 45)/(1 - \ln 2) \approx 0.1778270654$). In Corollary 6.5, these planar meson-sector bounds and the separate glueball-sector Cauchy--Schwarz positivity bounds are combined solely by the triangle inequality; they depend on unmeasured sector-resolved spectral moments and assumption (A5), and no joint meson--glueball computation with mixing is carried out.
5. **Massless-limit STU approximation (excluded from certified results) and toy witness (`proof.md`, Secs. 6.4, 7):** Theorem 6.4 derives exact-rational cubic-discriminant inequalities $243/250 = 0.972$ and $48581/50000 = 0.97162$ (and $w_{4,4} \le \frac{1}{21} g_{4,0}$) strictly for an idealized massless-external-leg ($s+t+u=0$), gapped, positive-spectral-density STU amplitude. Because $G_0 G_0 \to G_0 G_0$ has massive external states ($s+t+u = 4 m_{G_0}^2$, plus sub-threshold $0^{++}$ and $2^{++}$ states in pure-glue QCD), this is presented strictly as a massless-limit ($m_{G_0}/M_G \to 0$) approximation and is removed from the certified finite-mass glueball results and from Corollary 6.5: mass corrections are largest near $y = 1$, where the $J=2$ dual inequality is saturated, while the margin $1419/50000 = 0.02838$ ($2.838\%$) is only about $3\%$ below the trivial value $1$. Likewise, for full-QCD $\mathcal{T}_{aaaa}^{(2)}$ it omits the massless $2\pi$ cut and sign-indefinite NLO meson-pole shifts. Section 7 provides an idealized cut-free multi-sector toy feasibility witness (obeying $F_0(0) = F_2(0) = 1$, $\sum r = 0$, unitarity, and Corollary 6.5, plus a standalone sample $3 \times 3$ PSD check) and six negative controls.

## Scope Limitations and Open Parts

- No joint coupled meson--glueball bootstrap optimization (combining the $2 \times 2$, $3 \times 3$, or $4 \times 4$ matrices, pinched FESRs, Ward identities, superconvergence, and explicit mixing parameters or near-degenerate doublets) is performed; Corollary 6.5 combines separate single-sector bounds via the triangle inequality.
- Corollary 6.5 depends on assumption (A5) (pole isolation and absolute convergence at $\Lambda = \infty$) and on unmeasured sector-resolved spectral moments ($a_{J,p}^{(1),M}$, $a_{J,p}^{(0)}$, $\Delta a_{0,0}^{(0)}$, $g_{2,0}^{(G)}$, and finite-$\Lambda$ FESR/tail inputs or $M_{2-\epsilon}^{(G)}$).
- Massive-external-state ($s+t+u = 4 m_{G_0}^2$) STU null-constraint bounds for $G_0 G_0 \to G_0 G_0$ (including sub-threshold $0^{++}$ and $2^{++}$ poles) and full $O(N^{-2})$ $\mathcal{T}_{aaaa}^{(2)}$ null-constraint bounds incorporating the massless $2\pi$/$\eta'\eta'$ cuts and NLO meson-pole shifts are not certified here.

## Files in This Release

| File | Description |
|---|---|
| `README.md` | This overview, scope summary, and exact offline reproduction command. |
| `proof.md` | Self-contained formulation, proofs, prior-art comparison table, and references. |
| `verify.py` | Standalone offline exact-arithmetic verifier (Python 3 standard library only: `fractions`, `itertools`, `math.{comb,factorial,isqrt}`, `sys`; 15 checks `C01`--`C15`, zero `assert` statements, zero floating-point literals or calls). |
| `check_output.txt` | Recorded stdout of `verify.py` verified byte-identical across clean-directory `env -i` replays. |
| `log.md` | Sanitized UTC-timestamped work log and list of exploratory software and CLI tools used. |
| `issue_draft.md` | Draft GitHub solution issue following the Physics Commons submission template (not posted; placeholders retained for uploader metadata). |

## Exact Offline Reproduction

Run from inside a clean copy of this directory containing `verify.py` (Python 3.10+ standard library only; no network access or third-party packages required; typical runtime under 2 seconds):

```bash
env -i python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte, ending with:

```text
SUMMARY: 15/15 checks PASSED (exact Q / Q-interval arithmetic).
```

## Primary Sources (Directly Opened)

- Context / motivation (unrefereed 2026 preprints; not used as premises): arXiv:2606.19420v1, arXiv:2610.31578v1, arXiv:2611.16824v1.
- Refereed journal articles cited in `proof.md` (Section 8): arXiv:2203.11950, arXiv:1912.08940, arXiv:2012.08538, arXiv:1810.05116, arXiv:1209.1516v3, arXiv:2101.02395, arXiv:2203.13493, arXiv:hep-ph/9908261v2, arXiv:1806.10591v3, arXiv:2405.07815, arXiv:2011.02957, arXiv:2312.15013.
- Lecture notes (background only): arXiv:hep-ph/9802419v1 (Les Houches Lectures, 1997).
- Unopened pre-arXiv classics referenced only as standard background in `proof.md` (kept out of `Sources used:`): 't Hooft (1974, DOI 10.1016/0550-3213(74)90154-0), Witten (1979, DOI 10.1016/0550-3213(79)90232-3), and Donoghue and Leutwyler (1991, DOI 10.1007/BF01560453).
