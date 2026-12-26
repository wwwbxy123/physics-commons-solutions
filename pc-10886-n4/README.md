# Certified Mixed-Correlator 3D Ising Island Without a Spin-2 Gap (PC-10886, Blocks N4 and N3)

**Problem:** Physics Commons `PC-10886` (*Exact leading operator data of the three-dimensional Ising conformal theory*, `https://openrsi.foundation/openrsi-physics/#commons/p/PC-10886`), 3D Ising collection:
- **Block N4:** *Certified mixed-correlator island* (`https://openrsi.foundation/openrsi-physics/ising-3d/N4/`)
- **Block N3:** *Without the spin-2 gap* (`https://openrsi.foundation/openrsi-physics/ising-3d/N3/`)

**Claim:** `partial result` (the overarching question of determining $(\Delta_\sigma, \Delta_\varepsilon, \lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon})$ *exactly* remains open, and this package does not bound $\lambda_{\sigma\sigma\varepsilon}$ or $\lambda_{\varepsilon\varepsilon\varepsilon}$ other than proving $\lambda_{\sigma\sigma\varepsilon} \neq 0$).

## Summary of Results

- **Theorem 1 (Certified mixed-correlator enclosure, no spin-2 gap or stress tensor):** Let $\mathcal{T}$ be a unitary 3D Euclidean CFT obeying the explicit radial-quantization and crossing axioms (C1)–(C4) of `proof.md` Section 2.1, with (A1) a unitary $\mathbb{Z}_2$ global symmetry, (A2) a unique (up to scalar multiple) relevant $\mathbb{Z}_2$-odd scalar primary $\sigma$ with $\Delta_\sigma \in W := [1/2, 1081/2000] = [0.5, 0.5405]$, and (A3) at most one (up to scalar multiple) non-identity relevant $\mathbb{Z}_2$-even scalar primary (relevant means $0 < \Delta < 3$). No spin-2 gap, no conserved stress tensor, no Ward identity, no $\Delta_\varepsilon \ge 2\Delta_\sigma$, and no four-point-function upper bound is assumed. (Spatial parity is not required; if assumed, (A2)–(A3) need only restrict parity-$p_\sigma$ $\mathbb{Z}_2$-odd and parity-even $\mathbb{Z}_2$-even scalars, with uniqueness of $\varepsilon$ in (1) holding among parity-even non-identity relevant $\mathbb{Z}_2$-even scalar primaries.) Then:
  1. $\mathcal{T}$ contains a unique (up to scalar multiple) non-identity relevant $\mathbb{Z}_2$-even scalar primary $\varepsilon$, and for real unit-normalized $\sigma, \varepsilon$ we have $\lambda_{\sigma\sigma\varepsilon} \in \mathbb{R} \setminus \{0\}$ (fixing the sign of $\varepsilon$ uniquely by $\lambda_{\sigma\sigma\varepsilon} > 0$).
  2. The scaling dimensions lie in the strictly open rectangle
     $$
     (\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{inner}} := \left(\frac{517}{1000},\, \frac{261}{500}\right) \times \left(\frac{279}{200},\, \frac{287}{200}\right) = (0.517,\, 0.522) \times (1.395,\, 1.435).
     $$
     In particular, $\Delta_\sigma = 1/2$, $\Delta_\varepsilon = 1/2$, and all four closed boundary edges of $R_{\mathrm{inner}}$ are excluded. Note that $\Delta_\sigma > 1081/2000$ is *not* excluded by Theorem 1.
- **Proposition 2 (Standalone $\langle \varepsilon\varepsilon\varepsilon\varepsilon\rangle$ bound, no $\mathbb{Z}_2$ needed):** Under (C1)–(C4), if $\varepsilon$ is a real non-identity scalar primary such that every non-identity scalar primary appearing in $\varepsilon \times \varepsilon$ satisfies either $\Delta = \Delta_\varepsilon$ or $\Delta \ge 3$, then $\Delta_\varepsilon > 101/100 = 1.01$ (including exclusion of $\Delta_\varepsilon = 1/2$ via $\partial^2 \varepsilon = 0$ decoupling).
- **Corollary 3 (Conditional critical exponents):** Conditional on the critical 3D ferromagnetic Ising scaling limit being described by a CFT satisfying Theorem 1 (including $\Delta_\sigma \le 1081/2000$) and the standard dictionary $\eta = 2\Delta_\sigma - 1$, $\nu = 1/(3 - \Delta_\varepsilon)$,
  $$
  \eta \in \left(\frac{17}{500},\, \frac{11}{250}\right) = (0.034,\, 0.044), \qquad
  \nu \in \left(\frac{200}{321},\, \frac{200}{313}\right) \subset (0.62305,\, 0.63898).
  $$

Compared with prior certified single-correlator enclosures that assume a stress tensor and $\Delta_{T'} \ge 11/2$, the area $1/5000 = 0.0002$ of $R_{\mathrm{inner}}$ is $55.2\times$ smaller than Reehorst (`arXiv:2610.20701v1`, Theorem 2: $(0.5055, 0.540) \times (1.23, 1.55)$ on $[0.505, 0.5405]$), $47.8\times$ smaller than Shmalo (`10.5281/zenodo.25572019`, Corollary 1.4: $(0.510125, 0.540) \times (1.23, 1.55)$, conditional on Reehorst's Theorem 2), and $18.15\times$ smaller than accepted Commons submission `#6652` ($(0.5095, 0.5260) \times (1.26, 1.48)$, which covers a wider right endpoint $[0.5005, 1.1]$). It remains much wider than non-certified high-precision numerical bootstrap islands (such as Chang et al., `arXiv:2411.15300v2`, Table 1).

## Method

1. **Five rescaled crossing equations and positive radial expansion (`proof.md` §§2–3):** Self-contained proofs of 3D unitarity bounds and null states (Lemma 4), $\Delta = 1/2$ scalar decoupling (Lemma 5), $\tau = 1$ conserved-current decoupling for $\delta = \Delta_\sigma - \Delta_\varepsilon \neq 0$ via the 3D Todorov operator (Lemma 6), positive $\rho$-expansion of $\tilde{g}_{\Delta,\ell}^{(\delta)} = v^{\delta/2} g_{\Delta,\ell}^{-\delta,\delta}$ with $(-1)^\ell g^{\delta,\delta}(r, \eta) = \tilde{g}(r, -\eta)$ and $2 \times 2$ PSD couplings (Lemma 7), and polydisc convergence / term-by-term differentiation (Lemma 8).
2. **Mixed radial averaging lemma for all large dimensions and spins (`proof.md` §4):** Every primary with $\Delta \ge X_0$ (hence every spin $\ell \ge X_0 - 1$, even and odd) is certified simultaneously by checking one $2 \times 2$ PSD polynomial matrix and two scalar polynomials of degree $\Lambda$ on $(\omega, u) = (X_0/E, j(j+1)/E^2) \in [0, 1]^2$.
3. **Untruncated diagonal Volterra recurrence and transverse Casimir recursion (`proof.md` §5):** Exact symbolic reduction from the Dolan–Osborn and Hogervorst–Osborn–Rychkov quadratic/quartic Casimir PDEs to an $O(N)$ diagonal Volterra recurrence in $r$ for $s = \delta^2 \ge 0$, elementary uniform polynomial bounds ($p = 0, 3, 4$) with exact geometric-ratio tail bounds (no external base-window certificates and no pole-recursion convergence assumption), and the exact $(t, b)$ transverse Casimir recursion.
4. **Offline exact/ball-arithmetic verifier (`verify.py`, `proof.md` §6):** Written from scratch in Python using `fractions.Fraction` and `python-flint` (`fmpq_mpoly_ctx`, `arb`, `arb_mat`, `arb_poly`), with zero `assert` statements, zero floating-point literals or `float()` calls, and zero network/subprocess/randomness usage. Candidate integer functionals in `certificates.json` (87 tiles: 8 sc_eeee, 26 sc_ssss gap, 2 mixed_noperm, 51 mixed_perm; max integer coefficient 101 bits) were found by a separate C++17 double-double SOCP solver (outside the trusted computing base) and rounded to exact integers. There is no Lean formalization.

## Package Contents

- `README.md` — This overview and reproduction instructions.
- `proof.md` — Complete, self-contained proof, per-statement prior-art table (§1.3), full tile inventory (§6.5), trusted computing base (§6.6), and verified references (§7).
- `verify.py` — Standalone offline verifier (Stage 1 exact symbolic identities, Stage 2 exact rational schema/coverage, Stage 3 ball-arithmetic Taylor-model and branch-and-bound certification).
- `certificates.json` — Exact integer-vector functional certificates (223280 bytes, SHA-256 `346765273c3468cb04caac6c0aee3329f0fe73caeb10d1384e4ba5649af7ded1`).
- `check_output.txt` — Verbatim stdout of a clean-directory single-threaded run of `verify.py`.
- `log.md` — Timestamped (UTC) work log of literature checks, solver runs, failures, and verification.
- `issue_draft.md` — Submission-ready Physics Commons issue draft with identity/materials/tools/trajectory placeholders.

## Reproduction

Requires Python 3.10+ (tested on Python 3.13.18) and `python-flint` (tested on `0.9.0`). From a directory containing `verify.py` and `certificates.json`, run offline and single-threaded:

```bash
env -i PATH=/usr/bin:/bin \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -B verify.py
```

(If `python-flint` is installed in a virtual environment, invoke that environment's `python` binary with `-I -B`.) The command exits `0` with empty stderr and prints output byte-identical to `check_output.txt`, ending with `ALL CHECKS PASSED`. Pass `--timing` for wall-clock timings, `--symbolic-only` for Stage 1 alone, `--only-tile <id>` for a single-tile partial check, or `--prec <bits>` (default `128`, minimum `128`) to raise Arb working precision. Observed clean-directory replay: on Python 3.13.18 (`python-flint 0.9.0`, default `flint.ctx.threads = 1`, not explicitly assigned in `verify.py`; single-threaded `env -i` in a clean directory containing only `verify.py` and `certificates.json`), full 87-tile runs passed with exit code `0`, `0` bytes of stderr, no extra files created, and byte-identical stdout (`93` lines, `9476` bytes, matching `check_output.txt`) under `-I -B` (`1032.70 s` user + `18.07 s` sys, `27:02.27` wall at `64%` CPU on a shared host, `159952 KB` peak RSS) and `-I -OO -B` (`1027.10 s` user + `17.63 s` sys, `26:48.09` wall at `64%` CPU, `159636 KB` peak RSS). A separate full `-O` run was not executed because `compile(..., optimize=0) == compile(..., optimize=1)` and docstring-stripped `optimize=1` equals `optimize=2` (with zero `__doc__` or `__debug__` references); clean-directory single-tile `--only-tile eeee_01` runs also passed (`337` boxes, no `__pycache__`) under `-I`, `-I -O -B`, `-O -B`, and `-OO -B`.

## Sources and Attribution

Only two peer-reviewed published papers serve as external mathematical premises (the quadratic and quartic conformal Casimir PDEs and eigenvalues): Dolan and Osborn (`Nucl. Phys. B 678 (2004) 491–507`, `arXiv:hep-th/0309180v2`, DOI `10.1016/j.nuclphysb.2003.11.016`) and Hogervorst, Osborn, and Rychkov (`JHEP 08 (2013) 014`, `arXiv:1305.1321v3`, DOI `10.1007/JHEP08(2013)014`). All other references—including Pappadopulo et al. (`1208.6449v3`), Hogervorst–Rychkov (`1303.1111v2`), Kos–Poland–Simmons-Duffin (`1406.4858v1`), Rychkov–Yvernay (`1510.08486v1`), Kos et al. (`1603.04436v1`), Ghosh–Zheng (`2307.11144v3`), Chang et al. (`2411.15300v2`), the unrefereed preprints Reehorst (`2610.20701v1`, Zenodo `10.5281/zenodo.21708207`), Chiang–Poland (`2611.07004v1`), Wang (`10.5281/zenodo.25156817`, `RadialBootstrap.pdf`), Chang et al. (`2612.29505v1`), Shmalo (`10.5281/zenodo.25496546`, `25572019`, `25604724`), and Xu (`10.5281/zenodo.25558825`), accepted Commons submissions `#4312` and `#6652` (proof texts inspected; code not opened), and the non-opened metadata-only article by Seer Kai (`10.1140/epjb/s10051-025-01109-8`, HTTP 503)—are cited solely for attribution and comparison. Full bibliographic details and exact locators appear in `proof.md` Section 7.
