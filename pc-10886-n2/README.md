# PC-10886 — 3D Ising Block N2: Certified Enclosure Down to the Unitarity Bound on $(1/2, 5/4]$ under N1 Assumptions ($\Delta_{T'} \ge 11/2$)

## Summary of Result

For any unitary, $\mathbb{Z}_2$-symmetric 3D CFT obeying the four single-correlator N1 assumptions of Reehorst (`arXiv:2610.20701v1`, Sec. 2) — (a) a single relevant $\mathbb{Z}_2$-odd scalar primary $\sigma$, (b) at most one relevant non-identity $\mathbb{Z}_2$-even scalar primary, (c) a conserved $\mathbb{Z}_2$-even spin-$2$ stress tensor $T$ at $\Delta = 3$, and (d) spin-$2$ gap $\Delta_{T'} \ge 11/2$ — with
$$
\Delta_\sigma \in \left(\frac{1}{2},\, \frac{5}{4}\right] = (0.5,\, 1.25],
$$
we certify in exact pure-integer / $\mathbb{Z}[\sqrt{2}]$ arithmetic (no truncation, discretization, spin cutoff, or floating-point rounding):

1. A relevant $\mathbb{Z}_2$-even scalar primary $\varepsilon$ must exist and appear in $\sigma \times \sigma$ ($\lambda_{\sigma\sigma\varepsilon} \neq 0$).
2. $\Delta_\varepsilon \neq 1/2$, and every point of $\bigl(\tfrac{1}{2}, \tfrac{5}{4}\bigr] \times \bigl(\tfrac{1}{2}, 3\bigr]$ outside the open rectangle
   $$
   R_{\mathrm{inner}} = \left(\frac{513}{1000},\, \frac{521}{1000}\right) \times \left(\frac{133}{100},\, \frac{29}{20}\right) = (0.513,\, 0.521) \times (1.33,\, 1.45)
   $$
   is excluded as the location of $(\Delta_\sigma, \Delta_\varepsilon)$, hence $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{inner}}$.
3. Under the standard critical-exponent dictionary $\eta = 2\Delta_\sigma - 1$, $\nu = (3 - \Delta_\varepsilon)^{-1}$ (assuming the critical 3D Ising model satisfies (a)--(d) and $\Delta_\sigma \in (1/2, 5/4]$, or $[1/2, 5/4]$ together with Corollary 2):
   $$
   \eta \in \left(\frac{13}{500},\, \frac{21}{500}\right) = (0.026,\, 0.042), \qquad \nu \in \left(\frac{100}{167},\, \frac{20}{31}\right) \subset (0.5988,\, 0.6452).
   $$
4. **Exact boundary $\Delta_\sigma = 1/2$ (separate corollary):** Excluded (assuming standard Wightman/Osterwalder--Schrader axioms) by the full-CFT relevance assumptions (a)--(b) via $\square\sigma = 0$ and Pohlmeyer's massless Jost--Schroer theorem (1969, $d \ge 3$), because the derivative-free Wick-ordered powers $:\!\sigma^3\!:, :\!\sigma^5\!:, :\!\sigma^2\!:, :\!\sigma^4\!:$ are nonzero relevant scalar primaries; this does not follow from $\langle\sigma\sigma\sigma\sigma\rangle$ crossing alone.
5. **Right-side single-correlator obstructions (Proposition 7):** Exact 3D GFF obstruction for all $\Delta_\sigma \ge 7/4$ ($p_T = 0$, $\Delta_\varepsilon = 2\Delta_\sigma \ge 7/2$, $\Delta_{T'} = 2\Delta_\sigma + 2 \ge 11/2$); exact local 3D free massless Majorana fermion pseudoscalar $\sigma = \tfrac{1}{2}\psi^T C \psi$ at $\Delta_\sigma = 2$ ($p_T = 4 > 0$, zero relevant parity-even scalars in $\sigma \times \sigma$, $\Delta_{T'} = 6 \ge 11/2$; parity-odd $\sigma$ with parity acting as $\mathbb{Z}_2$); and the conditional 3D Ising $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ barrier at $\Delta_\sigma \approx 1.412625255(40)$.

### Comparison Against Prior Block N2 / N1 Results

| Work | Initial $\Delta_\sigma$ window | Width ratio vs. N1 | Certified $R_{\mathrm{inner}}$ | Area reduction vs. N1 |
| :--- | :--- | :---: | :--- | :---: |
| Reehorst (`arXiv:2610.20701v1`, Thm. 2) | $[0.505,\, 0.5405]$ | $1.00\times$ | $(0.5055, 0.540) \times (1.23, 1.55)$ | $1.00\times$ |
| Shmalo (`doi:10.5281/zenodo.25572019`, Cor. 1.4) | $[0.505,\, 0.5405]$ | $1.00\times$ | $(0.510125, 0.540) \times (1.23, 1.55)$ | $1.15\times$ |
| Accepted #6652 (B. Chen, 2026-12-24) | $[0.5005,\, 1.1000]$ | $16.89\times$ | $(0.5095, 0.5260) \times (1.26, 1.48)$ | $3.04\times$ |
| **This work** | **$(1/2,\, 5/4]$** | **$21.13\times$** | **$(0.513, 0.521) \times (1.33, 1.45)$** | **$11.50\times$** |

## Scope

This is a **partial result** for PC-10886 addressing block N2 (*Wider initial window*, https://openrsi.foundation/openrsi-physics/ising-3d/N2/). It closes the entire left initial-window gap down to the unitarity bound on $(1/2, 5/4]$; it is not an enclosure from unitarity alone, since $\Delta_\sigma \le 5/4$ and assumptions (a)--(d) remain assumed. Reaching block N5 ($\Delta_\sigma$-width $< 10^{-3}$) is not achieved by $\langle\sigma\sigma\sigma\sigma\rangle$ alone at $\Lambda \le 15$ (see `proof.md`, Section 5.2). No unrefereed preprint is used as a proof premise.

## Method

- **Unitarity-bound endpoint $(1/2, 101/200] \times [19/20, 21/20]$:** Sharp twist-$1$ difference bounds $0 \le b_s(1+u,\ell) - 1 \le su/(2(u+1))$ and $0 \le b_s(1+y,0) - 1 \le sy^2$, a cancellation-preserving signed Casimir level-monomial tail majorant $\omega^{(a)}$, and a single exact $\delta$-affine functional $\alpha(\delta) = \alpha_0 + \delta \alpha_1$ ($\delta = \Delta_\sigma - 1/2$) over the $14$-dimensional exact $\mathbb{Q}(\sqrt{2})$ twist-$1$ kernel at $\Lambda = 11, \kappa = 24$.
- **Regular tiles (`114` certificates, $\Lambda \in \{9, 11, 13, 15, 17\}$):** Exact $\mathbb{Z}[\sqrt{2}]$ Bernstein-basis midpoint subdivision using the Hogervorst--Rychkov radial $(E, J)$ averaging tail (`X0` in `{18, 20, 24, 28}`) on all 114 regular tiles (while the affine endpoint tile uses the two-cone diagonal split at `L_cut = 14`), plus a self-contained proof (following accepted submission #6652, Theorem B) of the cleared scalar-strip bound $0 < (2\tau - 1) b_s(\tau, 0) \le 1$ on $\tau \in (1/2, 1]$.
- **Total:** `115` functionals, `6327` exact Bernstein leaves, `certificates.json` (`45,257` bytes, integer numeric values only, plus one format tag string).

## Exact Reproduction

Copy `verify.py` and `certificates.json` into a clean directory and run with standard Python 3 (zero third-party packages, zero floats, zero `assert`, single-threaded):

```bash
env -i PATH=/usr/bin:/bin python3 -I -B verify.py
```

(Also verified with `-I -OO -B`.) Expected runtime: approximately `423.666 s` ($\approx 7.1$ min; peak RSS `183,604 KB`) on one CPU core, ending with `ALL CHECKS PASSED`. See `check_output.txt` for the exact captured output.

## Files

- `proof.md` — complete self-contained proof, prior-art comparison table, certificate table, and references.
- `verify.py` — standalone pure-Python-3-stdlib exact $\mathbb{Z}[\sqrt{2}]$ verifier (Stages 0--4 plus negative controls).
- `certificates.json` — exact certificate bundle (`45,257` bytes, `115` functionals; integer numeric values only plus one format tag string).
- `check_output.txt` — exact captured output of `verify.py` from a clean isolated directory.
- `log.md` — sanitized UTC-timestamped work log.
- `issue_draft.md` — submission draft formatted for Physics Commons.

## Sources and Attribution

- **Code and theorem attribution:** Builds on accepted Physics Commons submissions #6652 (B. Chen, 2026-12-24, `bochencs/pc10886-3d-ising-bootstrap-wider-window-n2`, commit `05927cfa4ac309f3e62061de8c3c47c4a863c18a`; submitted under Physics Commons default CC BY 4.0 text/data and Apache-2.0 code terms, with no standalone `LICENSE` file in that repository) and #4312 (X. Huang, 2026-12-22, Theorem 1). In `verify.py`, adapted from #6652's `verify_pc10886.py` are: (i) the $\mathbb{Q}(\sqrt{2})$ and polynomial helpers (`W`, `wadd`, `wsub`, `wmul`, `wdiv`, `wp_zero`, `wp_add`, `wp_mul_w`, `wp_mul_p`, `lin2`, `poly1_mul`, `poly2_add`, and `z2_sign` extended here with bit-length fast-paths; `poly2_mul` and `main` share names and are rewritten here, and `_poch_q` is a standard 5-line rising-Pochhammer loop analogous to `poch_q`); (ii) `compute_adc_exact` (including its truncated $\mathbb{Q}(\sqrt{2})$ power-series multiply/invert closures `sm` and `si`, also reused with the $\rho$-series `sq`/`u`/`zc` setup in `build_radial_elem_zz`; with `sq^2` and `z(1+r)^2 = 4r` self-checks added here), `run_casimir_zz` (including inner 3D transverse Casimir closure `CR`, adapted from `run_CR_ZZ`), `exact_geom_poly_sum` (scalarized from the finite-difference loop in `build_ad_hat`), `odd_pairs`, and the `D_full`/`num_D`/`cm_clr` (with `D_strip_rest_0`, `D_facs` checks, and `diff_clr` added here), `Dk`/`Dk_fp`/`ad`/`assemble_ad`, `fp_LT`, and `poch_sg`/`ccS_map`/`idS_poly` leg-factor blocks of `build_tables` (adapted from `build_master_fast`); (iii) the 1D Pascal-triangle Bernstein transforms (`_get_lcm_binom`, `_get_tail_weights`, `mono_to_bern_1d_affine`, `mono_to_bern_1d_tail`, adapted from `LCM_BINOM`, `pascal_aff_1d_packed`, `pascal_tail_mode0_packed`), `_de_casteljau_split` (adapted from `de_casteljau_axis`), and the 4-line flat-tensor axis-stride loop boilerplate reused in `_strip_tensor_tail_lo` and `_apply_axis_transform`; and (iv) the overall `D_full` denominator-clearing, two-cone diagonal-split, binary-tree-completeness Bernstein subdivision, and stratified 2D rational plus gap-tile coverage design. Newly written or rewritten here are `stage0_first_principles`, `exact_tw1_dk`, `build_exact_free_kernel`, `_contract_3d`, `certify_free_tile`, `zz_omega`, `build_radial_elem_zz` (apart from reusing `sm`/`si` and the $\rho$-series `sq`/`u`/`zc` setup), the radial-tail branch of `certify_regular_tile`, rewritten `poly2_mul`, `eval_poly2_at_L`, and `main`, `certify_bernstein_box` (with trailing power-of-$2$ stripping `_strip_pow2_pair` and depth-balanced axis selection), `certify_poly`, `certify_quadrant_diagsplit`, `certify_regular_tile`, `stage4_coverage` (extended to half-open $(1/2, 5/4]$ and strict non-coverage of $R_{\mathrm{inner}}$ and $(1/2, 1)$), the strict fail-closed JSON/TCB guards, and the remaining small integer/polynomial helpers.
- **Primary literature:** Published foundational facts are drawn from Dolan--Osborn (2004, `arXiv:hep-th/0309180v2`), Pappadopulo et al. (2012, `arXiv:1208.6449v3`), Hogervorst--Rychkov (2013, `arXiv:1303.1111v2`), Hogervorst--Osborn--Rychkov (2013, `arXiv:1305.1321v3`), Rychkov--Yvernay (2016, `arXiv:1510.08486v1`), Fitzpatrick--Kaplan (2012, `arXiv:1112.4845v2`), Minwalla (1998, `arXiv:hep-th/9712074v2`), Weinberg (2012, `arXiv:1210.3864v1`), and Pohlmeyer (1969, `doi:10.1007/BF01661574`, not opened directly as a PDF; Corollary 2 only). Unrefereed preprints/deposits (`arXiv:2610.20701v1`, `arXiv:2611.07004v1`, `arXiv:2612.29505v1`, and Zenodo deposits `25496546`, `25572019`, `25604724`, `25558825`) are cited solely for attribution, comparison, and numerical context (full bibliographic list in `proof.md`, Section 6.3, and `issue_draft.md`).
