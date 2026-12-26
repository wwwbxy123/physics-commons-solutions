# PC-10886, 3D Ising Block N6: Conditional Certified Signed Two-Sided Bounds on $\lambda_{\varepsilon\varepsilon\varepsilon}$ and $\lambda_{\sigma\sigma\varepsilon}$

**Problem:** PC-10886 (*Exact leading operator data of the three-dimensional Ising conformal theory*), 3D Ising collection, block N6 (*Certified OPE coefficients*): https://openrsi.foundation/openrsi-physics/ising-3d/N6/ (https://openrsi.foundation/openrsi-physics/#commons/p/PC-10886).
**Claim:** `partial result`.

## Result Summary

This package provides the first certified, signed (strictly positive), continuous-region two-sided bounds on $\lambda_{\varepsilon\varepsilon\varepsilon}$ (the open `Next` rung of block N6) and on $r = \lambda_{\varepsilon\varepsilon\varepsilon} / \lambda_{\sigma\sigma\varepsilon}$, together with tighter certified two-sided bounds on $\lambda_{\sigma\sigma\varepsilon}$ improving on accepted submission #4312. All bounds are conditional on the standard 3D unitary, parity- and $\mathbb{Z}_2$-invariant CFT axioms $(A_0)$ and the explicit spectral hypotheses and domains below (with $\lambda_{\sigma\sigma\varepsilon} > 0$ fixing the sign of $\varepsilon$). This does not produce exact closed-form constants or an integrable system for PC-10886, and does not prove that the critical 3D lattice Ising scaling limit satisfies $(A_0)$, $(H_0)$, or $(H_1)$.

| Result | Hypotheses & domain | $\lambda_{\sigma\sigma\varepsilon}^2$ | $\lambda_{\sigma\sigma\varepsilon}$ (outward) | $r$ | $\lambda_{\varepsilon\varepsilon\varepsilon}^2$ | $\lambda_{\varepsilon\varepsilon\varepsilon}$ (outward) |
| --- | --- | --- | --- | --- | --- | --- |
| Prop. 1 | $(A_0), (H_\varepsilon)$; $\Delta_\varepsilon \in [1.23, 1.50]$ (resp. $[1.50, 1.55]$) | — | — | — | $< 400$ (resp. $< 625$) | $\lvert\lambda_{\varepsilon\varepsilon\varepsilon}\rvert < 20$ (resp. $< 25$) |
| Thm. 2(a) | $(A_0), (H_0)$, no spin-$2$ gap; $R_{\mathrm{Reeh}} = [0.5055, 0.54] \times [1.23, 1.55]$ | $(26/25, 57/50)$ | $(1.019803902718, 1.067707825204)$ | $(13/10, 33/20)$ | $(2197/1250, 123057/40000)$ | $(1.325745073534, 1.753974059102)$ |
| Thm. 2(b) | $(A_0), (H_0)$, no spin-$2$ gap; $R_{6652} = [0.5095, 0.526] \times [1.26, 1.48]$ | $(107/100, 57/50)$ | $(1.034408043278, 1.067707825204)$ | $(27/20, 8/5)$ | $(78003/40000, 1824/625)$ | $(1.396450858426, 1.708332520326)$ |
| Thm. 3 | $(A_0), (H_1)$ ($\Delta_{T'} \ge 11/2$); $\Delta_\sigma \in [1001/2000, 11/10]$ | $(107/100, 57/50)$ | $(1.034408043278, 1.067707825204)$ | $(27/20, 8/5)$ | $(78003/40000, 1824/625)$ | $(1.396450858426, 1.708332520326)$ |
| Thm. 4 | $(A_0), (H_0)$, no spin-$2$ gap; $R_{\mathrm{bench}} = [0.5180, 0.5183] \times [1.4120, 1.4133]$ (assumed) | $(221/200, 277/250)$ | $(1.051189802081, 1.052615789356)$ | $(71/50, 37/25)$ | $(1114061/500000, 379213/156250)$ | $(1.492689518955, 1.557871368246)$ |

For reference, Chang et al. (JHEP 03 (2025) 136, Table 1, arXiv:2411.15300v2) report the numerical (non-bold) values $\lambda_{\sigma\sigma\varepsilon} = 1.05185373(11)$ and $\lambda_{\varepsilon\varepsilon\varepsilon} = 1.53244304(58)$.

## Method

1. **Exact 3D diagonal Volterra recurrence (Theorem 1):** Factoring $(1 - r^2)^{-1}$ (and $(1 - z)^{-\delta}$ for $(-\delta, \delta)$) out of the Hogervorst–Osborn–Rychkov fourth-order diagonal ODE yields a single $O(N)$ recurrence for both unequal-external channels with purely analytic uniform polynomial bounds $(n + 1)^3$ ($\delta^2 \le 5/4$) and $(n + 1)^4$ (scalar strip, $\delta^2 \le 3/2$), giving bare radial decay $r_*^n$ with zero external Bernstein certificates.
2. **Coarse ratio cap + mixed $(\sigma, \varepsilon)$ exclusion:** Single-correlator $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ ($\Lambda = 11$) upper bounds and $\langle\sigma\sigma\sigma\sigma\rangle$ ($\Lambda = 11$, or $\Lambda = 13$ on $R_{\mathrm{bench}}$) lower bounds ($\lambda_{\sigma\sigma\varepsilon}^2 > 1$) cap $\lvert r \rvert < 20$ (for $\Delta_\varepsilon \le 3/2$) and $\lvert r \rvert < 25$ (for $\Delta_\varepsilon \in [3/2, 31/20]$). Mixed $(\sigma, \varepsilon)$ integer functionals ($\Lambda = 7, 9$) then exclude finite $r$-intervals across continuous $(\Delta_\sigma, \Delta_\varepsilon)$ boxes, and $\langle\sigma\sigma\sigma\sigma\rangle$ ($\Lambda = 11, 13$) bounds $\lambda_{\sigma\sigma\varepsilon}^2$ on the surviving ridge and on $R_{\mathrm{bench}}$.
3. **Self-contained certification:** `verify.py` certifies all 225 integer-functional tiles (68875 leaves, including all 61 localization tiles converted from #6652) using a single compactified $(s, \xi) \in [0, 1]^2$ spin-tail chart, `flint.arb` Taylor–Bernstein enclosures with 4-corner convexity, analytic decoupling at the unitarity-bound poles, and exact `fractions.Fraction` stratified coverage. No unrefereed preprint is used as a proof premise.

## Files

- `README.md` — overview, main bounds, and reproduction command.
- `proof.md` — complete self-contained proof, prior-art tables, full tile inventory, TCB, and verified bibliography.
- `verify.py` — standalone offline verifier (Python 3 standard library + `python-flint`; zero float literals, zero `float()` calls, zero `assert` statements).
- `certificates.json` — float-free exact integer/rational certificate bundle (170631 bytes, SHA-256 `4a7c734cee228e76488aec942062b96f35189e5a75a9704f197d876ab21c2d2a`).
- `check_output.txt` — exact deterministic stdout of `verify.py`.
- `log.md` — UTC-timestamped work log.
- `issue_draft.md` — submission issue draft.

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and `python-flint` (`0.9.0`). Run offline from this directory:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -I -B verify.py
```

Expected exit code `0` (single-threaded runtime ~43 min CPU, ~69 min wall, peak RSS ~3.0 GiB), deterministic output byte-identical to `check_output.txt` (verified in clean-directory `env -i` replays under `-I -B` and `-I -O -B`; bytecode under `optimize=2` matches docstring-stripped `optimize=1` with zero `__doc__` or `__debug__` references, and a full `-I -OO -B` replay was not run to completion here), ending with `VERDICT: ALL CHECKS PASSED` and a `SUMMARY_JSON` line.

## Sources

Full bibliographic entries, DOIs, and version dates are in `proof.md` (References [1]–[14]). Key published references: Dolan–Osborn (arXiv:hep-th/0309180v2), Pappadopulo–Rychkov–Espin–Rattazzi (arXiv:1208.6449v3), Hogervorst–Rychkov (arXiv:1303.1111v2), Hogervorst–Osborn–Rychkov (arXiv:1305.1321v3), Kos–Poland–Simmons-Duffin (arXiv:1406.4858v1), Rychkov–Yvernay (arXiv:1510.08486v1), Kos–Poland–Simmons-Duffin–Vichi (arXiv:1603.04436v1), Ghosh–Zheng (arXiv:2307.11144v3), and Chang et al. (arXiv:2411.15300v2). Unrefereed preprints cited solely for context/comparison (never as proof premises): Reehorst (arXiv:2610.20701v1), Chiang–Poland (arXiv:2611.07004v1), and Chang et al. (arXiv:2612.29505v1). Earlier accepted Physics Commons submissions built upon: #4312 (Xiao Huang, 2026-12-22, `xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse`, commit `5da13683f99632b9cb051e06a761bdc562a4d6ac`) and #6652 (Bo Chen, 2026-12-24, `bochencs/pc10886-3d-ising-bootstrap-wider-window-n2`, commit `05927cfa4ac309f3e62061de8c3c47c4a863c18a`; no standalone `LICENSE` file, submitted under Physics Commons default CC BY 4.0 / Apache-2.0 Contributor Terms; only its 61 integer localization functionals are converted and reused as untrusted witnesses, and `verify.py` is written independently).
