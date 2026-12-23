# PC-7974: Four-Graviton Double Copy on Sandwich Plane Waves

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7974

## Result

We resolve PC-7974 (retaining the finite sandwich wave profile and full exchange and contact contributions, for non-zero-mode lightfront kinematics $k_{r,+}, k_{r,+}+k_{s,+} \neq 0$):

- **Proposed charge-flipped prescription fails (Proposition 2.4, Theorems 3–4).** Combining the three-channel four-gluon representation of arXiv:1810.05115 (§4.1, §5.1) with the charge-flipped double-copy rules of arXiv:1706.08925 (eqs. (6.4)–(6.6)) does not reproduce the tree-level four-graviton amplitude on a finite-profile vacuum sandwich gravitational plane wave.
  - First, arXiv:1706.08925 eqs. (4.22), (4.24)–(4.25) contain a three-point sign slip ($+i$ instead of $-i$ from eq. (4.20)).
  - On 4D self-dual sandwich plane waves (Theorem 3), the literal rule V1 ($c_D = 0, c_s = +1$), any undressed-propagator variant V2 ($c_D = 0$, any $(c_{xx}, c_{yy}) \in \mathbb{C}^2$), any dressed variant V3 with $c_s \neq -1$ (including $c_s = +1$ and the single-copy map $\psi$ with $c_s = 0$), and literal $x^- \leftrightarrow y^-$ symmetrization inside a fixed measure (for every $c_{xy} \neq -1/2$) fail on $+++-$ at $O(f)$ (and for all $\varepsilon \in \mathbb{C}$ outside a discrete set). The dressed, sign-corrected variant V4 ($c_D = 1, c_s = -1$) matches all helicities on 4D SDPWs if and only if the quartic cross-contraction uses $c_{4x} = 1$ (matching arXiv:2003.13501 eq. (20) and arXiv:2203.02238 eq. (B.26) for $--++$, and failing at $O(f^2)$ on $+++-$ for $c_{4x} \neq 1$).
  - On the explicit smooth real Lorentzian 4D vacuum sandwich family $E(u) = \operatorname{diag}(r(u) e^{\varepsilon g(u)}, r(u) e^{-\varepsilon g(u)})$ ($g \in C_c^\infty((0,1))$ nonzero, $r'' = -\varepsilon^2 (g')^2 r$), where Raychaudhuri focusing forces $\theta = \operatorname{tr}\sigma \neq 0$, V1–V3 fail at $O(\varepsilon)$ and V4 fails on $--++$ at $O(\varepsilon^2)$ for all sufficiently small finite $\varepsilon > 0$ (Theorem 4). Because $n_\ell = n_{\ell,0} + n_{\ell,1} + n_{\ell,2}$ is quadratic in $A$, $n_\ell \tilde{n}_\ell = n_{\ell,0}^2 - n_{\ell,1}^2 + 2 n_{\ell,0} n_{\ell,2} + n_{\ell,2}^2$ reverses the relative sign between $-n_{\ell,1}^2$ and $+2 n_{\ell,0} n_{\ell,2}$. In the $x^2$-reflection-odd sector, the failure persists for all contact splittings, all constant generalized gauge shifts, all trace rescalings $c_{\mathrm{tr}} \in \mathbb{C}$, all momentum-independent quartic $A^4$ rules, all measure exponents $\operatorname{Re} p_\Omega > 0$ (with $\operatorname{Re} p_\Omega > -1, p_\Omega \neq 1$ also refuted on $+++-$ at $\gamma_{\mathrm{GGT}} = 0, c_{4x} = 1$), all caustic continuations ($1/r$, $1/|r|$, or truncation at $u_f$), and all $\varepsilon$-dependent scalar rescalings $\lambda(\varepsilon)$. Non-Wick same-point quartic rules $c_{4s} \neq 1$ (such as factorized $c_{4s} = 0$ or dropped $A^4$) also fail on $--++$ (producing a $\log(1/\eta)$ divergence for $s_c = \pm 1$ and any $c_{4x}$, and an $O(\varepsilon^2)$ mismatch for $s_c = 0$ at $c_{4x} = 1$).
- **Exact four-graviton amplitude and exact modified double copy (Theorems 1–2).** Directly from the Einstein–Hilbert action in global Brinkmann Gaussian-null gauge (identical to Einstein-frame NS–NS gravity for four external gravitons on a pure-graviton plane wave), we derive the exact tree-level four-graviton amplitude $M_4^{\mathrm{GR}}$ in all dimensions $d = D + 2 \ge 4$ for every smooth real vacuum sandwich profile $H_{ab} \in C_c^\infty(\mathbb{R})$ ($\operatorname{tr} H = 0$), all polarizations, and all Schwartz wavepackets (including 2-in, 2-out, globally across caustics). Replacing $n_\ell \tilde{n}_\ell$ by the unflipped even-part Gaussian–Wick contraction $\rho_{\mathrm{Wick}}(n_\ell^2) = \rho_{\mathrm{Wick}}(\tfrac{1}{2}(n_\ell^2 + \tilde{n}_\ell^2))$ (variant V5) with $c_D = 1$, the literal Step 3 covariance of arXiv:1706.08925 eq. (6.6) ($c_s = +1$), full pairwise Wick contraction on $A^4$, and the exact gravitational scalar channel measure reproduces $-32 M_4^{\mathrm{GR}}$ identically for every contact splitting and every constant generalized gauge shift.

## Method

1. Reduce the four-gluon channel integrands of arXiv:1810.05115 to rest-frame relative momenta via null rotations, and analyze the replacement matrix $M_{rs}$ of arXiv:1706.08925.
2. Prove an exact $2+D$ Gaussian-null decomposition of $\sqrt{|g|}\,R$, solve the classical perturbiner in global Brinkmann coordinates (where the background $H_{ab} x^a x^b$ cancels against $s N_0 R_{vv}$ up to $\tfrac{1}{2} H \partial_v(s k)$), and prove the all-$D$ cubic and quartic vertex identities symbolically in the free polynomial ring of abstract inner products over $\mathbb{Q}(D, k_+)$ (no Gram relations, no floating-point arithmetic).
3. Establish global Schwartz regularity and $L^1$ decay via Galilean-boost identities, and prove V5 $= -32 M_4^{\mathrm{GR}}$ via center-of-mass / Gaussian–Wick identities and integration by parts of the Feynman propagator.
4. Cross-check independently in $D = 2$ with alternative metric parameterizations, the $g_{UV} = e^\psi$ light-cone gauge, and a 4D covariant generalized-harmonic (Goldberg) perturbiner at $O(\varepsilon_1 \varepsilon_2)$ in exact $\mathbb{Q}[i]$ arithmetic.
5. Prove the 4D SDPW identities in all 9 free kinematic variables using exact rational-function arithmetic, and prove the finite-$\varepsilon$ real Lorentzian refutations using exact Maslov continuation across the isotropic caustic, non-stationary-phase bounds in a Möbius coordinate, $x^2$-reflection and $\pi/2$-rotation symmetries, and complexified pole residues.

## Files

- `README.md` — this overview, reproduction commands, and sources.
- `proof.md` — full self-contained statements, proofs, verdict table, scope/limitations, and references.
- `verify.py` — standalone, offline, exact symbolic and rational verification script (9 sections, 3197 checks, no floating-point arithmetic, no `assert` statements).
- `check_output.txt` — exact stdout of `verify.py` from a clean-directory replay (byte-identical under `-I -B`, `-I -B -O`, and `-W error -I -B`).
- `log.md` — chronological UTC work log covering prior-art checks, derivations, failed/corrected attempts, and verification runs.
- `issue_draft.md` — draft submission issue for OpenRSI-Foundation/physics-commons.

## Reproduction

Requirements: Python 3.10+ (tested with Python 3.13.18), `sympy` (tested with 1.14.0), and `python-flint` (tested with 0.9.0). No network access or external data files are used. (There is no official checking program for PC-7974.)

Run in a clean directory containing `verify.py` (runtime is roughly 1 minute per run on one CPU core):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -B verify.py > out1.txt
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -B -O verify.py > out2.txt
cmp out1.txt out2.txt
cmp out1.txt check_output.txt
```

Expected final line of stdout (exit code 0, empty stderr):

```text
ALL CHECKS PASSED (3197 exact checks).
```

## Sources Used

1. T. Adamo, E. Casali, L. Mason, and S. Nekovar, *Scattering on plane waves and the double copy*, Class. Quant. Grav. 35, 015004 (2018), DOI: 10.1088/1361-6382/aa9961, arXiv:1706.08925v2 — https://arxiv.org/abs/1706.08925
2. T. Adamo, E. Casali, L. Mason, and S. Nekovar, *Plane wave backgrounds and colour-kinematics duality*, JHEP 02 (2019) 198, DOI: 10.1007/JHEP02(2019)198, arXiv:1810.05115v1 — https://arxiv.org/abs/1810.05115
3. T. Adamo, L. Mason, and A. Sharma, *MHV scattering of gluons and gravitons in chiral strong fields*, Phys. Rev. Lett. 125, 041602 (2020), DOI: 10.1103/PhysRevLett.125.041602, arXiv:2003.13501v2 — https://arxiv.org/abs/2003.13501
4. T. Adamo, L. Mason, and A. Sharma, *Graviton scattering in self-dual radiative space-times*, Class. Quant. Grav. 40, 095002 (2023), DOI: 10.1088/1361-6382/acc233, arXiv:2203.02238v2 — https://arxiv.org/abs/2203.02238
5. M. Carrillo González, *Color-Kinematics Duality and the Double Copy in Curved Spacetimes*, arXiv:2608.23686v3 (2026) — https://arxiv.org/abs/2608.23686
6. T. Adamo and A. Ilderton, *Classical and quantum double copy of back-reaction*, arXiv:2005.05807 (2020) — https://arxiv.org/abs/2005.05807
7. T. Adamo and S. Klisch, *The KLT kernel in twistor space*, arXiv:2406.04539 (2024) — https://arxiv.org/abs/2406.04539
8. A. Ilderton and W. Lindved, *Coherent states, background fields, and double copy*, arXiv:2505.16852 (2025) — https://arxiv.org/abs/2505.16852
9. W. Lindved, *Double copy on the horizon: scattering on strongly curved backgrounds*, PhD thesis, University of Edinburgh (April 2026), DOI: 10.7488/era/7353 — https://doi.org/10.7488/era/7353
