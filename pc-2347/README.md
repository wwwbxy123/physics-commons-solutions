# PC-2347: A fixed gauge vacuum angle with light charged matter in string compactifications

**Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2347
**Claim:** `partial result`
**Checking program:** None (`no checking program for this problem`; expert-verified problem).

## Result in brief

Both flux-monodromy-versus-chirality obstructions in Reece (arXiv:2406.08543, Section 6.1.1) are evaded by the orientifold Lagrangian splitting, which projects out the RR axions paired with the orientifold-odd half of a brane's charge while retaining that odd half to generate chiral intersections:

1. **Theorem 1 and Proposition 1 (`proof.md`, Section 2):** Exact Type IIA O6 orientifold-splitting theorem (with $H_3$ and geometric fluxes $\omega$) and mirror Type IIB O3/O7 Mukai splitting, proving $I_{ab} = I_{ab'}$, $I_{aa'} = 0$, $\mathrm{Tr}(Q_b T_a^2) = 0$ (all $b$, including $b = a$), $\mathrm{Tr}(Q_a^3) = 0$, and automatic $U(1)_b$ D-flatness in $\omega = 0$ supersymmetric $\mathrm{AdS}_4$ vacua, while allowing chirality from $q_a \in \ker(A) \setminus \{0\}$. Also proves five surviving no-go results: $q_a = 0$; $\mathrm{rank}(A) = h^{2,1} + 1$; any single factorizable D6-brane in $\mathcal{N}=1$ $T^6/(\mathbb{Z}_2 \times \mathbb{Z}_2)$ DGKT without metric flux; $m = F_2 = 0$ supersymmetric Minkowski vacua ($\mathrm{Re}\,f_a = 0$); and supersymmetric Higgsing of $\mathbb{C}^3/\mathbb{Z}_3 + \mathrm{O3}^\pm$ to a simple factor decoupled from the twisted axion.
2. **Theorem 2 (`proof.md`, Section 3):** The $(-+--)$ orientifolded conifold with $b = 1/2$ and $\mathrm{O7}^- + 4\,\mathrm{D7}$ ($SO(8)$) gives $U(N)$ ($N \ge 3$) with net chiral spectrum $\mathrm{Sym} + \overline{\mathrm{Anti}} + 8\,\overline{\mathbf{N}}$, $\theta_{SU(N)} = \pi C_0 + 2\pi c_2$ ($c_2 \in \{0, 1/2\}$), and zero anomalous classical continuous $U(1)$ symmetries (R or non-R) preserving $W$ (closing the footnote 9 loophole of arXiv:2406.08543), plus the $\mathbb{C}^3/\mathbb{Z}_6' + \Omega'$ parent check and exact $a$-maximization $r_{A_2}(N) = (5N + 4 - \sqrt{9N^2 + 24N + 48})/(4(N-1)) \in (1/2, 2/3)$ with $a_{\mathrm{UV}} > a_{\mathrm{IR}}$ for all $N \ge 3$.
3. **Theorem 3 (`proof.md`, Section 4):** Global 4D $\mathcal{N}=1$ Type IIB O3/O7 Level A ($m_{C_0} < M_{\mathrm{KK}}$) embedding in the resolved $T^6/(\mathbb{Z}_2 \times \mathbb{Z}_2)$ (DDFGK) orientifold at an explicit single-conifold flop wall ($V_B = \frac{37649}{6} L^3$, proved via Nakai–Moishezon; $H^3(Y,\mathbb{Z})/\mathrm{tors} = \mathrm{span}_{\mathbb{Z}}(2 C_i)$ proved via $\mathrm{SL}(2,\mathbb{F}_2)^3$-irreducibility of $\mathbb{F}_2^8$), with even-quantized $W_0 = 0$ primitive $(2,1)$ $G_3$ fluxes yielding $SU(8)$ ($N_{\mathrm{flux}} = 48$, $g_s = 1/(2\sqrt{3})$) and $SU(20)$ ($N_{\mathrm{flux}} = 36$, $g_s = 2/(3\sqrt{3})$, IR-free $SO(8)_{3,0}$), exact canonical mass squared $m_{\mathrm{flux}}^2 = g_s N_{\mathrm{flux}} / (V_{s,Y}\ell_s^2) = (N_{\mathrm{flux}} / (8\pi V_{e,B}^2)) m_p^2$, and perturbative decoupling of all 51 $C_4$ axions.
4. **Theorem 4 (`proof.md`, Section 5):** Global 4D $\mathcal{N}=1$ Type IIA O6 DGKT Level A $\mathrm{AdS}_4$ models on $T^6/(\mathbb{Z}_4 \times \mathbb{Z}_2)$ ($\mathbf{ABa}$, $b = 0$, $h^{1,1} = 61$, $h^{2,1} = 1$) with parametrically weak coupling $g_s \sim N^{-3/4} \to 0$: Model IIA-1 ($U(4) \times USp(8)$, strictly $SU(4)$-chiral, $H_3 \in 2 H^3(Y,\mathbb{Z})$) and Model IIA-2 ($U(4) \times USp(4)^2$, $H_3 \in 4 H^3(Y,\mathbb{Z})$), with exact $10 \times 10$ untwisted scalar Hessian and the single flat $C_3$ axion leaving $\theta_{SU(4)}$ invariant and eaten by $U(1)_a$.
5. **Proposition 2 (`proof.md`, Section 6):** Level B ($m_{C_0} \ge M_{\mathrm{KK}}$) rigid F-theory fourfold candidate $X_4 = (T^2)^4 / (\mathbb{Z}_2^2 \times \mathbb{Z}_4)$ at $\tau = i$ ($h^{1,1} = 80$, $h^{2,1} = h^{3,1} = 0$, $h^{2,2} = 364$, $\chi/24 = 22$), with a smooth crepant resolution glued from regular unimodular toric triangulations and a $g$-free orientifolded conifold orbit.

Explicit limitations (why this is a `partial result`, not a `full solution`) are listed in `proof.md`, Sections 1.2, 4.5, 5.3, 6, and 7.

## Files

- `proof.md` — full statements, proofs, limitations, and 34 verified references.
- `verify.py` — standalone offline exact verification script (Python standard library `fractions`, `itertools`, plus `sympy`; zero user-level floating-point literals or calls, zero `assert` statements, zero file or network I/O).
- `check_output.txt` — exact stdout of `verify.py` (5,809 exact checks, 2,514 bytes; reproduced identically across all 5 clean-directory replays listed below).
- `log.md` — chronological work log covering prior-art/collision checks, abandoned approaches, and verification runs.
- `issue_draft.md` — draft submission issue body for `OpenRSI-Foundation/physics-commons`.

## Method and reproduction

All symbolic, algebraic, homological, anomaly, Hessian, Chen–Ruan Hodge-number, and toric-triangulation checks run offline in Python 3.13.18 with SymPy 1.14.0 (single-threaded, `< 1.5 GB` RAM). Copy `verify.py` into an empty directory and run (replacing `python3` with the full path to your virtual-environment `python3` interpreter if SymPy 1.14.0 is not installed under `/usr/bin:/bin`):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B -O verify.py
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W default -I -B -O verify.py
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Each invocation prints output byte-identical to `check_output.txt`.

## Sources used

See `proof.md`, Section 8 for the complete list of 34 references (with DOIs and arXiv URLs). Primary problem sources:
- M. Reece (2025), https://arxiv.org/abs/2406.08543
- M. Reece (2024), https://arxiv.org/abs/2304.08512
- J. N. Benabou et al. (2026), https://arxiv.org/abs/2510.18951
- B. Heidenreich et al. (2021), https://arxiv.org/abs/2012.00009

Only arXiv TeX sources (not publisher PDFs) were opened; all 33 DOIs were checked via Crossref `filter=updates:` (32 on 2026-12-23 and `hep-th/9907189` on 2026-12-24; 0 updates); arXiv:1808.03483 is an unrefereed preprint cited only for background.
