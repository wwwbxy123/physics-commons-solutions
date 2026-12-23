# Work Log — PC-90638 (Stability of 3+1 fermionic system with point interactions)

All timestamps are UTC. All paths are relative to the working directory.

## 2026-12-23T06:31Z — Setup and literature / prior-art check
- Read problem statement (`problem.md`, proposal issue #5054).
- Ran web searches for prior art on 3+1 and N+1 fermionic point-interaction stability (including Moser–Seiringer 2017, Castin–Mora–Pricoupenko 2010, and searches targeting `zenodo.org`, `lefttosolve.com`, `hexagonmath.org`, `aixiv.online`, `airr.science`, and 2023–2026 arXiv). No proof of 3+1 stability at $m = 0.1$ (or below $m = 2/9$) was found.
- Downloaded and read:
  - T. Moser and R. Seiringer, arXiv:1609.08342 (`Stability7.tex`, June 28, 2017), Eqs. (2.2)–(2.7), Theorem 1, Sections 3–4, 6–7.
  - Y. Castin, C. Mora, L. Pricoupenko, arXiv:1006.4720 (`paper.tex`), 3+1 Efimov threshold $\alpha_c(3;1) \simeq 13.384$ in $L^\pi = 1^+$.
  - Y. Goto, arXiv:2612.22150 abstract (equal-mass $N+M$ fermions only; does not cover mass-imbalanced 3+1).
  - Related Physics Commons submissions:
    - PC-4071 #3286 (X. Huang, `proof.md`, uniform $N$, $M/m \le 18/5$).
    - PC-4071 #3324 (X. Zhang and Z. Cui, `submission/proof.md`, uniform $N$, $M/m \le 9/2$).
    - PC-1130 #792 (B. Chen, `Proof.md` and `OddSector.md`, 2+2, odd-power expansion and angular Gram/reflection Schur bound, $M \le 51/5$).
    - PC-1130 #5181 (Z.-H. Liang and Y. Fan, `README.md`, `PRIOR_WORK.md`, and `lzh210/fermionic-stability` commit `d5998bff926a5b1699957d0890698728ab9c7822`: `LITERATURE.md`, `cartesian.tex`, `cartesian_model.tex`, `cartesian_rows.tex`). Noted the joint concavity identity of the charge form in $(a, \mu)$ and the coordinate-reflection Schur bound for the odd single-exchange kernel.

## 2026-12-23T06:34Z — Initial numerical exploration of single-fiber partition-of-unity bounds
- Verified exact $N=3$ form normalization from Moser–Seiringer (2.2)–(2.7) with $a = 1/(m+1)$, $A = 1/(m+2) = a/(1+a)$, $C(q) = \frac{m(m+3)}{(m+1)(m+2)} q^2 + \mu = \frac{(1-a)(1+2a)}{1+a} q^2 + \mu$, $L(u-Aq, q) = 2\pi^2 \sqrt{(1-a^2)u^2 + C(q)}$.
- Verified exact 2+1 ratio $\lambda_{2+1}(\kappa) = \frac{2}{\pi a^2}(a/\sqrt{1-a^2} - \arcsin a)$: $0.801956$ at $\kappa=10$, $0.941537$ at $\kappa=12.5$, $0.985718$ at $\kappa=13.3333$, $1.000000$ at $\kappa=13.6069657$.
- `work/explore1.py` (u-centered grid) showed $w(s,q) = |s|/(|s|+|q|)$ gives single-fiber odd-part norm $\approx 0.895$ at $\kappa=10$ (while $p \ge 3$ diverges because $|s|^{-p}$ is non-integrable at $s=0$).
- `work/explore2.py` had a coarse Gauss–Legendre artifact on $x \in [3, 18]$ (13 points, giving spurious $1.059$ at $\kappa=10$); discarded and replaced with uniform midpoint grid in `work/explore2b.py`.
- `work/explore2b.py` convergence check at $\kappa=10$ ($x \in [-10, 12]$): for $w = |s|/(|s|+|q|)$, $(dx, N_c) = (0.4, 12) \to 0.89271/0.87452$, $(0.25, 16) \to 0.89248/0.87425$, $(0.18, 20) \to 0.89247/0.87425$ (odd, $m_z = 0, 1$).
  - At $\kappa=10$ ($x \in [-10, 14]$, $dx=0.22$, $N_c=16$): $w \propto |s||s+Aq|$ gives odd $(0.86527, 0.82275)$, full $(0.83217, 0.82113)$.
  - At $\kappa=12.5$: $w \propto |s||s+Aq|$ gives odd $(1.04086, 0.97398)$, full $(0.98934, 0.97133)$.

## 2026-12-23T06:38Z — CMP 2010 sanity check and reflection-Schur + Feynman reduction
- `work/explore_opt_w.py` verified our $N=3$ form against Castin–Mora–Pricoupenko (2010) in $L^\pi = 1^+$ at $S = 0$ ($X_{\max} = 16$, $dx = 0.25$, $N_c = 14$):
  - $\kappa = 10.0$: $0.80298$ (2+1: $0.80196$); $\kappa = 12.5$: $0.94988$; $\kappa = 13.0$: $0.97832$; $\kappa = 13.3333$: $0.99712$; $\kappa = 13.3840$: $0.99997$; $\kappa = 13.5$: $1.00647$.
  - Matches the published numerical threshold $\alpha_c(3;1) \simeq 13.384$.
- `work/explore_radial.py`:
  - Pure radial closed-form row $h_a(X_1) + h_a(X_2)$ gives $0.62927$ at $\kappa=4.5$, $0.80493$ at $\kappa=6$, $1.02192$ at $\kappa=8$, $1.22320$ at $\kappa=10$ (insufficient for $\kappa=10$).
  - Simple 1D radial weight $1 + c_0 (b/(r^2+b))^{\mathrm{pw}}$ gave $1.15568$ at $\kappa=10$ (insufficient).
  - Axisymmetric coordinate-reflection Schur bound with harmonic-mean weight $\eta_h$ for $\eta(s,q) = |s|/(|s|+|q|)$ and $\psi(v) = \eta_h(v)^{-1}(v^2 + B)^{-3/2}$: at $\kappa = 10$, $B = 5C$, gave $\max \mathcal{R}_1 = 0.93015$, $\max \mathcal{R}_3 = 0.94492 < 1$.
- Derived the three-factor Feynman parameterization in nonsingular coordinates $(s, w) \in [0, 1]^2$ ($x = (1-w^2)s^2$, $y = (1-w^2)(1-s^2)$, $z = w^2$), proving axial dominance $\mathcal{R}_i(u) \le \Phi(|u|)$ for all $i \in \{1, 2, 3\}$ and all $u$ by convexity of $\xi^{-3/2}$ and $\xi^{-5/2}$.
- `work/check_sw.py` cross-checked $\Phi(r)$ against independent direct momentum-space `scipy.integrate.dblquad` at $\kappa = 10$, $B = C/(1-a^2) = 341/441$: agreement within $6.7 \times 10^{-15}$ at all tested $r \in \{0, 0.3, 0.5238, 1, 2, 5, 20\}$; numerical maximum $\Phi(r) \approx 0.954107$ at $r \approx 0.514$, $\Phi(0) \approx 0.935134$. Analytic tail bound at $R_0 = 100$ gives $0.93060$.
- Also checked arXiv metadata for 1609.08342, 1201.5740, and 1812.11499.
- Noted from broader prior-art check that two unrefereed preprints address the instability side ($m_c(3+1) > m_c(2+1)$): Zenodo 10.5281/zenodo.24120570 (2026-11-10, $m = 2/27$) and AIRR ARR-2026-0WZBPKXPG295QTPW (2026-12-22, $M/m = 13.4$); no prior art improves stability below $m = 2/9$. Focused on the stability milestones.

## 2026-12-23T06:45Z — Exact-integer/rational verification of Milestone 1 ($m \ge 1/10$)
- Wrote standalone zero-float `verify.py` (Python 3 standard library only: `fractions.Fraction`, `math.isqrt`, `sys`; $2^{80}$ fixed-point outward rounding; separate convexity chord majorant on $58 \times 17$ $(s, w)$ grid; `RuntimeError` checks instead of `assert`).
- Ran `python3 -I -B verify.py`:
  - $\pi \in [3.141592653589793, 3.141592653589794]$.
  - $2+1$ check: $m = 1/10 \implies [0.80194963, 0.80196868]$; $m = 0.0735 \implies [0.99991080, 0.99994077] < 1$; $m = 0.07349 \implies [1.00000705, 1.00003702] > 1$.
  - $[0, 11/21]$: 40 intervals, $\max \le 0.96772267$.
  - $[11/21, 100]$: 162 intervals (step cap $969/1000$), max pointwise $\le 0.95514091$ at $r = 11/21$, max interval $\le 0.96899997$.
  - $[100, \infty)$: tail $\le 0.93061066$ ($b_0 \le 0.802031$, $b_{t1} \le 0.128104$, $b_{t2} \le 0.000477$).
  - Overall: `PASS -- Phi(r) <= 0.96899997 < 97/100 for all r >= 0.`
- Drafted `proof.md`, `README.md`, `issue_draft.md`, and saved `check_output.txt` for Milestone 1 ($m \ge 1/10$).
