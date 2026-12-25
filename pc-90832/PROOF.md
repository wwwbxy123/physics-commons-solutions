# Finite-Temperature Antinodal Self-Energy of the Four-Copper, Twelve-Bath Impurity Model (PC-90832)

## 1. Problem Statement and Main Result

We consider the 16-orbital quantum impurity model of PC-90832 (four interacting copper $d$ sites at $r_0=(0,0)$, $r_1=(1,0)$, $r_2=(0,1)$, $r_3=(1,1)$ coupled to twelve non-interacting bath orbitals, three per plaquette momentum $K \in \{(0,0), (\pi,0), (0,\pi), (\pi,\pi)\}$):

$$H = \sum_{K,\sigma} \left[ \varepsilon_d\, d^\dagger_{K\sigma} d_{K\sigma} + \sum_{l=1}^{3} \Big( e_{Kl}\, b^\dagger_{Kl\sigma} b_{Kl\sigma} + V_{Kl}\big(d^\dagger_{K\sigma} b_{Kl\sigma} + b^\dagger_{Kl\sigma} d_{K\sigma}\big) \Big) \right] + U \sum_{i=0}^{3} n_{i\uparrow} n_{i\downarrow},$$

where $d_{K\sigma} = \frac{1}{2} \sum_{i=0}^{3} e^{-i K \cdot r_i} d_{i\sigma}$ (real orthogonal, since $e^{-i K \cdot r_i} \in \{+1,-1\}$) and $n_{i\sigma} = d^\dagger_{i\sigma} d_{i\sigma}$. All parameters for doping label $p = 0.15$ are taken in full IEEE-754 double precision from `model.json` at pinned commit `0439cbc5cc723e19439538856ab20f2d2cfd8507` ($U = 6.542908378736285$ eV, $\varepsilon_d = -5.244051361661945$ eV, chemical potential absorbed and held fixed with temperature). Following the reference code `impurity.py` (which produced `small_0.15_1.json`), we use the CODATA 2018 Boltzmann constant $k_B = 8.617333262 \times 10^{-5}$ eV/K, and we also verify sensitivity to the rounded value $8.617333 \times 10^{-5}$ eV/K written in the issue text.

At temperature $T$ ($\beta = 1/(k_B T)$) and fermionic Matsubara frequencies $\omega_n = (2n+1)\pi k_B T$, the grand-canonical quantities are

$$Z_N = \sum_{i \in \mathcal{H}_N} e^{-\beta(E_i - E_0)}, \qquad Z = \sum_{N=0}^{32} Z_N, \qquad \langle N \rangle = \frac{1}{Z} \sum_{N=0}^{32} N Z_N,$$

$$G_K(i\omega_n) = -\int_0^\beta d\tau\, e^{i\omega_n \tau} \langle d_{K\sigma}(\tau) d^\dagger_{K\sigma} \rangle = \frac{1}{Z} \sum_{i} e^{-\beta(E_i - E_0)} g_{K\sigma, i}(i\omega_n),$$

$$g_{K\sigma, i}(z) = \langle i \rvert d_{K\sigma} (z + E_i - H)^{-1} d^\dagger_{K\sigma} \lvert i \rangle + \langle i \rvert d^\dagger_{K\sigma} (z - E_i + H)^{-1} d_{K\sigma} \lvert i \rangle,$$

$$\Sigma_K(z) = G_{0,K}(z)^{-1} - G_K(z)^{-1}, \qquad G_{0,K}(z)^{-1} = z - \varepsilon_d - \sum_{l=1}^{3} \frac{V_{Kl}^2}{z - e_{Kl}},$$

$$s_n = -\mathrm{Im}\,\Sigma_{(0,\pi)}(i\omega_n), \qquad R = \frac{s_0}{s_1},$$

where $E_0$ is the global ground-state energy and $G_K$ is independent of $\sigma \in \{\uparrow,\downarrow\}$ by spin-rotation symmetry.

**Summary of main results ($p = 0.15$, $T = 200$ K, $\beta = 58.022591\text{ eV}^{-1}$, $\omega_0 = 0.05414430$ eV, $\omega_1 = 0.16243291$ eV).**

| Quantity | Estimate | Numerical error estimate | Target |
|---|---:|---:|---:|
| $s_0$ | 0.378475 eV | ±0.006815 eV (1.801%) | 3% |
| $s_1$ | 0.635753 eV | ±0.003869 eV (0.609%) | 3% |
| $R=s_0/s_1$ | 0.595318 | ±0.011819 | 0.02 |
| $\langle N\rangle$ | 19.357282 | ±0.003375 | 0.02 |

**Decision: in between, $0.50<R<0.70$.** The ground state alone at the 200 K frequencies would instead give $R=0.798016$. Its probability at 200 K is only about 20%. Resolvents from 234 low states and 15 additional states give $R=0.595168$; adding the independently sampled dynamics in the 58 selected sectors changes this to $0.595318$. The resulting asymmetric interval is $[0.583499,0.603902]$; it does not decide which side of **0.60** the answer lies on.

**Scope of the errors.** These are computational estimates for the stated finite Hamiltonian, not deterministic enclosures of all $4^{16}$ levels. The algebraic reductions, residual formula, disk propagation and conditional trace inequality below are derived explicitly. The one-body bounds are interval calculations conditional on a numerical variational upper endpoint; the dense core calculation uses a numerical eigenvalue margin. The final intervals also depend on finite-precision Lanczos, the independence model for the pseudorandom streams, empirical first-pass convergence and a model of the selected-sector sampling errors. The statistical assumptions and sensitivity checks are in Sections 5–6. We do not infer a continuous-bath result from this model.

---

## 2. Exact Algebraic and Symmetry Reductions

### Lemma 1 (Momentum-basis Hubbard interaction)
Index the four plaquette momenta by $q = q_x + 2 q_y \in \{0,1,2,3\} \cong \mathbb{Z}_2 \times \mathbb{Z}_2$, with $0 \leftrightarrow (0,0)$, $1 \leftrightarrow (\pi,0)$, $2 \leftrightarrow (0,\pi)$, $3 \leftrightarrow (\pi,\pi)$, and denote group addition by bitwise XOR $\oplus$. Define the single-spin momentum-transfer density operators

$$\rho_{p,\sigma} = \sum_{q=0}^{3} d^\dagger_{q \oplus p, \sigma} d_{q,\sigma} \qquad (p \in \{0,1,2,3\}).$$

Then each $\rho_{p,\sigma}$ is Hermitian, $\rho_{0,\sigma} = N_{d,\sigma} = \sum_{q=0}^3 d^\dagger_{q\sigma} d_{q\sigma}$, and

$$U \sum_{i=0}^{3} n_{i\uparrow} n_{i\downarrow} = \frac{U}{4} \sum_{p=0}^{3} \rho_{p,\uparrow} \rho_{p,\downarrow}.$$

*Proof.* Since $P_{q,i} = \frac{1}{2}(-1)^{q_x x_i + q_y y_i}$ is real symmetric and orthogonal ($P^2 = I_4$), $d_{i\sigma} = \frac{1}{2}\sum_q (-1)^{q \cdot r_i} d_{q\sigma}$, where $q \cdot r_i := q_x x_i + q_y y_i \bmod 2$. Substituting $q_1 = q_2 \oplus p$ gives

$$n_{i\sigma} = \frac{1}{4} \sum_{q_1, q_2} (-1)^{(q_1 \oplus q_2)\cdot r_i} d^\dagger_{q_1\sigma} d_{q_2\sigma} = \frac{1}{4} \sum_{p=0}^{3} (-1)^{p \cdot r_i} \rho_{p,\sigma}.$$

Multiplying $n_{i\uparrow}$ and $n_{i\downarrow}$ (which commute) and summing over $i$ using $\sum_{i=0}^3 (-1)^{(p \oplus p')\cdot r_i} = 4 \delta_{p,p'}$ yields $\frac{1}{4}\sum_{p=0}^3 \rho_{p,\uparrow}\rho_{p,\downarrow}$. Finally, $\rho_{p,\sigma}^\dagger = \sum_q d^\dagger_{q\sigma} d_{q\oplus p,\sigma} = \rho_{p,\sigma}$ upon relabeling $q \mapsto q \oplus p$. $\square$

In the momentum-space Fock basis for both $d_{q\sigma}$ and $b_{ql\sigma}$, the total plaquette momentum $Q = Q_\uparrow \oplus Q_\downarrow \in \mathbb{Z}_2^2$ is strictly diagonal, each $d_{q\sigma}$ hybridizes with only $n_b = 3$ bath orbitals (instead of $4 n_b = 12$ in the real-space $d$ basis), and $\rho_{p,\sigma}$ leaves all $4 n_b$ bath bits invariant and for $p\in\{1,2,3\}$ maps each 4-bit $d$ configuration to at most two configurations (zero for $N_{d,\sigma} \in \{0,4\}$, one for $N_{d,\sigma} \in \{1,3\}$, and at most two for $N_{d,\sigma} = 2$).

### Lemma 2 ($D_4$ point-group and spin-exchange decomposition)
Because $(e_{1,l}, V_{1,l}) = (e_{2,l}, V_{2,l})$ for all $l$ (checked bit-for-bit in `ed_solver.cpp`), $H$ commutes with:
1. Particle numbers $N_\uparrow$ and $N_\downarrow$ (so $N = N_\uparrow + N_\downarrow$ and $S_z = (N_\uparrow - N_\downarrow)/2$).
2. Translations $T_x, T_y$ acting as $c_{q\sigma} \mapsto (-1)^{q_x} c_{q\sigma}$ and $c_{q\sigma} \mapsto (-1)^{q_y} c_{q\sigma}$, and diagonal reflection $\sigma_d$ swapping $r=(x,y) \mapsto (y,x)$, i.e. swapping orbital labels $q=1 \leftrightarrow q=2$ and fixing $q=0,3$. Together these generate $D_4 = (\mathbb{Z}_2 \times \mathbb{Z}_2) \rtimes \mathbb{Z}_2$ of order 8, with four 1D irreducible representations ($Q=0, \sigma_d = \pm 1$ and $Q=3, \sigma_d = \pm 1$, each of multiplicity 1) and one 2D irreducible representation $E$ spanned by $Q=2$ and $Q=1 = \sigma_d(Q=2)$ (multiplicity 2).
3. On $N_\uparrow = N_\downarrow = n$, the tensor-factor swap $\mathcal{T}(\lvert u \rangle \otimes \lvert d \rangle) = \lvert d \rangle \otimes \lvert u \rangle$ (with the convention that all $\uparrow$ creation operators precede all $\downarrow$ creation operators). Specifically, $\mathcal{T} = e^{i\pi S_y}$ on $\mathcal{H}_{n,n}$, so $\mathcal{T} \lvert S, S_z=0 \rangle = (-1)^S \lvert S, S_z=0 \rangle$.

*Proof of (3).* Under $e^{i\pi S_y}$, $c^\dagger_{a\uparrow} \mapsto -c^\dagger_{a\downarrow}$ and $c^\dagger_{a\downarrow} \mapsto +c^\dagger_{a\uparrow}$ (since $S_y = \frac{1}{2i}\sum_a (c^\dagger_{a\uparrow} c_{a\downarrow} - c^\dagger_{a\downarrow} c_{a\uparrow})$). Acting on $(c^\dagger_{a_1\uparrow}\cdots c^\dagger_{a_n\uparrow})(c^\dagger_{b_1\downarrow}\cdots c^\dagger_{b_n\downarrow})\lvert 0\rangle$ produces $(-1)^n (c^\dagger_{a_1\downarrow}\cdots c^\dagger_{a_n\downarrow})(c^\dagger_{b_1\uparrow}\cdots c^\dagger_{b_n\uparrow})\lvert 0\rangle$. Moving the $n$ operators of spin $\uparrow$ past the $n$ operators of spin $\downarrow$ gives $(-1)^{n^2} = (-1)^n$, and $(-1)^n (-1)^n = +1$, leaving $\lvert d \rangle \otimes \lvert u \rangle$. Since $e^{i\pi S_y}$ is a spin rotation, it commutes with $H$ and $D_4$, and on the $S_z = 0$ state of a spin-$S$ multiplet its eigenvalue is $d^S_{0,0}(\pi) = (-1)^S$. $\square$

For each single-spin occupation $n$, we partition the $\binom{L}{n}$ Fock states into six orthonormal subspaces $c \in \{0_+, 0_-, 3_+, 3_-, 1, 2\}$: the $\sigma_d = \pm 1$ eigenbases of $q=0$ and $q=3$ (accounting for the exact fermionic permutation sign $s(m) \in \{+1,-1\}$ of $\sigma_d \lvert m \rangle = s(m) \lvert m' \rangle$), the sorted $q=1$ Fock states $\lvert 4, i \rangle$, and $\lvert 5, i \rangle := \sigma_d \lvert 4, i \rangle$. Every two-spin sector $(N_\uparrow, N_\downarrow, \mathrm{irrep}, t)$ (with $N_\uparrow \ge N_\downarrow$, $\mathrm{irrep} \in \{0,1,2,3,4\}$, and $t \in \{+1,-1\}$ when $N_\uparrow = N_\downarrow$, else $t = 0$) is packed isometrically into independent rectangular, symmetric, or antisymmetric matrix blocks. In particular, for the $Q=3$ pair $(4,5)$ with $\sigma_d = s \in \{+1,-1\}$, $\Psi^{(4,5)} = B/\sqrt{2}$ and $\Psi^{(5,4)} = s B/\sqrt{2}$, so $\mathcal{T}\Psi = t\Psi$ becomes $B^T = (s t) B$. On every symmetric/antisymmetric block, $T_\uparrow = T_\downarrow$ (including $T_4 = T_5$), so $T_\uparrow B + B T_\downarrow^T = Y \pm Y^T$ with $Y = T_\uparrow B$. Moreover, for $\mathrm{irrep} \in \{0,1,2,3\}$ and $c_\uparrow, c_\downarrow \in \{0,1,2,3\}$, $\sigma_d(\rho_{1,\uparrow}\rho_{1,\downarrow})\sigma_d = \rho_{2,\uparrow}\rho_{2,\downarrow}$ yields identical $p=1$ and $p=2$ contributions, so $p=1$ is doubled and $p=2$ is skipped. For $L=16$, the active sector $(10,9)$ with $\mathrm{irrep}=4$ has dimension $22{,}902{,}880$ (183.2 MB/vector), and the ground-state sector $(10,10)$, $\mathrm{irrep}=1$, $t=+1$ has dimension $4{,}008{,}632$ (32.1 MB/vector), down from $64{,}128{,}064$. The larger $(9,8)$ doublet block has dimension $36{,}808{,}200$.

For the antinodal Green's function $G_{(0,\pi)}$:
- If $\lvert i \rangle$ is a $\sigma_d$ eigenstate ($\mathrm{irrep} \in \{0,1,2,3\}$), then $g_{(0,\pi), i}(z) = g_{(\pi,0), i}(z)$.
- If $\lvert i \rangle$ is in $\mathrm{irrep}=4$ ($Q=2$), its degenerate partner is $\sigma_d \lvert i \rangle$ ($Q=1$), and $g_{(0,\pi), \sigma_d i}(z) = g_{(\pi,0), i}(z)$, so the doublet sum is $g_{(0,\pi), i}(z) + g_{(\pi,0), i}(z)$.
- Any intermediate state with $N'_\uparrow < N'_\downarrow$ is mapped unitarily to $(N'_\downarrow, N'_\uparrow)$ by $\mathcal{T}$, and any intermediate state with $Q' = 1$ is mapped unitarily to $Q' = 2$ by $\sigma_d$; both commute with $H$ and preserve all inner products.

### Lemma 3 ($SU(2)$ multiplet reduction and $S_z$ monotonicity)
Because $H$ is $SU(2)$ spin-rotation invariant:
1. For every $N$ and every $m \ge 0$ (with $m \in \mathbb{Z}$ for even $N$, $m \in \mathbb{Z}+\frac{1}{2}$ for odd $N$), $S_-$ maps $\mathcal{H}_{N, S_z = m+1}$ injectively into $\mathcal{H}_{N, S_z = m}$ while commuting with $H$ and $D_4$. Hence $E_{\min}(N, m) \le E_{\min}(N, m+1)$ and $Z_{N, m+1} \le Z_{N, m}$ (also block-by-block in every $D_4$ irrep). In particular, setting $m_0 = 0$ (even $N$) or $m_0 = 1/2$ (odd $N$),
   $$Z_N = \sum_{S_z} Z_{N, S_z} \le \big(\min(N, 2L - N) + 1\big)\, Z_{N, m_0}.$$
2. Every spin-$S$ multiplet $\{\lvert \alpha, S, M \rangle\}_{M=-S}^{S}$ of energy $E_\alpha$ has a unique representative in $S_z = m_0$, with $\langle \mathbf{S}^2 \rangle = S(S+1) = m_0(m_0+1) + \lVert S_+ \lvert \alpha, S, m_0 \rangle \rVert_2^2$.
3. The spin-averaged resolvent operator $\bar{O}_K(z; E) = \frac{1}{2}\sum_{\sigma \in \{\uparrow,\downarrow\}} \big[ d_{K\sigma}(z + E - H)^{-1} d^\dagger_{K\sigma} + d^\dagger_{K\sigma}(z - E + H)^{-1} d_{K\sigma} \big]$ is an $SU(2)$ scalar. By Schur's lemma, its expectation value is independent of $M \in \{-S,\dots,S\}$, so
   $$\sum_{M=-S}^{S} g_{K\uparrow, (\alpha, S, M)}(z) = (2S+1)\, \langle \alpha, S, m_0 \rvert \bar{O}_K(z; E_\alpha) \lvert \alpha, S, m_0 \rangle.$$
   For $m_0 = 0$ ($N$ even), $\mathcal{T} = e^{i\pi S_y}$ further gives $g_{K\uparrow} = g_{K\downarrow}$, so only $\sigma = \uparrow$ is needed. The same holds for the Bulla correlator $F_K(z)$ of Lemma 4, because $f_{i\sigma} := d_{i\sigma} n_{i\bar\sigma} = d_{i\sigma}(n_i - 1)$ (using $d_{i\sigma} n_{i\sigma} = d_{i\sigma}$) is the product of a spin-$1/2$ doublet and the $SU(2)$ scalar $n_i - 1$.

*Proof.* (1) and (2) follow from the standard $SU(2)$ ladder identity $S_- S_+ = \mathbf{S}^2 - S_z(S_z+1)$ and $S_+ S_- = \mathbf{S}^2 - S_z(S_z-1) \ge (m+1)(m+2) - (m+1)m = 2(m+1) > 0$ on $\mathcal{H}_{N, m+1}$. For (3), $e^{i\pi S_y}$ preserves the multiplet and exchanges $\uparrow \leftrightarrow \downarrow$, so $\sum_M g_{K\uparrow, M} = \sum_M \frac{1}{2}(g_{K\uparrow, M} + g_{K\downarrow, M})$. Since $(d^\dagger_{K\uparrow}, d^\dagger_{K\downarrow})$ transforms in the fundamental representation of $SU(2)$, $(d_{K\uparrow}, d_{K\downarrow})$ in its conjugate, and $(z \pm (E - H))^{-1}$ commutes with $SU(2)$, $\bar{O}_K(z; E)$ commutes with $SU(2)$ and is therefore a scalar multiple of the identity on each irreducible spin-$S$ multiplet. $\square$

In our computation we verify $\lvert \langle \mathbf{S}^2 \rangle - S(S+1) \rvert$ for every kept eigenstate in $S_z = m_0$, independently cross-check every $S \ge m$ eigenvalue below the cutoff in the higher-$S_z$ sectors $(N_\uparrow, N_\downarrow)$ of $N = 16,\dots,23$, and directly verify the Wigner-Eckart equality of $g_{(0,\pi)}(i\omega_n)$ between $M=0$ and $M=+1$ on the lowest $N=20$ triplet.

---

## 3. Equation-of-Motion Self-Energy and Rigorous Error Bounds

### Lemma 4 (Equation of motion and bath-current cancellation)
Define $f_{K\sigma} = \frac{1}{2}\sum_{i=0}^3 (-1)^{K \cdot r_i} d_{i\sigma} n_{i\bar\sigma} = \frac{1}{4}\sum_{p=0}^3 d_{K\oplus p, \sigma} \rho_{p, \bar\sigma}$. For any two eigenstates $\lvert i \rangle, \lvert j \rangle$ of $H$ (with $H\lvert i \rangle = E_i \lvert i \rangle$) and any $z \in \mathbb{C} \setminus \mathbb{R}$, set

$$g_{ij}(z) = \langle i \rvert d_{K\sigma} (z + E_i - H)^{-1} d^\dagger_{K\sigma} \lvert j \rangle + \langle i \rvert d^\dagger_{K\sigma} (z - E_i + H)^{-1} d_{K\sigma} \lvert j \rangle,$$

$$f_{ij}(z) = \langle i \rvert f_{K\sigma} (z + E_i - H)^{-1} d^\dagger_{K\sigma} \lvert j \rangle + \langle i \rvert f^\dagger_{K\sigma} (z - E_i + H)^{-1} d_{K\sigma} \lvert j \rangle.$$

Then

$$G_{0,K}(z)^{-1}\,g_{ij}(z)=\langle i \vert j\rangle+U f_{ij}(z)+\sum_l\frac{E_j-E_i}{z-e_{Kl}}\langle i\rvert n_{b,Kl\sigma}\lvert j\rangle,$$

where $n_{b,Kl\sigma}=b^\dagger_{Kl\sigma}b_{Kl\sigma}$. The last term vanishes for $i=j$. In a real eigenbasis it also vanishes upon summing with symmetric real coefficients $c_i c_j$: the matrix elements of each bath occupation are real symmetric while $E_j-E_i$ is antisymmetric. This is a statement about the **sum**, not its individual off-diagonal entries.

Consequently, for any weighted average $G_K(z) = \sum_i p_i g_{ii}(z)$ and $F_K(z) = \sum_i p_i f_{ii}(z)$ with $\sum_i p_i = 1$ (grand-canonical, canonical, or any Boltzmann-truncated subset of eigenstates), and for an exact normalized real symmetric LTLM contraction whenever $G_K(z)\ne0$,

$$\Sigma_K(z) = G_{0,K}(z)^{-1} - \frac{1}{G_K(z)} = \frac{U F_K(z)}{G_K(z)}.$$

Moreover, the high-frequency sum rules $\{d_{K\sigma}, d^\dagger_{K\sigma}\} = 1$ and $\{f_{K\sigma}, d^\dagger_{K\sigma}\} = \frac{1}{4} N_{d,\bar\sigma}$ hold identically.

*Proof.* Direct commutation gives $[d_{K\sigma}, H] = \varepsilon_d d_{K\sigma} + \sum_l V_{Kl} b_{Kl\sigma} + U f_{K\sigma}$ and $[b_{Kl\sigma}, H] = e_{Kl} b_{Kl\sigma} + V_{Kl} d_{K\sigma}$, and taking adjoints gives $[H, d^\dagger_{K\sigma}] = \varepsilon_d d^\dagger_{K\sigma} + \sum_l V_{Kl} b^\dagger_{Kl\sigma} + U f^\dagger_{K\sigma}$ and $[H, b^\dagger_{Kl\sigma}] = e_{Kl} b^\dagger_{Kl\sigma} + V_{Kl} d^\dagger_{K\sigma}$. Using $\langle i \rvert [A, H] = \langle i \rvert A (H - E_i)$ and $(H - E_i)(z + E_i - H)^{-1} = -I + z(z + E_i - H)^{-1}$, together with $\langle i \rvert [H, A^\dagger] = \langle i \rvert A^\dagger (E_i - H)$ and $(E_i - H)(z - E_i + H)^{-1} = -I + z(z - E_i + H)^{-1}$, the left operators produce the boundary matrix element of $A d^\dagger + A^\dagger d$, with $d=d_{K\sigma}$. For $A=d$ this is the identity. For $A=b=b_{Kl\sigma}$, however, it is **not** an anticommutator: $b d^\dagger+b^\dagger d=b^\dagger d-d^\dagger b$. Multiplication by $V_{Kl}$ gives $[n_{b,Kl\sigma},H]$. Denote the two-resolvent expression with $b,b^\dagger$ as the left operators by $b_{l,ij}(z)$. Then

$$(z-e_{Kl})V_{Kl} b_{l,ij}(z)=V_{Kl}^2 g_{ij}(z)+(E_j-E_i)\langle i\rvert n_{b,Kl\sigma}\lvert j\rangle.$$

Substitution in $(z-\varepsilon_d)g_{ij}(z)-\sum_l V_{Kl} b_{l,ij}(z)-U f_{ij}(z)=\langle i\vert j\rangle$ proves the claim without dividing by a hybridization. Finally, $\{f_{K\sigma}, d^\dagger_{K\sigma}\} = \frac{1}{4}\sum_{i,j} (-1)^{K\cdot(r_i - r_j)} \{d_{i\sigma}, d^\dagger_{j\sigma}\} n_{i\bar\sigma} = \frac{1}{4}\sum_i n_{i\bar\sigma} = \frac{1}{4} N_{d,\bar\sigma}$. $\square$

This gives a version of the standard impurity equation-of-motion estimator (Bulla, Hewson, and Pruschke, 1998) to provide a zero-extra-matvec consistency check on dynamical Lanczos convergence and on $f_{K\sigma}$: recording $c_{f,j} = \langle u_f \vert v_j \rangle$ alongside the Lanczos chain started from $v_0 = u_d / \lVert u_d \rVert_2$ produces $F_K$ directly.

### Lemma 5 (A posteriori Lanczos resolvent bound without orthogonality)
Let $H$ be real symmetric, $v_0$ a unit vector, and suppose $M$ steps of the three-term Lanczos recurrence produce unit vectors $V_M = [v_0, \dots, v_{M-1}]$, $v_M$, a real symmetric tridiagonal matrix $T_M$, and $\beta_M \ge 0$ satisfying $H V_M = V_M T_M + \beta_M v_M e_{M-1}^T$ (up to floating-point rounding $O(\varepsilon_{\mathrm{mach}} \lVert H \rVert_2)$). For any $z \in \mathbb{C} \setminus \mathbb{R}$, let $y = (z I_M - T_M)^{-1} e_0$ and $x_M = V_M y$. Then for every vector $u$, setting $c_j = \langle u \vert v_j \rangle$,

$$\left\lvert \langle u \rvert (z I - H)^{-1} \lvert v_0 \rangle - \sum_{j=0}^{M-1} c_j y_j \right\rvert \le \frac{\lVert u \rVert_2\, \beta_M \lvert y_{M-1} \rvert}{\lvert \mathrm{Im}\, z \rvert}.$$

*Proof.* Multiplying $(z I - H) V_M = V_M (z I_M - T_M) - \beta_M v_M e_{M-1}^T$ on the right by $y$ gives $(z I - H) x_M = v_0 - \beta_M y_{M-1} v_M$. Applying $(z I - H)^{-1}$, using $\lVert (z I - H)^{-1} \rVert_2 \le 1/\lvert \mathrm{Im}\, z \rvert$ (since $H$ is Hermitian) and $\lVert v_M \rVert_2 = 1$, and taking the inner product with $u$ via Cauchy-Schwarz yields the bound. Crucially, global mutual orthogonality of $V_M$ is not required; recording $c_{d,j} = \langle v_0 \vert v_j \rangle$ evaluates the exact FOM inner product $\langle v_0 \vert x_M \rangle$ even after loss of orthogonality, and we also report the standard continued-fraction value $y_0$ for comparison. $\square$

### Lemma 6 (Exact Herglotz/CAR disk bound and Möbius image for an omitted tail)
For any $\omega > 0$, let $D(\omega) = \{ w \in \mathbb{C} : \lvert w + \frac{i}{2\omega} \rvert \le \frac{1}{2\omega} \}$.
1. For every normalized eigenstate $\lvert i \rangle$ of $H$, $g_{K\sigma, i}(i\omega) \in D(\omega)$.
2. Suppose $G(i\omega) = (1 - \epsilon) G_{\mathrm{ex}}(i\omega) + \epsilon G_{\mathrm{tail}}(i\omega)$ with $G_{\mathrm{ex}}(i\omega), G_{\mathrm{tail}}(i\omega) \in D(\omega)$ and $0 \le \epsilon \le \epsilon_{\mathrm{hi}} \le 1$, and suppose $\lvert G_{\mathrm{ex}}(i\omega) - \hat{G}_{\mathrm{ex}}(i\omega) \rvert \le \delta_g$. Then $G(i\omega)$ lies in the closed disk $\overline{B}(c, r)$ with
   $$c = (1 - \epsilon_{\mathrm{hi}}) \hat{G}_{\mathrm{ex}}(i\omega) - \frac{i\,\epsilon_{\mathrm{hi}}}{2\omega}, \qquad r = (1 - \epsilon_{\mathrm{hi}}) \delta_g + \frac{\epsilon_{\mathrm{hi}}}{2\omega}.$$
3. Whenever $\lvert c \rvert > r$, the image of $\overline{B}(c, r)$ under $w \mapsto 1/w$ is the exact closed disk $\overline{B}\big(c^* / (\lvert c \rvert^2 - r^2),\, r / (\lvert c \rvert^2 - r^2)\big)$, so $s = -\mathrm{Im}\,(G_0^{-1} - 1/G)$ satisfies
   $$s \in \left[ -\mathrm{Im}\,G_0^{-1} + \frac{-\mathrm{Im}\,c - r}{\lvert c \rvert^2 - r^2},\; -\mathrm{Im}\,G_0^{-1} + \frac{-\mathrm{Im}\,c + r}{\lvert c \rvert^2 - r^2} \right].$$

*Proof.* (1) For every $x \in \mathbb{R}$, $\lvert (i\omega - x)^{-1} + i/(2\omega) \rvert = \lvert (\omega - ix) / (2\omega(i\omega - x)) \rvert = 1/(2\omega)$. By the Lehmann representation and $\{d_{K\sigma}, d^\dagger_{K\sigma}\} = 1$, $g_{K\sigma, i}(i\omega)$ is a convex combination of points $(i\omega - x)^{-1}$ on $\partial D(\omega)$, hence lies in the convex disk $D(\omega)$. (2) For any $\epsilon \in [0, \epsilon_{\mathrm{hi}}]$, if $\epsilon_{\mathrm{hi}} > 0$ write $(1-\epsilon) G_{\mathrm{ex}} + \epsilon G_{\mathrm{tail}} = (1-\epsilon_{\mathrm{hi}}) G_{\mathrm{ex}} + \epsilon_{\mathrm{hi}} \tilde{w}$ with $\tilde{w} = \frac{\epsilon_{\mathrm{hi}}-\epsilon}{\epsilon_{\mathrm{hi}}} G_{\mathrm{ex}} + \frac{\epsilon}{\epsilon_{\mathrm{hi}}} G_{\mathrm{tail}} \in D(\omega)$ by convexity of $D(\omega)$; the triangle inequality with $\lvert G_{\mathrm{ex}} - \hat{G}_{\mathrm{ex}} \rvert \le \delta_g$ gives $\lvert G - c \rvert \le r$. (3) For $u = 1/w$, $\lvert w - c \rvert^2 \le r^2$ is equivalent to $1 - 2\,\mathrm{Re}(c u) + (\lvert c \rvert^2 - r^2)\lvert u \rvert^2 \le 0$; completing the square after dividing by $d = \lvert c \rvert^2 - r^2 > 0$ yields $\lvert u - c^*/d \rvert^2 \le r^2 / d^2$. Since $\mathrm{Im}(c^*) = -\mathrm{Im}(c)$, the stated interval for $s = -\mathrm{Im}\,G_0^{-1} + \mathrm{Im}(1/G)$ follows. $\square$

### Lemma 7 (Operator-inequality upper bounds on extreme particle-number sectors)
If $H \ge A$ as self-adjoint operators preserving $\mathcal{H}_{N_\uparrow, N_\downarrow}$, then by the Courant-Fischer min-max theorem $\lambda_k(H) \ge \lambda_k(A)$ for every $k$, so $\mathrm{Tr}_{N_\uparrow, N_\downarrow}(e^{-\beta(H - E_0)}) \le \mathrm{Tr}_{N_\uparrow, N_\downarrow}(e^{-\beta(A - E_0)})$.
1. *One-body bound.* For every $\lambda \in [0, 1]$, since $n_{i\uparrow} n_{i\downarrow} \ge 0$ and $(1 - n_{i\uparrow})(1 - n_{i\downarrow}) \ge 0$, we have $n_{i\uparrow} n_{i\downarrow} \ge \lambda(n_{i\uparrow} + n_{i\downarrow} - 1)$. Summing over $i = 0,1,2,3$ gives $H \ge H_1(\varepsilon_d + \lambda U) - 4 \lambda U$, where $H_1(\tilde\varepsilon_d)$ is non-interacting and splits into four $4 \times 4$ blocks (one per $K$). Its canonical trace is the product of elementary symmetric polynomials $e_{N_\uparrow}(e^{-\beta \eta_a}) e_{N_\downarrow}(e^{-\beta \eta_a})$ of the 16 single-particle eigenvalues $\eta_a(\lambda)$.
2. *Core-bath decoupling bound.* For each low-energy bath mode $(K, l)$ ($l \in \{2,3\}$, 0-based indices $1,2$), spin $\sigma$, and any $\alpha_{Kl} > 0$, expanding $A^\dagger A \ge 0$ for $A = \sqrt{\alpha_{Kl}}\, d_{K\sigma} + \frac{V_{Kl}}{\sqrt{\alpha_{Kl}}}\, b_{Kl\sigma}$ and $B^\dagger B \ge 0$ for $B = \sqrt{\alpha_{Kl}}\, d^\dagger_{K\sigma} - \frac{V_{Kl}}{\sqrt{\alpha_{Kl}}}\, b^\dagger_{Kl\sigma}$ (using $-d b^\dagger - b d^\dagger = d^\dagger b + b^\dagger d$) yields
   $$V_{Kl}(d^\dagger_{K\sigma} b_{Kl\sigma} + b^\dagger_{Kl\sigma} d_{K\sigma}) \ge -\alpha_{Kl} n_{d,K\sigma} - \frac{V_{Kl}^2}{\alpha_{Kl}} n_{b,Kl\sigma},$$
   $$V_{Kl}(d^\dagger_{K\sigma} b_{Kl\sigma} + b^\dagger_{Kl\sigma} d_{K\sigma}) \ge -\alpha_{Kl}(1 - n_{d,K\sigma}) - \frac{V_{Kl}^2}{\alpha_{Kl}}(1 - n_{b,Kl\sigma}).$$
   This decouples $H$ into a modified 8-orbital interacting core ($d_K$ plus the deep $l=1$ bath levels) and 8 non-interacting low-energy bath levels, bounding $Z_{N_\uparrow, N_\downarrow}$ by a discrete convolution over $N_{\mathrm{core},\sigma} + N_{\mathrm{bath},\sigma} = N_\sigma$.

In `verify.py` we use the computed ground-state Rayleigh quotient plus $10^{-9}$ eV as an upper endpoint. Conditional on that endpoint and the binary64 input parameters, bound (1) is certified in `python-flint` `arb` interval arithmetic (50 decimal digits, enclosing all four eigenvalues of each $4\times 4$ block by four pairwise-disjoint residual intervals $[e_j - r_j, e_j + r_j]$ with $r_j = \lVert h_K v_j - e_j v_j \rVert_2 / \lVert v_j \rVert_2$), eliminating $N \le 7$ ($\log_{10} Z_7 < -86.8$) and $N \ge 28$ ($\log_{10} Z_{28} < -12.2$). Bound (2) is evaluated by floating-point $Q$-block dense diagonalization of the 8-orbital decoupled core (maximum block dimension $1252=22^2+3\cdot16^2$ for $(4,4)$ at $Q=0$, checked during assembly, particle form with $\alpha_{Kl} = c \lvert V_{Kl} \rvert$, $c \in \{0.5, 1.0\}$, with a conservative $-10^{-8}$ eV backward-error shift on every eigenvalue), eliminating $N = 8, 9, 10$ ($\log_{10} Z_8 < -78.2$, $\log_{10} Z_9 < -43.4$, $\log_{10} Z_{10} < -15.7$).

### Lemma 8 (Deflated FTLM and LTLM traces in the converged limit)
Let $P_\alpha = \sum_{i=1}^{k_\alpha} \lvert i \rangle \langle i \rvert$ be the orthogonal projector onto the $k_\alpha$ converged low-lying eigenstates of sector $\mathcal{H}_\alpha$ (dimension $D_\alpha$), and $Q_\alpha = I - P_\alpha$ (rank $D_{\mathrm{rem}} = D_\alpha - k_\alpha$). For $g \sim \mathcal{N}(0, I_{D_\alpha})$, set $g_\perp = Q_\alpha g$ and $\hat{g} = g_\perp / \lVert g_\perp \rVert_2$. Because $\hat{g}$ is uniformly distributed on the unit sphere of $\mathrm{ran}(Q_\alpha)$, $\mathbb{E}[D_{\mathrm{rem}}\, \hat{g} \hat{g}^T] = Q_\alpha$ (and $\mathbb{E}[g_\perp g_\perp^T] = Q_\alpha$). Hence:
1. $Z_{\alpha, \mathrm{tail}} = \mathrm{Tr}(Q_\alpha e^{-\beta(H - E_0)} Q_\alpha) = \mathbb{E}[D_{\mathrm{rem}}\, \hat{g}^T e^{-\beta(Q_\alpha H Q_\alpha - E_0)} \hat{g}]$, with Gaussian-estimator variance $2 \sum_{i > k_\alpha} e^{-2\beta(E_i - E_0)} \le 2 e^{-\beta(E_{k_\alpha+1} - E_0)} Z_{\alpha,\mathrm{tail}}$.
2. Defining $\lvert w_\beta \rangle = e^{-\beta(H - E_0)/2} g_\perp$ and the fixed matrix $M_{ij}(z) = e^{-\beta(E_i + E_j - 2E_0)/2} g_{ij}(z)$ on $\mathrm{ran}(Q_\alpha)$ (with $g_{ij}$ from Lemma 4), $\mathbb{E}[g_\perp^T M(z) g_\perp] = \sum_{i > k_\alpha} e^{-\beta(E_i - E_0)} g_{ii}(z)$. Expanding the left factor $\lvert w_\beta \rangle = \sum_m a_m \lvert \phi_m \rangle$ in the $M_1$-step Lanczos Ritz pairs $(\epsilon_m, \lvert \phi_m \rangle)$ of $Q_\alpha H Q_\alpha$ (retaining only $\lvert a_m \rvert > w_{\mathrm{cut}} \lVert w_\beta \rVert_2$ and grouping near-degenerate Ritz values into $K$ bins of representative energy $\epsilon_b$ with $\lvert \psi_b \rangle = \sum_{m \in b} a_m \lvert \phi_m \rangle$) requires only **one** second Lanczos run of $M_2$ steps from $d^\dagger_{K\sigma} \lvert w_\beta \rangle$ (and one from $d_{K\sigma} \lvert w_\beta \rangle$), recording the overlaps $\langle d^{(\dagger)}_{K\sigma} \psi_b \vert \tilde{v}_l \rangle$ (and optionally $\langle f^{(\dagger)}_{K\sigma} \psi_b \vert \tilde{v}_l \rangle$ for Bulla EOM). With exact resolvents, no dropped amplitudes, no binning and a complete first Krylov projection on the cyclic space, the symmetric **real** contraction of Lemma 4 cancels the off-diagonal current term. In the calculation the thermal ket retains all Ritz amplitudes but the left bra omits some. In an orthonormal Ritz basis the discarded norm relative to the full norm is $\sqrt{\mathrm{drop\_frac}}$, so the resulting error can be first order in that quantity. Neither this truncation, Ritz-energy errors, finite second chains nor grouping guarantees a sample-wise identity. We measure the discrepancies, do not use them as acceptance thresholds, and include a separate first-pass allowance. The trace statement concerns the expectations of the numerator and denominator **separately**, not unbiasedness of a ratio or of finite Lanczos.

### Lemma 9 (Selection-independent one-sided trace limit)

A small sample of positive trace estimates can be very skewed. In particular, the lower-ranked sectors selected by the *same* noisy estimates need not have small total weight. We freeze the design, then use fresh draws to estimate their sum. This lemma gives a finite-sample upper confidence limit for this sum, conditional on the pilot, under ideal independent isotropic sampling. It does **not** give a confidence level for the entire self-energy calculation.

Consider one stratum of sectors with a common even number $r$ of independent draws per sector. Absorb multiplicities, including any spin upper-bound copies, into each positive semidefinite thermal matrix $A_s$. Let $\mu_s=\mathrm{Tr}(A_s)$, $M=\sum_s\mu_s$, and let $Y$ be the sum of the stratum's spherical trace averages. Fix nonnegative floors $q_s\le\mu_s$ before drawing these vectors. We use at most the 20 largest single-state variational floors per stratum, setting very small entries (below or equal to $10^{-4}$ times the sum of those top entries) to zero as well. Order the floors descending. With $X_j$ independent $\chi_r^2/r$ variates, define

$$V(M) = (M-\textstyle\sum_{j>1}q_j)X_1 + \sum_{j>1} q_j X_j.$$

If all floors are zero use $M X_1$. For any $y>0$ and fixed $h>1$,

$$\Pr(Y\le y) \le \frac{\mathbb E[(h y - V(M))_+]}{(h-1)y}.$$

*Proof.* Conditional on its direction, a real standard Gaussian has independent squared radius with mean equal to the dimension. Jensen's inequality therefore bounds the expectation of any convex function of the spherical estimator by that of its Gaussian counterpart. In an eigenbasis the latter is a weighted sum of independent $\chi_r^2/r$ variates with coefficients the eigenvalues, by independence over all sectors, draws and coordinates. Within a sector the convex expectation is no larger if the full weight $\mu_s$ is put on a single variate (apply Jensen with probabilities proportional to eigenvalues, conditioning on the other sectors). Now the coefficient vector has entries at least $q_s$ and sum $M$. Any allocation of the excess $M-\sum_s q_s$ is a convex combination of the allocations putting it all in one sector. The largest convex expectation occurs by putting it on the largest floor: for two coefficients with fixed sum the expectation is symmetric under interchange and convex, hence increases as they become more unequal. Apply this to the function $x\mapsto(h y-x)_+$ and use $(h y-Y)_+\ge(h-1)y$ when $Y\le y$. This also shows why removing some floors can only weaken the bound. $\square$

For a fixed stratum failure probability $\alpha$, the displayed right side is nondecreasing in $y$ and nonincreasing in $M$. Invert it at the observed upper estimate of $Y$ to obtain an upper limit on $M$, never smaller than $\sum q_j$ or the observation. The probability of exceeding that limit is at most $\alpha$ by the preceding lower-tail inequality. In `uncertainty.py` each term $aX_j$ is the sum of $r/2$ independent exponentials of rate $r/(2a)$. The sum of these waiting times is the absorption time of a serial chain with those rates. The last column of the matrix exponential integrates the absorption probability from zero to $hy$, giving the numerator. Rescaling by $y$ makes this a short calculation. The choices $(r,h,\alpha)$ are $(4,1.5,0.003)$, $(6,1.5,0.003)$, $(8,1.15,0.009)$ and $(12,1.15,0.010)$. The sum of the four limits has at least 97.5% one-sided coverage by the union bound under the stated assumptions; no fitted effective rank or Gaussian approximation for the tail is needed.

**Numerical inputs to the lemma.** A lowest pilot Ritz value $e$ for the projected Hamiltonian is variational: the sector contains at least one Boltzmann term no smaller than $\exp[-\beta(e-E_0)]$. We use this quantity times the sector multiplicity as a floor, not the noisy pilot estimate. For the new spin sectors we take zero floors. With exact Lanczos, Gaussian quadrature of $\exp[-\beta(x-E_0)]$ is a lower estimate of a trace sample, whereas the left Gauss–Radau rule is an upper estimate. Indeed, Hermite interpolation at the $m$ Gaussian nodes leaves a remainder of the sign of the positive $2m$-th derivative times a squared polynomial. For Radau with $m$ interior nodes and left endpoint $L$, the remainder has the sign of the negative $(2m+1)$-st derivative times $(x-L)$ and a squared polynomial. The Gaussian rule matches moments through degree $2m-1$ and the extended tridiagonal through $2m$ (a walk from entry 1 to the appended node and back needs $2m$ edges and does not encounter its diagonal). Choosing the appended diagonal $L+\beta_m^2[(T_m-LI)^{-1}]_{mm}$ puts a node at $L$ by the Schur complement. The confidence calculation uses the larger of the two numerical rules per sample. We assume $L=E_0-0.1$ meV is below the spectrum, based on the ground-state and sector checks; the adopted $E_0$ here is the computed one. These quadrature and projected Ritz arguments are exact-arithmetic statements. The floating-point chains, variational floors, numerical root inversions and pseudorandom streams are not interval-certified. The reported quadrature differences and reorthogonalization checks test the numerical use of the lemma.

---

## 4. Numerical Algorithm and Validation (Tests 1 and 2, Independent Cross-Checks)

Our primary solver `ed_solver.cpp` is self-contained C++17/OpenMP (double precision, no `-ffast-math`, no external libraries). All parallel dot products use 64 fixed chunks summed serially, and random vectors use `SplitMix64` with explicit Box-Muller, so reduction order does not depend on thread count (wall times, builds and machines can differ). Low-lying eigenpairs are computed by thick-restart Lanczos (TRLan; Wu and Simon, 2000) with conservative partial reorthogonalization (threshold $\eta = 10^{-10}$, Simon's two-step rule) and adaptive DGKS classical Gram-Schmidt, followed by explicit verification of $\lVert H v_i - E_i v_i \rVert_2$ and mutual orthogonality.

To guard against any bug in the momentum-basis interaction or symmetry packing, we also wrote a completely independent solver `realspace_check.cpp` implementing the real-space $d$-orbital basis of `impurity.py` (diagonal $U \sum_i n_{i\uparrow} n_{i\downarrow}$, no $\rho_p$, no $D_4$, no $\mathcal{T}$, no $SU(2)$).

`verify.py` runs live checks and recomputes quantities from stored chains as distinguished below. `check_output.txt` is its stdout. The auxiliary hybrid $L=8$ table is a saved diagnostic; the deterministic $L=8$ test and single-sector LTLM spot check run live.

- **Off-diagonal equation of motion.** In the two-orbital regression in `verify.py` the off-diagonal correction has magnitude 2.06737; the full identity holds to $4.29\times10^{-15}$ and the symmetric contraction vanishes to $1.94\times10^{-15}$.
- **Exact $L = 4$ algebraic identities (Lemmas 1 and 4):** $\max\lvert U_{\mathrm{real}} - U_{\mathrm{mom}}\rvert = 0$, $\max\lvert \rho_p - \rho_p^T\rvert = 0$, $\max\lvert f_{\mathrm{real}} - f_{\mathrm{mom}}\rvert = 0$, and $\max\lvert \{f_{K\uparrow}, d^\dagger_{K\uparrow}\} - \frac{1}{4}N_{d\downarrow}\rvert = 0$.
- **Test (1) — exact $L = 8$ ED (`small_0.15_1.json`, 200/400/800 K, all 4 momenta):** $\lvert \Delta E_0\rvert = 1.776 \times 10^{-14}\text{ eV}$, $\max\lvert \Delta N\rvert = 1.137 \times 10^{-13}$, $\max\lvert \Delta Z\rvert = 5.630 \times 10^{-11}$ (rel $1.286 \times 10^{-12}$), $\max\lvert \Delta(s_0, s_1, R)\rvert = 3.193 \times 10^{-13}$, $\max\lvert \Sigma_{\mathrm{Dyson}} - \Sigma_{\mathrm{EOM}}\rvert = 5.814 \times 10^{-14}$, $\max SU(2)$ shortcut diff $4.533 \times 10^{-13}$, CAR sum-rule err $8.882 \times 10^{-15}$, EOM sum-rule err $1.332 \times 10^{-15}$.
- **Test (1) — hybrid TRLan (PRO, `no_dense`) + dynamical Lanczos + deflated LTLM (`nev=3, R=6`, `data/test1_ltlm.txt`):** agrees with `small_0.15_1.json` across 200, 400, and 800 K and all 4 momenta (e.g., at $K = (0,\pi)$: 200 K $R = 1.19622 \pm 0.00021$ vs $1.19604$, EOM $-8.0 \times 10^{-9}$; 400 K $R = 1.37270 \pm 0.00108$ vs $1.37250$, EOM $-1.0 \times 10^{-7}$; 800 K $Z = 198.544 \pm 2.487$ with $Z_{\mathrm{tail}} = 90.96$ vs $194.839$, $R = 0.95926 \pm 0.00131$ vs $0.95868$, EOM $-3.5 \times 10^{-7}$). Live $L = 8$ $(5,5)$ $\mathrm{irrep}=0$, $t=+1$ sample-wise LTLM EOM check (Lemma 4) gives max rel err $3.446 \times 10^{-10}$.
- **$L = 16$ symmetry and sector-packing self-test:** all 153 $(N_\uparrow, N_\downarrow)$ sector dimension sums match $\binom{16}{N_\uparrow}\binom{16}{N_\downarrow}$ identically; $\max\lvert \langle x, Hy\rangle - \langle Hx, y\rangle\rvert = 1.377 \times 10^{-14}$; $\max$ unpack/project err $= 3.331 \times 10^{-15}$.
- **Test (2) — live $L = 16$ ground state in $(10,10)$, $\mathrm{irrep}=1$ ($Q=(0,0), \sigma_d=-1$), $t=+1$:** $E_0 = -50.811570181906\text{ eV}$ (stored residual $7.35 \times 10^{-14}\text{ eV}$, live replay residual $1.126 \times 10^{-11}\text{ eV}$), $\langle \mathbf{S}^2\rangle = 5.595 \times 10^{-22}$ (singlet $S = 0$), $\langle N_d\rangle / 4 = 1.151256400$, $\lvert E_0 - E_{0,\mathrm{zero.txt}}\rvert = 5.906 \times 10^{-9}\text{ eV}$, $\lvert E_0^{\mathrm{live}} - E_0^{\mathrm{stored}}\rvert = 2.132 \times 10^{-14}\text{ eV}$.
- **$T = 0$ baseline (`zero_0.15.txt`):** pole bracketed in $[-0.016806, +0.058265]\text{ eV}$ at $x_0 = +0.022851\text{ eV}$ with weight $0.022524\text{ eV}^2$ (vs $+0.022854$, $0.022524$). At the 200 K Matsubara frequencies: $s_0 = 0.600316$, $s_1 = 0.752261$, $R = 0.798016$ (Dyson and EOM identical to 6 digits, Lemma 5 bound $8.4 \times 10^{-10}$).
- **$SU(2)$ multiplet and Wigner-Eckart checks:** across all 140 higher-$S_z$ sectors ($N = 16\text{--}23$), 32/32 predicted $S \ge \lvert S_z\rvert$ eigenvalues below $E_0 + 0.150\text{ eV}$ match with $\max\lvert \Delta E\rvert = 3.553 \times 10^{-13}\text{ eV}$. For the lowest $N = 20$ triplet ($\mathrm{irrep}=3, t=-1$, $\Delta E = +21.051\text{ meV}$), the Wigner-Eckart check of $G_{(0,\pi)}(i\omega_n)$ between $(11,9)$ ($M=+1$) and $(10,10)$ ($M=0$) gives $\max\lvert \Delta G\rvert = 8.006 \times 10^{-13}$.
- **Independent real-space checks (`realspace_check.cpp`, no $\rho_p$, $D_4$, $\mathcal{T}$, or $SU(2)$):** on $L = 12$ $(6,6)$, the lowest 3 distinct levels agree with `ed_solver.cpp` to $\max\lvert \Delta E\rvert = 4.878 \times 10^{-9}\text{ eV}$ ($E_0 = -50.0112657951\text{ eV}$). On $L = 16$ (160–180 unreorthogonalized Lanczos steps), the lowest eigenvalue in each checked sector agrees with `ed_solver.cpp` (note Lanczos variational upper bounds):

| Sector ($L=16$) | Real-space $E_{\min}$ (eV) | Symmetry-adapted $E_{\min}$ (eV) | Difference (eV) |
|---|---:|---:|---:|
| $(10,10)$ | $-50.811569324$ | $-50.811570182$ | $+8.576 \times 10^{-7}$ |
| $(10,9)$ | $-50.794758118$ | $-50.794763909$ | $+5.791 \times 10^{-6}$ |
| $(9,9)$ | $-50.791440952$ | $-50.791442761$ | $+1.809 \times 10^{-6}$ |
| $(11,10)$ | $-50.753015494$ | $-50.753305459$ | $+2.900 \times 10^{-4}$ |
| $(12,12)$ | $-50.504075275$ | $-50.504136580$ | $+6.131 \times 10^{-5}$ |

- **FTLM reorthogonalization check:** on $(10,10)$, $\mathrm{irrep}=0$, $t=+1$ ($M = 120$, $R = 2$, same seed), full reorthogonalization vs unreorthogonalized Lanczos gives $\max\lvert \Delta Z\rvert / Z = 3.251 \times 10^{-10}$.

---

## 5. Low-Energy Spectrum and Partition Functions $Z_N$ at $p = 0.15$

**Extreme-$N$ elimination (Lemma 7, $T = 200\text{ K}$).** The numbers below are upper limits rounded to nearest for display; the code sums unrounded limits. The 50-digit `python-flint` `arb` one-body bounds give $\log_{10} Z_N$ upper bounds of:
- $N = 0\dots 7$: $-1280.40, -1096.11, -912.44, -739.01, -566.00, -393.35, -221.13, -86.82$;
- $N = 28\dots 32$: $-12.27, -72.52, -133.18, -208.74, -284.89$.

Dense $Q$-block core-bath decoupling bounds (with a $-10^{-8}\text{ eV}$ eigenvalue shift) give log limits $-78.24$ ($N=8$), $-43.49$ ($N=9$), and $-15.80$ ($N=10$). Combined, $Z_{N \le 10} + Z_{N \ge 28} < 5.34 \times 10^{-13}$.

**Survey and exact low-energy spectrum ($11 \le N \le 27$).** The pilot survey of all 125 $S_{z,\min}$ sectors for $N = 11\dots 27$ found sectors with lowest estimated excitation below $E_0 + 0.165\text{ eV}$ only in $N = 16\dots 22$ (40 sectors). On all 40 active sectors (`data/p015_prod/`), TRLan found **76 multiplets** with $\Delta E \le 0.150\text{ eV}$ (**234 total degenerate states**), all with dynamical Lanczos Green's functions and Bulla EOM correlators: $\max\text{res}(\le 0.150\text{ eV}) = 2.192 \times 10^{-8}\text{ eV}$ (above the cutoff in these sectors: $9.016 \times 10^{-9}$), $\max$ orthogonality error $= 3.515 \times 10^{-15}$, $\max\lvert \langle \mathbf{S}^2\rangle - S(S+1)\rvert = 9.059 \times 10^{-14}$, $\max$ CAR err $= 4.441 \times 10^{-14}$, $\max$ EOM sum-rule err $= 1.077 \times 10^{-14}$, and $t = (-1)^S$ verified on every $N_\uparrow = N_\downarrow$ multiplet. No deflated FTLM chain in any of the 40 active or 140 higher-$S_z$ sectors detected any missed state below $E_0 + 0.150\text{ eV}$.

Another low excitation is the **$N = 18$ $(9,9)$ $\mathrm{irrep}=0$, $t=+1$ ($A_1$) singlet at $\Delta E = +20.127\text{ meV}$**: it lies **below** the lowest $N = 20$ triplet ($+21.051\text{ meV}$) and **$13.485\text{ meV}$ below** $2 \times 16.806\text{ meV}$ (a two-hole binding energy in the finite impurity including baths), and is independently confirmed by `realspace_check.cpp` on $(9,9)$ at $\Delta E = +20.129\text{ meV}$ (diff $+1.809 \times 10^{-6}\text{ eV}$).

| $\Delta E$ (meV) | $N$ | $(N_\uparrow, N_\downarrow)$ | irrep | $t$ | $S$ | deg | residual | $\langle N_d\rangle / 4$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| $0.000$ | 20 | $(10,10)$ | 1 | $+1$ | $0$ | 1 | $7.4 \times 10^{-14}$ | $1.15126$ |
| $16.806$ | 19 | $(10,9)$ | 4 | $0$ | $1/2$ | 4 | $1.6 \times 10^{-13}$ | $1.14103$ |
| $20.127$ | 18 | $(9,9)$ | 0 | $+1$ | $0$ | 1 | $1.3 \times 10^{-13}$ | $1.13637$ |
| $21.051$ | 20 | $(10,10)$ | 3 | $-1$ | $1$ | 3 | $7.2 \times 10^{-14}$ | $1.14229$ |
| $46.680$ | 19 | $(10,9)$ | 1 | $0$ | $1/2$ | 2 | $3.6 \times 10^{-12}$ | $1.14706$ |
| $52.752$ | 20 | $(10,10)$ | 0 | $+1$ | $0$ | 1 | $6.1 \times 10^{-14}$ | $1.14161$ |
| $55.845$ | 19 | $(10,9)$ | 3 | $0$ | $3/2$ | 4 | $2.5 \times 10^{-13}$ | $1.13713$ |
| $58.265$ | 21 | $(11,10)$ | 4 | $0$ | $1/2$ | 4 | $8.7 \times 10^{-12}$ | $1.14557$ |
| $60.755$ | 19 | $(10,9)$ | 3 | $0$ | $1/2$ | 2 | $8.5 \times 10^{-14}$ | $1.15026$ |
| $60.946$ | 18 | $(9,9)$ | 4 | $-1$ | $1$ | 6 | $1.5 \times 10^{-10}$ | $1.13711$ |
| $62.836$ | 20 | $(10,10)$ | 2 | $+1$ | $0$ | 1 | $5.6 \times 10^{-11}$ | $1.14172$ |
| $70.496$ | 18 | $(9,9)$ | 4 | $+1$ | $0$ | 2 | $1.1 \times 10^{-9}$ | $1.14082$ |
| $70.570$ | 17 | $(9,8)$ | 0 | $0$ | $1/2$ | 2 | $7.8 \times 10^{-14}$ | $1.13363$ |
| $74.428$ | 21 | $(11,10)$ | 1 | $0$ | $1/2$ | 2 | $8.8 \times 10^{-14}$ | $1.15544$ |
| $81.163$ | 20 | $(10,10)$ | 4 | $-1$ | $1$ | 6 | $2.1 \times 10^{-13}$ | $1.14091$ |

### From the pilot to the final trace

We denote the number of random vectors by $r$ to distinguish it from $R=s_0/s_1$. Each file gives its seed, sector and the actual lengths of its chains. The code generating the design is in `reproduce_p015.py` and `second_stage.py`.

1. **Pilot.** In the 125 minimal-$S_z$ sectors for $N=11,\ldots,27$, the initial survey used $r=1$ at $N=17,\ldots,23$ and $r=2$ otherwise, 120 steps. We retained 40 sectors for low-state extraction using a 165 meV survey threshold. Their pilot traces used $r=4$ after deflation; unexpanded $N=17,\ldots,23$ sectors used $r=3$, both at 130 steps. For $16\le N\le23$ we also computed 140 higher-spin blocks up to $2S_z=8$ (even) or 7 (odd), with $r=3$ at 130 steps for blocks with low eigenstates and $r=2$ at 120 steps otherwise. Thus 265 distinct blocks entered the ranking, **replacing** a survey block whenever the low-state run was available. These FTLM values are for design and diagnostics only, not the final central estimates.
2. **Direct dynamics.** Below 150 meV, count the $2S+1$ spin projections once by Lemma 3. Above it, add seven previously deflated states directly: five at minimum $S_z$ and two in higher-$S_z$ blocks, using 180 second-chain steps per channel. The latter are **not** promoted to full multiplets. Above the cutoff the weight is strictly the number of spatial partners times one for $S_z=0$ or two for $\pm S_z$; other projections can still be in a trace complement. This convention ensures that every deflated state has a dynamical contribution and avoids double counting. The sum agrees with the direct sum of all locked weights across the explicit spin blocks. The seven states contribute about $0.00152315$ to $Z$. The measured residuals, spins, CAR and equation-of-motion sum rules appear in `check_output.txt`.
3. **Selected sectors.** Freeze the 58 largest pilot weights, including the spin and spatial degeneracies. For the selected set we use a separate LTLM stream, with $M_1=M_2=120$ and amplitude and bin cutoffs of $10^{-3}$ and $10^{-3}$ eV by default. The original two-draw rule was rank 1–10 with dimension at most 18 million, or rank 1–25 with dimension at most 3 million, and one draw otherwise. For the final estimate, replace the top six and five additional compact test sectors by two draws each at $M_1=180$, $M_2=200$, $w_{\rm cut}=10^{-4}$, bin width $10^{-4}$ eV and at most 12 bins. Repeated first draws are **paired tests**, never extra independent draws. We record the equation-of-motion residual on eight default test sectors and on all tightened sectors below dimension 24 million, not only those passing a chosen tolerance. Changing $M_1$ can affect the left resolvents even when the partition weight has converged.
4. **Complement.** Re-evaluate all 207 unselected sectors from scratch at 130 steps with a new stream. Use $r=12$ for pilot single-state floors at least $10^{-5}$, $r=8$ for the remaining floors at least $10^{-7}$ or $N=15$, and $r=4$ otherwise. Also include the five previously uncomputed $N=15$, $(9,6)$ sectors using $r=6$. The top explicitly treated spin block at each $N$ has no deflated or LTLM states. For $2S_z=h$ at that top block, multiply its measured trace by an **additional** $[\min(N,32-N)-h]/(1+\mathbf{1}_{h>0})$ in the upper estimate, by Lemma 3. This accounts for the remaining projections; the central value omits those projections. The additional copies in this upper estimate are perfectly correlated with the original, so their full multiplier is included before applying Lemma 9. We include the extreme-$N$ estimate also below 200 K, using monotonicity of each term in temperature for a fixed ground-state shift.

The common sector code is $10^4 N_\uparrow+100 N_\downarrow+10\,\mathrm{irrep}+t+2$. Seed bases for survey, direct dynamics, higher spin, LTLM and independent complement are respectively 9000000, 2026000000, 3026000000, 5026000000 and 8100000000; two restarted solves add 314159 to the direct seed. The seven extra dynamical runs use base 8200000000 (no random trace). The solver mixes the sector seed with distinct FTLM and LTLM sample counters. The model regards the separately seeded streams as independent Gaussian draws. The old complement sum, about $0.000348$, came from the same draws used to select the top 58. Its apparent small standard error was misleading: it was below even the one-state variational floor, about $0.000459$. We do not use that sum to estimate the complement.

Across all 270 blocks, $3{,}359{,}817{,}572$ states are treated explicitly or by trace sampling. The monotone spin estimate covers $827{,}514{,}062$ more and the extreme-$N$ bounds cover $107{,}635{,}662$, totaling $4^{16}$. The fresh weight on the 207 nonselected pilot blocks is $0.000540973$ (sample SEM $0.000040629$), compared with a one-state variational floor $0.000459418$. The added five blocks contribute $3.219\times10^{-7}$. The estimated spin upper-bound increment falls to $5.319\times10^{-6}$ once the $(9,6)$ blocks are included. For inference we include all spin copies in the following **joint** calculation, not as independently measured terms.

| $r$ | Blocks | Point weight incl. spin copies | Radau excess | Sum of floors | One-sided limit |
|---:|---:|---:|---:|---:|---:|
| 4 | 142 | 1.07030e-6 | 1.53e-14 | 7.694e-7 | 2.15674e-5 |
| 6 | 5 | 2.25326e-6 | 3.51e-14 | 0 | 3.30830e-5 |
| 8 | 53 | 1.73942e-4 | 3.76e-12 | 1.09559e-4 | 7.12848e-4 |
| 12 | 12 | 3.69348e-4 | 9.50e-12 | 3.51979e-4 | 7.36499e-4 |

The sum of the four limits plus the extreme-$N$ contribution gives $U_{\rm rem}\simeq0.0015040$, corresponding to $\epsilon_{\rm hi}\simeq3.0752\times10^{-4}$. This upper limit is nearly three times the independent central estimate. The numbers in the table are rounded for display; the code sums unrounded values.

### Grand-canonical partition functions, 200 K

The central $Z_N$ is the **sum** of the first three columns below, shifted by the common $E_0$. The direct column includes the seven promoted blocks' states. LTLM uses the norm of the reconstructed thermal vector, fresh FTLM the spherical quadrature. The additional spin column is an estimated upper increment, **not** included in the central values. No ranking estimate enters the central values. The interval estimates for $N\le10$ and $N\ge28$ were given above. Rows with extremely small weights have large relative errors and should not be interpreted as precision determinations.

| $N$ | Direct | LTLM | Fresh FTLM | $Z_N$ | SEM | Stress SD | Spin increment |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 11 | 0.00000000e+00 | 0.00000000e+00 | 4.22747382e-25 | 4.22747382e-25 | 1.143e-25 | 3.620e-24 | 2.114e-24 |
| 12 | 0.00000000e+00 | 0.00000000e+00 | 2.77359493e-15 | 2.77359493e-15 | 7.033e-16 | 4.653e-14 | 3.328e-14 |
| 13 | 0.00000000e+00 | 0.00000000e+00 | 9.59397911e-11 | 9.59397911e-11 | 2.154e-11 | 4.694e-10 | 5.756e-10 |
| 14 | 0.00000000e+00 | 0.00000000e+00 | 2.19149311e-07 | 2.19149311e-07 | 7.455e-08 | 1.587e-06 | 3.068e-06 |
| 15 | 0.00000000e+00 | 0.00000000e+00 | 3.93343937e-05 | 3.93343937e-05 | 1.050e-05 | 1.273e-05 | 1.931e-06 |
| 16 | 1.99434159e-03 | 2.18831370e-04 | 7.57359390e-05 | 2.28890890e-03 | 3.787e-04 | 3.788e-04 | 2.106e-16 |
| 17 | 5.75913515e-02 | 9.22313557e-04 | 9.72957101e-05 | 5.86109608e-02 | 6.735e-04 | 9.794e-04 | 1.071e-10 |
| 18 | 6.01979458e-01 | 2.81240827e-03 | 5.22985343e-05 | 6.04844165e-01 | 1.210e-03 | 1.864e-03 | 4.182e-13 |
| 19 | 1.95856951e+00 | 3.33918997e-03 | 2.76637478e-05 | 1.96193637e+00 | 8.072e-04 | 2.387e-03 | 7.077e-10 |
| 20 | 2.07272121e+00 | 3.15074570e-03 | 2.38070440e-05 | 2.07589577e+00 | 1.294e-03 | 1.497e-03 | 3.489e-16 |
| 21 | 1.91563691e-01 | 2.10491481e-03 | 6.39874745e-05 | 1.93732593e-01 | 9.610e-04 | 1.774e-03 | 2.707e-13 |
| 22 | 4.86438786e-03 | 8.07472576e-04 | 1.09571407e-04 | 5.78143185e-03 | 4.382e-04 | 6.325e-04 | 1.712e-19 |
| 23 | 0.00000000e+00 | 0.00000000e+00 | 5.13415580e-05 | 5.13415580e-05 | 1.049e-05 | 1.552e-05 | 1.918e-18 |
| 24 | 0.00000000e+00 | 0.00000000e+00 | 3.97721700e-08 | 3.97721700e-08 | 2.246e-08 | 2.085e-07 | 3.182e-07 |
| 25 | 0.00000000e+00 | 0.00000000e+00 | 2.15910824e-11 | 2.15910824e-11 | 9.524e-12 | 4.536e-11 | 6.477e-11 |
| 26 | 0.00000000e+00 | 0.00000000e+00 | 1.73237369e-15 | 1.73237369e-15 | 7.946e-16 | 8.574e-15 | 1.039e-14 |
| 27 | 0.00000000e+00 | 0.00000000e+00 | 1.39723739e-24 | 1.39723739e-24 | 8.427e-25 | 6.586e-24 | 2.794e-24 |

The SEM column adds independent sector variances: estimated sample variance divided by draw count where repeated samples exist, and the single-draw proxy of Section 6 otherwise. The stress SD additionally takes the larger of each variance and the rank-one proxy and includes spin-copy multipliers. The anchor for a fresh sector uses the larger of its fresh mean and its pilot variational floor; the anchor for LTLM is specified below. Thus

$$Z=4.90318113\quad(\text{stress SD }0.00400837,\ \text{error estimate }0.01207),\qquad Z_{\rm direct}=4.88928396\quad(99.7166\%).$$

Here the error estimate combines three stress SDs, the spin and extreme-number increments, and $2\beta d Z$ for the numerical energy allowance in Section 6. $N=17,\ldots,21$ account for 99.8336% of $Z$. In contrast, $Z_{16}$ and $Z_{22}$ have estimated relative SEMs of 16.545% and 7.579%. We do **not** claim the separate optional 5% precision target for every $Z_N$.

The electron number uses $\bar N=\sum_N N Z_N/Z$ with the **same** three columns. It changes from 19.35734408 with LTLM omitted and fresh FTLM retained to 19.35728225 with LTLM included (shift $-0.00006183$). Writing $D_N$ for stress SD and $u_N$ for the extra spin term, we use

$$\delta_N=\frac{3\sqrt{\sum_N (N-\bar N)^2D_N^2}+\sum_N\lvert N-\bar N\rvert u_N + 32Z_{\rm ext}}{Z_{\rm direct}}+64\beta d\simeq0.003375.$$

The stress SD alone on the scale of $\bar N$ is 0.001049. The denominator uses the explicitly treated states only, which underestimates the full partition sum. This is a propagated stress estimate, not a bound independent of trace fluctuations.

## 6. Antinodal self-energy and uncertainty at 200 K

### Numerical Green's functions

| $n$ | Direct $G$ | Direct $s_n$ by Dyson | By $UF/G$ | Direct + LTLM $G$ |
|---:|---:|---:|---:|---:|
| 0 | $-0.046344714-1.147437136i$ | 0.37828269 | 0.37828262 | $-0.046515523-1.147168898i$ |
| 1 | $-0.008706390-0.733011714i$ | 0.63558999 | 0.63558999 | $-0.008753919-0.732923070i$ |

Here $G$ is in $\mathrm{eV}^{-1}$ and $s_n$ in eV. The continued fraction and the overlap-based evaluation of $G$ differ by at most $1.26\times10^{-13}$; the direct ratios are 0.59516779 (Dyson) and 0.59516767 (equation of motion). The second estimator checks the observable construction but shares the Hamiltonian and Lanczos sequence. On adding the sampled dynamics the retained weight is $4.902639833$ ($Z_{\rm LT}=0.0133558763$). We normalize the central Green's function by this retained weight. The omitted FTLM weight is **not** assigned a zero numerator with a nonzero denominator; its full possible effect on $G$ is propagated separately.

| Selected subset | Blocks | Ranking weight | Final LTLM weight | Ratio |
|---|---:|---:|---:|---:|
| Production | 32 | 0.00957516 | 0.00860411 | 0.89859 |
| Higher spin | 23 | 0.00663706 | 0.00411672 | 0.62026 |
| Survey only | 3 | 0.00047087 | 0.00063504 | 1.34867 |

The comparison is descriptive: ranking fluctuations amplify the pilot weights of selected sectors. The 58 final sectors comprise 43 with one draw and four with two draws at $(M_1,M_2)=(120,120)$, plus 11 with two draws at $(180,200)$. The same-draw comparison in those 11 sectors gives maximum changes in $g/z$ of 0.007499 and 0.00007480 $\mathrm{eV}^{-1}$ (here $g$ denotes an unnormalized sample numerator), and maximum relative trace change $2.581\times10^{-6}$. The largest fractional squared norm dropped was $7.246\times10^{-7}$, actual maximum bin width zero, and the largest relative reconstruction norm-squared discrepancy $7.14\times10^{-14}$.

| EOM residual $\lvert G_0^{-1}D-z-UF\rvert/z$ | Sectors | Samples | Median at $\omega_0$ | Max at $\omega_0$ | Median at $\omega_1$ | Max at $\omega_1$ |
|---|---:|---:|---:|---:|---:|---:|
| Default | 8 | 8 | 2.524e-3 | 5.668e-3 | 2.019e-5 | 5.636e-5 |
| Tightened | 9 | 18 | 9.772e-5 | 5.320e-4 | 3.360e-7 | 1.253e-6 |

In this table $z$ is a sample partition weight, not the frequency argument, and $D,F$ are unnormalized. The controls include non-negligible default residuals. No EOM check is assumed for sectors where the extra overlaps were not recorded. The compact controls were chosen for diagnostics after the earlier computation; they are not a blind random sample of sectors.

### Propagating the errors

Use Lemma 6 with the normalized retained Green's function (exact states plus LTLM), **not** a weighted average of self-energies. The disk applies to the true mean of this subspace; individual stochastic bilinear forms need not be positive spectral measures. For an upper limit $U_{\rm rem}$ on the rest we set $\epsilon_{\rm hi}=U_{\rm rem}/(Z_{\rm exact}+U_{\rm rem})$, not relying on an estimated LTLM weight for the denominator. The $G$ allowances below are added in absolute value before mapping the disk by inversion. The interval for the ratio divides the lower numerator by the upper denominator and conversely. The quoted symmetric error is the larger distance to either endpoint, not the half-width of an asymmetric interval.

**Locked space.** In one symmetry block let $V$ contain orthonormalized locked states, $D$ their reported diagonal energies and $B=HV-VD$. Replacing $H$ by $H'=VDV^\dagger+QHQ$ costs at most $2\lVert B\rVert_F$ in operator norm: write the difference as $BV^\dagger+VB^\dagger Q$. Use the largest block cost, not a sum over blocks. We take $d=6\times10^{-8}$ eV from the measured maximum Frobenius residual below $2.5\times10^{-8}$ eV, with slack for roundoff and orthonormalization. This is a numerical backward-error allowance, not a rigorous residual certificate. The spin reduction uses the observed matching and neglects energy splittings on the numerical $10^{-13}$ eV scale.

The normalized Gibbs matrices of Hamiltonians differing by $d$ in norm differ in trace norm by at most $2\beta d$: differentiate the exponential along the segment, apply Schatten Hölder to $\rho^s(H'-H)\rho^{1-s}$ and include the derivative of the normalization. The time-domain anticommutator of the annihilation and creation operators has norm at most 2. Duhamel's formula bounds its change by $4td$ at time $t$. Integrating against $e^{-\omega t}$ thus gives an error at most $4\beta d/\omega+4d/\omega^2$ for replacing the full thermal Green's function. Restoring $H$ instead of $H'$ in the two intermediate resolvents costs at most $d/\omega^2$ by CAR and the resolvent identity. We use their sum. For $N$ the analogous allowance is $64\beta d$. These are small compared with the trace uncertainties.

**Krylov cutoffs.** The second-chain error is the sum of the absolute Lemma 5 bounds over channels and bins, with their actual weights. It does **not** control the first pass. For a normalized thermal vector, let $a_j$ be normalized Ritz amplitudes. For an orthonormal first Ritz basis, CAR and Cauchy–Schwarz across the two terms give an allowance $\sum_{\rm dropped}\lvert a_j\rvert/\omega$ for discarded left components, plus $(\max_b\mathrm{width}_b)\sum_j\lvert a_j\rvert/\omega^2$ for binning. The script reconstructs the amplitudes, checks the dropped fractions and compares reconstructed and projected norms. Since the first pass need not maintain perfect orthogonality and Ritz values are approximate, we also budget an **empirical** first-pass error: per unit LTLM weight take the larger of three times the maximum paired change in normalized $g$ and a floor of 0.03 or 0.01 $\mathrm{eV}^{-1}$ at frequencies 0 and 1 respectively. The paired comparison varies both passes and the cutoff, so it is a sensitivity check and may overlap the second-chain allowance. This allowance is not an inequality on all unobserved first-pass errors.

**Trace statistics.** A sample is $x=(z,\Re D_0,\Im D_0,\Re D_1,\Im D_1)$ with unnormalized numerator $D$. For $r\ge2$ independent samples we use the sample covariance with divisor $r-1$, divided by $r$ for the mean. For a single sample no sample variance exists. We anchor $A$ at the largest of the observed sector weight, pilot estimate and single-state floor. A rank-one Gaussian trace gives variance $2A^2$ at assumed mean $A$; higher effective rank lowers the relative variance. The normalized direction $g=D/z$ is **not** held fixed. Set $h=(1,\Re g_0,\Im g_0,\Re g_1,\Im g_1)$, using the sector ratio of sums. Model the perturbation for each draw as

$$A\big[(X-1)h+X(0,\xi)\big],\qquad X\sim\chi^2_1,\quad \xi\sim\mathcal N(0,\operatorname{diag}(\sigma^2)),$$

with independent $X$ and $\xi$. For each real coordinate use at least the maximum observed within-sector complex standard deviation of the corresponding $g$, with floors 0.15 and 0.05 $\mathrm{eV}^{-1}$ respectively. The covariance for the sector mean is then $A^2[2hh^T+3\operatorname{diag}(0,\sigma^2)]/r$. As a stress test we also apply this model to **all** selected sectors. This is a deliberately inflated variance model, not the exact joint distribution of matrix elements. In particular it is not a distribution-free guarantee for single draws.

Sum the sector covariances. For each frequency differentiate $G=D/Z$ and $s=\mathrm{Im}(1/G-G_0^{-1})$, i.e. $dG=(dD-G\,dZ)/Z$, $ds=\mathrm{Im}(-dG/G^2)$, then differentiate $R=s_0/s_1$. Cross-check against 30,000 joint perturbations (seed 908322; Gaussian with the empirical covariance for the repeated sectors of the mixed model), applying the nonlinear transformations each time. For each frequency the statistical allowance in $G$ is the maximum over the mixed and all-proxy models of three times the linearized root mean square complex change and the simulated 99th percentile of $\lvert\Delta G\rvert$. These numerical allowances are not a simultaneous confidence theorem. Only the omitted-trace calculation has the explicit conditional coverage of Lemma 9.

The paired complex standard deviations attained maxima of 0.18512 and 0.05001 $\mathrm{eV}^{-1}$; those are also the per-coordinate stress scales. The mixed model gives delta-method SEMs $(8.972,6.467,13.52)\times10^{-5}$ for $(s_0,s_1,R)$, compared with nonlinear Monte Carlo SDs $(8.964,6.467,13.50)\times10^{-5}$. Using the proxy everywhere gives $(1.575,1.112,2.443)\times10^{-4}$ and $(1.571,1.108,2.448)\times10^{-4}$ respectively.

| Absolute $G$ allowance ($\mathrm{eV}^{-1}$) | $\omega_0$ | $\omega_1$ |
|---|---:|---:|
| Locked eigenpairs (divided by $1-\epsilon_{\rm hi}$ before disk scaling) | 3.596345e-4 | 9.713050e-5 |
| Direct dynamical bound | 6.192891e-4 | 9.044884e-6 |
| LTLM second pass | 1.740889e-3 | 7.432569e-6 |
| Dropped amplitudes and bins | 1.529549e-5 | 5.098496e-6 |
| LTLM first pass, empirical | 8.194989e-5 | 2.731663e-5 |
| LTLM statistical | 9.212902e-4 | 2.709607e-4 |
| **Total** | **3.738348e-3** | **4.169837e-4** |

With $\epsilon_{\rm hi}=3.07516\times10^{-4}$ the resulting intervals (rounded to nearest) are $[0.371659605,0.381595918]$ eV for $s_0$, $[0.631884096,0.636949778]$ eV for $s_1$ and $[0.583499073,0.603901760]$ for $R$. This answers the regime question without inferring a true pole at nonzero temperature.

### Sensitivity

The first two tables use direct states only, the third checks partition traces and the fourth varies the LTLM dynamics added to the direct states. Each cap truncates at the smaller of that cap and the stored chain length or draw count. Direct second chains have the following lengths (counts): 60 (46), 80 (27), 100 (132), 120 (88), 140 (231), 160 (56), 180 (64), 240 (6). For each sector the actual lengths, overlaps, number of samples and seeds are in the corresponding JSON file. No full reorthogonalization was used in the production dynamical or trace chains; the trace recurrence removes the deflated subspace at each step.

| Dynamics cap | $s_0$ (eV) | $s_0$ EOM (eV) | $s_1$ (eV) | $R$ | $\Delta R$ | $G$ bound at $\omega_0$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | 0.3782855 | 0.3783163 | 0.6355900 | 0.59517221 | +4.429e-06 | 5.19e-02 |
| 100 | 0.3782824 | 0.3782853 | 0.6355900 | 0.59516735 | -4.315e-07 | 1.24e-02 |
| 120 | 0.3782827 | 0.3782828 | 0.6355900 | 0.59516782 | +2.997e-08 | 3.26e-03 |
| 160 | 0.3782827 | 0.3782826 | 0.6355900 | 0.59516778 | -1.706e-09 | 6.62e-04 |
| 200 | 0.3782827 | 0.3782826 | 0.6355900 | 0.59516779 | -5.373e-12 | 6.20e-04 |
| full | 0.3782827 | 0.3782826 | 0.6355900 | 0.59516779 | +0.000e+00 | 6.19e-04 |

| Cut (eV) | $Z_{\rm direct}$ | Share | $s_0$ (eV) | $s_1$ (eV) | $R$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.040 | 3.7039900 | 75.5426% | 0.3735769 | 0.6331003 | 0.59007545 |
| 0.060 | 4.1768288 | 85.1861% | 0.3780890 | 0.6360576 | 0.59442573 |
| 0.080 | 4.5299871 | 92.3887% | 0.3789323 | 0.6355234 | 0.59625239 |
| 0.100 | 4.7877747 | 97.6463% | 0.3774603 | 0.6350256 | 0.59440163 |
| 0.120 | 4.8270905 | 98.4481% | 0.3779050 | 0.6352567 | 0.59488551 |
| 0.140 | 4.8793427 | 99.5138% | 0.3782452 | 0.6355649 | 0.59513232 |
| 0.150 | 4.8877608 | 99.6855% | 0.3782742 | 0.6355809 | 0.59516298 |
| all direct | 4.8892840 | 99.7166% | 0.3782827 | 0.6355900 | 0.59516779 |

| Trace $M$ cap | Draw cap | $Z_{\rm LT}$ | $Z_{\rm fresh}$ | $Z$ | $\langle N\rangle$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 80 | full | 0.01326882 | 0.00053909 | 4.90309187 | 19.3572905 |
| 100 | full | 0.01335504 | 0.00054127 | 4.90318027 | 19.3572824 |
| 120 | full | 0.01335588 | 0.00054129 | 4.90318113 | 19.3572822 |
| full | 1 | 0.01446549 | 0.00057313 | 4.90432258 | 19.3575185 |
| full | 2 | 0.01335588 | 0.00053829 | 4.90317813 | 19.3573214 |
| full | 4 | 0.01335588 | 0.00052990 | 4.90316973 | 19.3572692 |
| full | 8 | 0.01335588 | 0.00051499 | 4.90315483 | 19.3572728 |
| full | full | 0.01335588 | 0.00054129 | 4.90318113 | 19.3572822 |

| LTLM sensitivity at 200 K | $R$ |
| ---: | ---: |
| count=0 | 0.59516779 |
| count=10 | 0.59521092 |
| count=20 | 0.59525119 |
| count=30 | 0.59527554 |
| count=40 | 0.59529694 |
| count=50 | 0.59530655 |
| count=58 | 0.59531786 |
| M2 cap=60 | 0.59535541 |
| M2 cap=80 | 0.59532587 |
| M2 cap=100 | 0.59532188 |
| M2 cap=120 | 0.59531912 |
| M2 cap=160 | 0.59531783 |
| M2 cap=full | 0.59531786 |
| draw 1 | 0.59532065 |
| prior accuracy and r | 0.59530707 |
| matched default | 0.59532173 |

Here “count” adds sectors in pilot order. “Draw 1” retains the first draw of each sector at its final settings; “prior accuracy and r” uses the original settings and draw counts; “matched default” uses one draw with $M_1=M_2=120$ in each sector. Comparing 0.59532065 to 0.59532173 isolates the change in first and second passes together with the cutoff on those matched draws. The fresh complement affects the uncertainty, not the central $R$. Assigning all estimated missing weight the mean LTLM resolvent or zero instead would give $R=0.59532398$ or 0.59532805. Replacing $k_B$ by the rounded value in the issue changes the direct $(s_0,s_1,R)$ by $(2.908\times10^{-9},1.004\times10^{-8},4.826\times10^{-9})$ in absolute value.

## 7. Canonical and further results

The results in this section are auxiliary. To change temperature we reweight the direct states and the stored first-chain quadrature for $Z_N$. For dynamics we use the **direct states only**, not the 200 K thermal-vector dynamics. For the intervals here, include the rest of the trace plus three stress SDs, the omitted-spin increment and the 200 K extreme-number bound, then apply Lemma 6 with the direct residual and eigenpair allowances. This is a different, less precise stress estimate than Section 6; in particular its 200 K interval alone would not suffice to decide the regime.

**Canonical 20-electron trace, 200 K.** Restrict only the initial states; the addition and removal sectors remain 21 and 19. With $Z_{20}=2.0758958$ and direct weight 2.0727212, $s_0=0.4433226$ eV (interval $[0.389896,0.448288]$), $s_1=0.6845425$ eV ($[0.645372,0.690082]$) and $R=0.6476188$ ($[0.564999,0.694621]$). The lower grand-canonical central result includes substantial weight from the 19- and 18-electron sectors.

| $T$ (K) | $Z$ | $\epsilon$ | $\langle N\rangle$ | $s_0$ (eV) | Interval | $s_1$ (eV) | Interval | $R$ | Interval |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 200 | 4.9031811 | 5.275e-03 | 19.357282 | 0.3782827 | [0.313576,0.383757] | 0.6355900 | [0.584179,0.643031] | 0.5951678 | [0.487653,0.656917] |
| 155 | 3.3645427 | 4.157e-04 | 19.434683 | 0.3640058 | [0.357824,0.364909] | 0.5617827 | [0.556842,0.562571] | 0.6479476 | [0.636051,0.655318] |
| 100 | 1.9590059 | 7.858e-07 | 19.597425 | 0.3894470 | [0.388736,0.390147] | 0.4935436 | [0.493058,0.494020] | 0.7890833 | [0.786883,0.791281] |
| 50 | 1.1130049 | 4.929e-13 | 19.910428 | 0.4941491 | [0.491107,0.497214] | 0.5613891 | [0.559941,0.562841] | 0.8802257 | [0.872550,0.887975] |

**Crossing.** A 5 K scan with refinement of sign-changing brackets gives a direct-subspace point estimate of **194.2 K** on heating through $R=0.60$. Near this crossing the computed local slope is about $-8.74\times10^{-4}$ per kelvin. The main 200 K error divided by that slope magnitude is about 13.5 K, a sensitivity scale, not a confidence interval. Even the refined 200 K interval in Section 6 straddles 0.60, so this calculation does not certify a crossing below 200 K, much less its uniqueness.

**Broadened real axis.** We used the continued fractions for the direct states, sampled at 0.5 meV spacing, searched for the maximum between $-50$ and $+80$ meV, and integrated $-\operatorname{Im}\Sigma/\pi$ by trapezoids on closed intervals with both endpoints included. The window endpoints below are in meV, the weights in $\mathrm{eV}^2$.

| $T$ (K) | $\eta$ (meV) | Peak (meV) | Height (eV) | $W[0,50]$ | $W[-20,70]$ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0.0 | 5.0 | +23.0 | 4.5233 | 0.02003 | 0.02159 |
| 0.0 | 10.0 | +23.0 | 2.2967 | 0.01775 | 0.02069 |
| 0.0 | 20.0 | +23.0 | 1.2153 | 0.01424 | 0.01912 |
| 200.0 | 5.0 | +24.0 | 0.9025 | 0.00670 | 0.00974 |
| 200.0 | 10.0 | +25.0 | 0.6118 | 0.00647 | 0.00956 |
| 200.0 | 20.0 | +26.0 | 0.4386 | 0.00606 | 0.00951 |

The broadened curve still has a peak near $+24$ to $+26$ meV at 200 K. At 10 meV resolution the wide-window weight is about 0.00956, compared with 0.02069 for the same window at zero temperature and the zero-temperature pole residue 0.022524. Thus the window contains less than half the reference pole weight in this calculation. The finite model has discrete lines; the broadened peak is not evidence that one isolated pole survives. These window-dependent real-axis estimates do not have the Matsubara error analysis or a separate precision claim.

---

## 8. Relation to Earlier Work

- **Problem baseline (PC-90832, `wjw12/openrsi-pseudogap-pole-200k`, commit `0439cbc5cc723e19439538856ab20f2d2cfd8507`).** The supplied 16-orbital baseline gives $T=0$ results ($E_0 = -50.811570176$ eV, residual $9.7 \times 10^{-5}$ eV; $s_0 = 0.6003$ eV, $s_1 = 0.7522$ eV, $R = 0.7980$ at the 200 K Matsubara frequencies; pole at $+22.854$ meV with weight $0.022524\text{ eV}^2$), plus exact $T > 0$ results for the 8-orbital subset (`small_0.15_1.json`). No finite-temperature result was supplied for the 16-orbital model.
- **Finite-temperature ED of plaquette impurities.** Earlier finite-temperature ED studies of the one-band four-site plaquette (Liebsch and Tong, 2009; Liebsch and Ishida, 2012) treated eight bath levels ($L = 12$); here we treat twelve bath levels ($L = 16$, total Fock dimension $4^{16} = 4{,}294{,}967{,}296$) at $T = 200$ K using the full $D_4 \times SU(2)$ structure, exact low-energy Boltzmann truncation, and deflated FTLM/LTLM tails.
- **Methods.** The stochastic trace estimator follows FTLM (Jaklič and Prelovšek, 1994) and LTLM (Aichhorn, Daghofer, Evertz, and von der Linden, 2003), combined with exact deflation of low-lying eigenstates found by TRLan (Wu and Simon, 2000) and the equation-of-motion self-energy ratio (Bulla, Hewson, and Pruschke, 1998). Here we apply these methods to the finite-temperature calculation for the PC-90832 $p = 0.15$ Hamiltonian (and its error budget, including the conditional Herglotz/CAR Möbius tail bound of Lemma 6, the orthogonality-free FOM resolvent bound of Lemma 5, and the single-second-Lanczos LTLM formulation with sample-wise EOM check of Lemmas 4 and 8).

### Sources Consulted

1. J. Wang, PC-90832 problem statement (OpenRSI-Foundation/physics-commons issue #6870) and materials repository `https://github.com/wjw12/openrsi-pseudogap-pole-200k/tree/0439cbc5cc723e19439538856ab20f2d2cfd8507` (opened directly; all files inspected and hashed in `log.md`).
2. M. Aichhorn, M. Daghofer, H. G. Evertz, and W. von der Linden, "Low Temperature Lanczos Method" / *Phys. Rev. B* 67, 161103 (2003), DOI `10.1103/PhysRevB.67.161103`, `https://arxiv.org/abs/cond-mat/0211165` (arXiv abstract and bibliographic metadata opened).
3. R. Bulla, A. C. Hewson, and Th. Pruschke, "Numerical Renormalization Group Calculations for the Self-energy of the impurity Anderson model", *J. Phys.: Condens. Matter* 10, 8365–8380 (1998), DOI `10.1088/0953-8984/10/37/021`, `https://arxiv.org/abs/cond-mat/9804224` (arXiv abstract and bibliographic metadata opened).
4. J. Jaklič and P. Prelovšek, "Lanczos method for the calculation of finite-temperature quantities in correlated systems", *Phys. Rev. B* 49, 5065–5068 (1994), DOI `10.1103/PhysRevB.49.5065` (bibliographic metadata checked via web search; derivation in Lemma 8 is self-contained).
5. K. Wu and H. Simon, "Thick-Restart Lanczos Method for Large Symmetric Eigenvalue Problems", *SIAM J. Matrix Anal. Appl.* 22, 602–616 (2000) (bibliographic metadata checked via web search; algorithm verified directly by exact eigenpair residuals).
6. A. Liebsch and N.-H. Tong, "Pseudogap, non-Fermi-liquid behavior, and particle-hole asymmetry in the 2D Hubbard model", *Phys. Rev. B* 80, 165126 (2009), `https://arxiv.org/abs/0907.3058` (arXiv abstract opened; journal reference per issue #6870).
7. A. Liebsch and H. Ishida, "Temperature and bath size in exact diagonalization dynamical mean field theory", *J. Phys.: Condens. Matter* 24, 053201 (2012), DOI `10.1088/0953-8984/24/5/053201`, `https://arxiv.org/abs/1109.0158` (arXiv abstract and bibliographic metadata opened).
