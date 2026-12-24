# No hard gap in the three-dimensional lattice Coulomb glass

**PC-90745, Milestone 3.** For the uniform-disorder, neutral, zero-mean Ewald model of [problem #5756](https://github.com/OpenRSI-Foundation/physics-commons/issues/5756), there is an absolute $C$ such that for every fixed $W\ge 10^6$,

$$
\underline N(\varepsilon;W)\ \ge\ \exp(-C\varepsilon^{-3})
\qquad (0<\varepsilon\le\varepsilon_0(W)).
$$

In particular $\underline N(\varepsilon;W)>0$ for every $\varepsilon>0$. The exponent in this lower bound is **not** the exponent $1$ of Milestone 4. The result does not decide quadratic saturation versus exponential depletion.

The idea is to make a prescribed site soft regardless of the exterior disorder. Subtract a checkerboard reference and the **actual sample** chemical potential. In a shell of tuned sites, a large positive residual potential forces all sites nearby to be empty. The resulting negative charge precludes a nearby maximum. The shell thus bounds the potential inside it, where we pin all but a sublattice to the reference. On that sublattice we can enlarge the charge smearing, rescale, and repeat. Spacing increases by three at each step while potential decreases in inverse proportion to spacing.

**Credit.** The smoothed-potential maximum argument below builds on [prior solution #6292](https://github.com/OpenRSI-Foundation/physics-commons/issues/6292), specifically [§5, Lemma 5 of its proof](https://github.com/sultan11th/physics-commons-research/blob/b0e18c65d8cbb79d14229cbeb6852de7cdaf251a/pc-90745/proof.md). The shell construction and lower bound here do not use the response estimate or the upper bound there. All estimates needed are proved below.

## 1. Residual potential and signs

Take an even torus of side $L$ as in the problem and periodically lift the lattice variables to $\mathbb Z^3$. Write $q_i=n^*_{L,i}-1/2$ for the charges in a true global minimum, $p_i=(-1)^{i_1+i_2+i_3}/2$ for the reference, and $a_i=q_i-p_i\in\{-1,0,1\}$. Both charge arrays are neutral. Put $\mu=\mu_L$ and $e_i=\varepsilon_i-\mu$. Global minimality applied to each occupied-to-empty hop gives

$$
 e_i\le m_L/2\quad(q_i=1/2),\qquad e_i\ge-m_L/2\quad(q_i=-1/2),
 \qquad m_L=\max(0,-\min_{r\in\Lambda_L\setminus\{0\}} V_L(r)).
$$

Indeed the maximum occupied energy is at most the minimum empty energy plus $m_L$. We will use only this consequence of minimality, so the forcing event works even for every hop-stable state with its own midpoint.

We recall directly from the Ewald formula that $-\Delta V_L=4\pi(\delta_0-L^{-3})$ on the continuous torus, $V_L(x)=L^{-1}V_1(x/L)$, and $V_L(x)=|x|^{-1}+\psi_L(x)$ near zero with smooth remainder. For the first identity, the negative Laplacian of the real-space kernel is $4\pi$ times a point mass minus $4\pi$ times the normalized Gaussian $(\eta/\sqrt\pi)^3 e^{-\eta^2|x|^2}$, by radial differentiation and the flux at zero. Periodizing, the nonzero Gaussian modes cancel against the reciprocal sum. Scaling follows by choosing the splitting parameter proportional to $1/L$; smoothness follows by the Taylor series at zero and Gaussian decay of the other terms. Thus $m_L+|\psi_L(0)|=O(1/L)$, using that $V_1$ is bounded below.

Use the radial probability density and free-space potentials

$$
 f(x)=\frac{210}{\pi}(1-16|x|^2)_+^2,\quad f_d(x)=d^{-3}f(x/d),\quad
 F_d=|\cdot|^{-1}*f_d,\qquad c=F_1(0)=35/4.
$$

Radial integration gives the mass and $c$; by the spherical mean property, $F_d(x)=1/|x|$ for $|x|\ge d/4$, and $0\le F_d\le c/d$ (the radial derivative is nonpositive by Gauss's law). Define $U_s=\sum_{i\in\Lambda_L}s_i(V_L*f)(\cdot-i)$ for $s=q,p$, using periodic convolution. Then $-\Delta U_s=4\pi\sum_{i\in\mathbb Z^3}s_i f(\cdot-i)$ by neutrality. Set

$$
 h=U_q-U_p-\mu,\qquad b_i=U_p(i)-c p_i.
$$

There is an exact identity

$$
 e_i=\varphi_i+b_i+h(i)-c a_i-q_i\psi_L(0). \tag{1}
$$

Indeed at a nonzero lattice argument the smearing adds a constant independent of the argument, since $\Delta V_L=4\pi/L^3$ there (subtract a quadratic before taking radial means). At zero the same constant is added to $c+\psi_L(0)$. The constants cancel by neutrality.

Here $|b_i|\le 800$. To see this, recall that if $|\Delta w|\le D$, the ball mean differs from the center value by at most $Dr^2/10$ in radius $r$: add and subtract $D|x-x_0|^2/6$ and apply the mean inequalities. The zero-mean $U_p$ is period two by translation invariance and $|\Delta U_p|\le420$ since the bumps are disjoint. At a maximum of $U_p$, the ball of radius two contains a centered period cube of volume eight. The mean of $\max U_p-U_p\ge0$ on that cube is $\max U_p$, at most $(4\pi/3)420\cdot4/10<705$ by comparison with the ball. Apply this also to $-U_p$.

## 2. A maximum principle at unit scale

We record three elementary estimates. In scaled coordinates suppose

$$
 -\Delta H=4\pi\sum_{j\in\mathbb Z^3}\alpha_j f(\cdot-j),\quad
 \alpha_j=Q_j-P_j,\qquad Q_j\in\{\pm1/2\},\quad P_j=\pm(-1)^{j_1+j_2+j_3}/2,
$$

where the overall checkerboard sign is fixed. Only centers whose bumps meet the domain are relevant. Put $t_j=H(j)-c\alpha_j$ and $A=300000$. Distances in balls are Euclidean.

* **Local estimate.** On a closed ball of radius $R\ge 6+10\sqrt M$, suppose $|H|\le M$. If every lattice center inside the ball satisfies
  $$
  Q_j=1/2\ \Longrightarrow\ t_j\le 2,\qquad Q_j=-1/2\ \Longrightarrow\ t_j\ge-2, \tag{2}
  $$
  then $|H|\le A$ at its center.
* **Propagation.** In a closed cube suppose $|H|\le A$ in the inner boundary strip of width six. If throughout the cube
  $$
  \alpha_j=1\ \Longrightarrow\ t_j\le 2,\qquad \alpha_j=-1\ \Longrightarrow\ t_j\ge-2, \tag{3}
  $$
  then $|H|\le A$ throughout.
* **Initial bound.** For the periodic $h$ in §1, $|h|\le W+A+800$ as soon as $(m_L+|\psi_L(0)|)/2\le 1$.

Here and below the fields can be taken $C^2$, by the smoothness of the potential away from charges and the $C^1$ bumps (or the radial formula for $F_d$).

For the local upper bound, suppose $H(x_0)>A$ at the center. Maximize $J(x)=H(x)-\tau|x-x_0|^2$ on the ball, with $\tau=1/100$. The maximizer $y$ is more than five from the boundary, since $J(y)>0$ implies $|y-x_0|<10\sqrt M$. For the other two upper bounds take $\tau=0$ and a maximum $y$, assuming the claimed bound fails. In propagation the strip guarantees room, and for the initial bound work periodically.

In all cases $w=J(y)-J\ge0$ in $B_5(y)$, $w(y)=0$ and $|\Delta w|\le841$. For $|j-y|\le4$, compare the unit ball about $j$ with $B_5(y)$ and use the ball-mean estimate twice:

$$
 w(j)\le (125\cdot25+1)841/10<263000. \tag{4}
$$

Thus $t_j\ge J(y)-263000-c>2$ in the local and propagation cases. For the initial bound this exceeds $W+801$, which rules out occupation by (1) and the sign bound on $e_j$.

In the local and initial cases all these sites are empty. Consequently $\alpha_j\le0$, with $\alpha_j=-1$ at some site within two of $y$ (round to a nearest lattice point and if needed change one coordinate by one). On the sphere of radius three around $y$, the mean of $J$ minus $J(y)$ is

$$
 \int_{B_3(y)} \frac{|x-y|^{-1}-1/3}{4\pi}\,\Delta J(x)\,dx
 \ \ge\ \frac1{2+1/4}-\frac13-9\tau>0.
$$

The identity follows by integrating the radial derivative of the spherical mean using the divergence theorem. The displayed lower bound uses the entire unit-mass bump at the indicated site; all other intersecting bumps contribute nonnegatively. This contradicts maximality.

In propagation, (3) excludes positive $\alpha_j$ nearby, so $H$ is subharmonic near each maximizer. By the mean inequality the maximum set is open in the cube's interior, and it is closed there. It cannot fill the interior because of the strip. This is again a contradiction. Negating $H,Q,P$ gives all lower bounds (for the initial bound exchange particles and holes and negate the disorder).

## 3. Shells and induction

Fix $W\ge10^6$ and $0<\varepsilon\le1$. Write $d_n=3^n$ and let $N_*$ be the least integer with $d_{N_*}\ge(A+11)/\varepsilon$. For each $0\le n\le N_*$ choose

$$
 M_0=2W,\quad M_n=10^6\ (n\ge1),\qquad
 R_n=\lceil 6+10\sqrt{M_n}\rceil,\qquad T_n=2R_n+20,
 \qquad D_n=\sum_{k=n}^{N_*} T_k d_k.
$$

Let $B_n=[-D_n,D_n]^3$ and $B_{N_*+1}=\varnothing$. Take even $L$ large enough that $L>4(D_0+1)$ and $d_{N_*}(m_L+|\psi_L(0)|)/2\le1$. No divisibility by three is required.

For prescribing disorder use slightly larger boxes $E_n$: take $E_0=B_0$, $E_{N_*+1}=\varnothing$, and for $1\le n\le N_*$ increase the half-side of $B_n$ by $d_{n-1}$ to form $E_n$. This extra collar protects against charges just outside $B_n$ when we enlarge the smearing radius.

Prescribe one event in $B_0$. In the shell $E_n\setminus E_{n+1}$ **tune** every site of $d_n\mathbb Z^3$ by requiring $|\varphi_i+b_i|\le1/d_n$. At all other sites in the shell require **pinning disorder**: $\varphi_i\le-W/2$ if $p_i=1/2$, and $\varphi_i\ge W/2$ if $p_i=-1/2$. No exterior restriction is made.

For $d=d_n$ define

$$
 H_n(y)=d\left[h(dy)+\sum_{i\in\mathbb Z^3}a_i(F_d-F_1)(dy-i)\right]. \tag{5}
$$

The corrections have support in radius $d/4$, so the sum is locally finite. We claim at the start of step $n$:

1. Every nonzero deviation $a_i$ within distance $d/4$ of $B_n$ has $i\in d\mathbb Z^3$.
2. $|H_n|\le M_n$ on $B_n/d$.

At $n=0$ these follow from §2. Given the claims, on $B_n/d$ equation (5) is exactly the unit-scale Poisson equation of §2 with $Q_j=q_{dj}$, $P_j=p_{dj}$, $\alpha_j=a_{dj}$: the correction replaces $f$ by $f_d$ and scaling cancels $d^{-3}$. The parity works because $d$ is odd. At $i=dj\in B_n$ no other correction reaches the center. In particular

$$
 t_j=H_n(j)-c\alpha_j=d(h(i)-c a_i)=d(e_i-\varphi_i-b_i+q_i\psi_L(0)). \tag{6}
$$

Any tuned such site, even one tuned at a later scale, satisfies (2) by (6). At an untuned center a deviation $\alpha_j=1$ entails occupation despite $\varphi_i\ge W/2$, so

$$
 t_j\le 1-d(W/2-800)<-A-c.
$$

Likewise $\alpha_j=-1$ gives $t_j>A+c$. Hence (3) holds everywhere, and at an untuned center with $|H_n(j)|\le A$ no deviation is possible.

Consider now the scaled cube $C_n$ of half-side $D_n/d-R_n-8$ centered at zero. Every point of its inner boundary strip of width six has its radius-$R_n$ ball inside $(B_n\setminus E_{n+1})/d$: the outer margin is at least $R_n+8$ and, when present, the inner margin is at least $T_n-R_n-14-1=R_n+5$ including the collar. All scaled lattice centers in that ball are tuned. The local estimate of §2 bounds $|H_n|$ by $A$ on the strip; propagation then gives this bound on all of $C_n$.

If $n<N_*$, the entire enlarged box $E_{n+1}$ lies in $d C_n$ since $T_n-1>R_n+8$. Within $E_{n+1}$ only sites of $3d\mathbb Z^3$ can have been tuned. The inductive claim excludes deviations off $d\mathbb Z^3$ there, and the bound just proved excludes deviations at untuned sites of $d\mathbb Z^3$. Hence all deviations within distance $3d/4$ of $B_{n+1}$ lie in $3d\mathbb Z^3$, since this neighborhood is contained in $E_{n+1}$.

For $3dy\in B_{n+1}$, use $F_{sd}(dx)=d^{-1}F_s(x)$ in the difference of (5) at the two scales:

$$
 \frac{H_{n+1}(y)}3-H_n(3y)
 =\sum_{i\in3d\mathbb Z^3}a_i(F_3-F_1)(3y-i/d).
$$

Indeed only deviations within $3d/4$ of $3dy$ could occur in the sum. At most one term is nonzero since the scaled centers are three apart and the corrections have radius $3/4$. Its absolute value is at most $c$. Since $3y\in C_n$, this proves $|H_{n+1}|\le3(A+c)<10^6$ and completes the induction.

At the final scale $0\in C_{N_*}$ is tuned. Equations (6) and the bound on $H_{N_*}$ give

$$
 |e_0|\le (A+c+2)/d_{N_*}\le\varepsilon.
$$

## 4. Probability and order of limits

The shifts $b_i$ are deterministic; the prescribed intervals lie inside $[-W,W]$ since $|b_i|\le800$. An untuned site costs probability $1/4$ and a tuned site $1/(Wd_n)$. The number of tuned sites of scale $n$ is at most $200 T_n(D_0/d_n)^2$: in scaled units the shell lies in a cube of half-side at most $D_0/d_n$ and is covered by six face slabs of thickness at most $T_n+1$, including the collar adjustment. Each slab has at most $(T_n+2)(2D_0/d_n+1)^2$ lattice points. The final cube has at most $(2T_{N_*}+3)^3$ sites, also within the bound.

By independence the negative logarithm of the event probability is at most

$$
 (2D_0+1)^3\log 4 +200 D_0^2\sum_{n=0}^{N_*} T_n\,9^{-n}\log(W3^n).
$$

For fixed $W$ the sum is bounded independently of $N_*$. Since $T_n$ is absolute for $n\ge1$, $D_0\le T_0+\tfrac32 T_1 d_{N_*}$ and $d_{N_*}<3(A+11)/\varepsilon$. Consequently $\limsup_{\varepsilon\downarrow0}\varepsilon D_0\le(9/2)T_1(A+11)$ uniformly in the choice of fixed $W$. Multiplying the displayed cost by $\varepsilon^3$, the second term tends to zero at each fixed $W$, while the first has an absolute upper limit. This gives the asserted absolute $C$ for sufficiently small $\varepsilon$ depending on $W$.

Translation invariance and almost sure uniqueness identify $N_L(\varepsilon;W)$ with $\mathbb P(|e_0|\le\varepsilon)$. For fixed $W,\varepsilon$ the construction applies to **every sufficiently large even** $L$, with the same probability bound. Taking the lower limit in $L$ first proves the theorem. Monotonicity gives the remaining positive energies.
