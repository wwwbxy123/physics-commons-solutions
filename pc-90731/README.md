# PC-90731: large-spin scaling limit of the one-third magnetization plateau (partial result)

This is a **partial result** toward Milestone 1 of PC-90731. It does **not** prove Milestone 1 (a genuine plateau at fixed large $S$), Milestone 2 ($S = 1/2$), or Milestone 3.

For the isotropic spin-$S$ triangular-lattice Heisenberg antiferromagnet ($J = 1$) in a longitudinal field $h = 3S + t$, with the thermodynamic limit $L \to \infty$ ($6 \mid L$) taken **first** and then $S \to \infty$, [PROOF.md](PROOF.md) proves, locally uniformly in $t \in \mathbb{R}$,

$$
e_0^{(S)}(3S + t) = -2S^2 - \frac{tS}{3} + S e_2 + e_4 - \frac{1}{18}\operatorname{dist}(t, I)^2 + o(1), \qquad I = [6m + 3d, -3d],
$$

where $I$ has strictly positive length $|I| = -6(m + d) > 0$ (proved analytically without numerical assistance). Consequently, every thermodynamic magnetization at $h = 3S + t$ equals $S/3 + (t - \operatorname{proj}_I t)/9 + o(1)$ locally uniformly in $t$, any fixed-spin plateau edges at $S/3$ must lie within $o(1)$ of $3S + I$, and for every fixed real $q$,

$$
u_S(S/3 + q) = -S^2 + 3Sq + S e_2 + e_4 + \frac{9}{2} q^2 + \max_{t \in I} tq + o(1).
$$

The optional ball-arithmetic script [verify.py](verify.py) certifies the strict enclosures:

- $|I| \in (0.8952438, 0.8952440)$,
- $6m + 3d \in (-0.2506546, -0.2506534)$, $-3d \in (0.6445903, 0.6445905)$,
- $e_2 \in (-0.3147142, -0.3147141)$, $e_4 \in (-0.0003963, -0.0003961)$.

As noted in `PROOF.md`, the $o(1)$ remainder does not exclude a strictly concave smoothing at each finite $S$ of width vanishing as $S \to \infty$, so exact incompressibility at any finite $S$ remains open.

## Files and verification

- [PROOF.md](PROOF.md): self-contained analytic proof (plus the reduction for the optional numerical enclosures).
- [verify.py](verify.py): exact symbolic checks (SymPy) and 112-bit Arb ball-arithmetic dyadic Gauss-quadrature enclosures (`python-flint`).
- [check_output.txt](check_output.txt): recorded standard output of `verify.py`.
- [log.md](log.md): brief record of construction and verification.

Run from this directory (tested with CPython 3.13.18, SymPy 1.14.0, `python-flint` 0.9.0):

```sh
python -I -B -W error verify.py
```

The script exits with status 0 and prints the contents of `check_output.txt` (also under `-O`). Passing any extra argument exits with status 2.
