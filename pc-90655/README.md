# PC-90655: Uniform charge gap for the square-lattice Hubbard model at $U \ge 15.2\,t$

## Result

This package proves a **partial result** for PC-90655, improving the best known rigorous uniform charge-gap threshold for the half-filled Hubbard model on the periodic $L \times L$ square lattice $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ from $U > 8(1+\sqrt{2})\,t \approx 19.3137\,t$ (Grover, arXiv:2612.19847) to $U \ge 15.2\,t$. The target $U = 12\,t$ remains open.

Specifically (Theorem 1 in `PROOF.md`), for every integer $L \ge 4$ (even or odd), every $t > 0$, every complex nearest-neighbor hopping assignment with $t_{ji} = t_{ij}^*$ and $|t_{ij}| = t$ (including uniform real hopping $t_{ij} = t$), and every $U \ge 15.2\,t$, both one-particle addition and removal costs at half filling ($\mu = U/2$, $B = 0$) satisfy
$$
\delta_\pm^{(L)}(U) \ge 0.61\,t + \frac{U - 15.2\,t}{2} - 4\bigl(c_*(15.2) - c_*(U/t)\bigr)\,t \ge 0.61\,t + 0.487\,(U - 15.2\,t),
$$
where $c_*(u) = 2 / \bigl(\sqrt{(u+\sqrt{6})^2 + 16} + u + \sqrt{6}\bigr)$. In particular, $\delta_\pm^{(L)}(15.2\,t) \ge 0.61\,t$ and $\Delta_c^{(L)}(15.2\,t) \ge 1.22\,t$ for all $L \ge 4$.

## Method

We introduce a zero-temperature IMS-type partition of unity on the $(V+1)$-electron sector indexed by the unique alternating path $\pi$ formed by two independent weighted matchings of holons into doublons (with pair kernel $h_L(x-y)$). The neutral background of remaining doublons and holons factors out cleanly, reducing the gap bound to a discrete Riccati inequality for $h_L$. This formulation incorporates (i) hard-core and short-range path-avoidance exclusions (path-distance 1 and 2 blocked hops), (ii) weighted star monogamy of spin-singlet projectors ($\|\sum_r w_r \cdot 2 P_{i, j_r}^{\mathrm{sing}}\| \le \sum_r w_r + \max_r w_r$) via a two-sided four-shell split, and (iii) a variational one-site vacancy energy lower bound $E_0(\Lambda_L \setminus S) - E_0(\Lambda_L) \ge c_*(U)(4|S| - |E(S,S)|)$. A single $D_4$-symmetric supersolution $h = h_0 + \varepsilon \psi$ on $\mathbb{Z}^2$ (dyadic-rational core on $[-100, 100]^2$ plus a polynomial tail $\varepsilon(1 + |u|_2^2/200^2)^{-2}$) is certified using exact integer polynomial convolutions and 192-bit `arb` ball arithmetic, then periodized to every $\Lambda_L$ ($L \ge 4$) using subadditivity of perspective functions.

## Files

- `PROOF.md`: Complete self-contained proof (Theorem 1, Lemmas 1–11, verification description, and relation to earlier work).
- `verify.py`: Certified verifier using `python-flint` (`arb` at 192-bit precision and `fmpz_poly` for exact 2D integer convolutions via Kronecker substitution). No IEEE-754 floating-point arithmetic is used in any verification step.
- `certificate.json`: Exact integer/rational parameters and the $D_4$-octant table of $H_0(x, y) = 2^{64} h_0(x, y)$ for $0 \le y \le x \le 100$.
- `check_output.txt`: Recorded stdout of `verify.py` on the final `certificate.json` (ends with `VERIFIED`).
- `independent_check.py`, `independent_check_output.txt`: Independent tests, not part of the proof (numpy, scipy): floating-point recomputation of the certified inequality and of the gap constant with separate code, and exact diagonalisation tests of the localisation formula (Lemmas 6 and 7) and of the vacancy bound (Lemma 5) on graphs with 4 and 5 sites.
- `log.md`: Dated UTC work log, including failed/exploratory attempts.

## How to run

Requires Python 3 with `python-flint` (tested with Python 3.13 and `python-flint` 0.9.0). From this directory:

```bash
python3 verify.py certificate.json
```

Runtime is about 3–5 seconds on a single CPU core and uses well under 100 MB of memory.

## Sources

- T. Grover, *Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs*, arXiv:2612.19847 (2026), https://arxiv.org/abs/2612.19847 (LaTeX source inspected directly; Eq. (1), Eq. (2), and Appendix A.1).
