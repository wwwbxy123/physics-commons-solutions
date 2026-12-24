# PC-90819: right-endpoint bound for the infinite mixed-field Ising chain (partial result)

This is a **partial result** toward Milestone 1 of PC-90819. It does **not** prove Milestone 1 (which allows arbitrarily small decay rate $\mu > 0$), Milestone 2, or the full Task.

For the infinite mixed-field Ising chain $H_{g,h} = \sum_{x \in \mathbb{Z}} (Z_x Z_{x+1} + g X_x + h Z_x)$ with $g \neq 0$ and $h \neq 0$, [PROOF.md](PROOF.md) proves a weighted right-endpoint lower bound $\|q^R (K - i\lambda) A\|_2 \ge c \|q^R A\|_2$ ($K = [H, \cdot]/(2i)$) uniformly in all real $\lambda$:

- analytically for every $q > 1$ satisfying condition (1) (for instance $q = 2 + |g| + (2 + 2|h| + 3h^2)/|g|$), and
- at $|g| = |h| = 1$ for $q = 3/2$ with $c = 36000/341613888 = 375/3558478$, via an exact $63 \times 63$ integer Gram-matrix certificate.

Consequences:
1. Every nonzero centered $L^2$ solution of $(K - i\lambda) A = 0$ (including every centered $\tau_t$-invariant vector in $L^2$, and every centered $L^2$ eigenoperator) obeys the one-sided right-endpoint shell lower bound $a_n^2 + a_{n+1}^2 \ge C_A q^{-2n}$ for all sufficiently large $n$, with no decay assumption on the left tail. In particular, every conserved operator as in Milestone 1 with $\mu \ge \log q$ (inclusive) is a multiple of the identity.
2. Every centered local operator $A$ supported on $[a, b]$ ($M = b - a + 1$ sites) satisfies $\|[H, A]\|_2 \ge \sqrt{2}\, c\, q^{-1 - (b-a)/2} \|A\|_2 = \sqrt{2}\, c\, q^{-(M+1)/2} \|A\|_2$.

## Files and verification

- [PROOF.md](PROOF.md): self-contained analytic proof and interpretation of the integer certificate.
- [verify.py](verify.py): exact integer fraction-free (Bareiss) checker for the $63 \times 63$ certificate at $g = h = 1$, $q = 3/2$ (Python 3 standard library only, no external packages, no floating-point arithmetic).
- [check_output.txt](check_output.txt): recorded standard output of `verify.py`.
- [log.md](log.md): brief record of construction and verification.

Run from this directory:

```sh
python3 -I -B -W error verify.py
```

The script exits with status 0 and prints the contents of `check_output.txt` (also under `-O`). Passing any extra argument exits with status 2. Note that `verify.py` certifies the $g = h = 1$, $q = 3/2$ matrix positivity and norm bound; the general $(g, h)$ proof and the operator-theoretic reduction are checked by reading `PROOF.md`.
