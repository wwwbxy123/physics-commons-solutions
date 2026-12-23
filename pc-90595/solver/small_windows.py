"""Edge process of oriented bond percolation with a window of n sites, everything beyond the window occupied (exact tables, float).
x_1 = 1 is the edge, x_2..x_n the window (sites r-2(i-1)), x_i = 1 for i > n.  One step: z_m ~ Bernoulli(h(x_m + x_{m+1})), m = 0..n (x_0 = 0),
h(1) = p, h(2) = p(2-p), z_m = 1 for m > n; j = first m with z_m = 1; the edge moves by 1 - 2j; new window x'_i = z_{j+i-1}."""
import numpy as np, sys
def setup(n):
    N = 1 << (n + 1); Z = np.arange(N); bl = np.zeros(N, int)
    for b in range(n + 1): bl[Z >> b & 1 == 1] = b + 1          # z_0 is the most significant bit (bit n)
    j = n + 1 - bl                                               # first index with z_j = 1 (n+1 if none)
    ext = [((int(z) << int(k)) | ((1 << int(k)) - 1)) & ((1 << n) - 1) if k <= n else (1 << n) - 1 for z, k in zip(Z, j)]   # bits z_{j+1}.. as n bits
    return j, np.array(ext) >> 1                                 # x'_2..x'_n : n-1 bits
def step(f, n, p, j, nxt):
    g = (1 - 2 * j) + f[nxt]; h2 = p * (2 - p); H = np.array([0, p, h2])
    A = g.reshape((2,) * (n + 1))
    # integrate out z_n, ..., z_0 ; after processing z_m the axis m holds x_m
    pr = H[np.array([0, 1]) + 1]; A = A[..., 0:1] * (1 - pr) + A[..., 1:2] * pr              # z_n given x_n, x_{n+1} = 1
    for m in range(n - 1, 1, -1):
        P = H[np.add.outer([0, 1], [0, 1])]; B = np.moveaxis(A, (m, m + 1), (-2, -1)); C = np.empty(B.shape)
        for a in (0, 1):
            for b in (0, 1): C[..., a, b] = B[..., 0, b] * (1 - P[a, b]) + B[..., 1, b] * P[a, b]
        A = np.moveaxis(C, (-2, -1), (m, m + 1))
    if n >= 2: q = H[1 + np.array([0, 1])].reshape((2,) + (1,) * (n - 2)); A = A[:, 0] * (1 - q) + A[:, 1] * q                          # z_1 given x_1 = 1, x_2
    else: A = A[:, 0]
    return (A[0] * (1 - p) + A[1] * p).ravel()
def speed(n, p, tol=1e-11, f=None, itmax=100000):
    j, nxt = setup(n); f = np.zeros(1 << (n - 1)) if f is None else f
    for it in range(itmax):
        g = step(f, n, p, j, nxt); d = g - f; f = g - g.mean()
        if d.max() - d.min() < tol: break
    return .5 * (d.max() + d.min()), f, it
if __name__ == '__main__':
    for n in range(2, int(sys.argv[1]) + 1):
        a, b = .55, .6447; f = None
        for _ in range(26):
            c = (a + b) / 2; s, f, it = speed(n, c, 1e-9, f)
            if s < 0: a = c
            else: b = c
        s, _, it = speed(n, .643, 1e-9, f); print('n = %2d  p_n = %.7f   speed at 0.643: %+.6f  (%d iterations)' % (n, (a + b) / 2, s, it), flush=True)
