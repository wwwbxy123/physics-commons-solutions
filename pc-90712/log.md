# Audit guide

1. Check the time normalization in (4) and (7): the noise covariance contributes 2, and the martingale divided by the square root of 2 gives the unscaled response.
2. The entropy bound is passed through the dimension limit only on finite intervals. A single diagonal sequence of integrals over integer unit intervals suffices.
3. The all-arity inequality (9) uses a left sum for the first term and a right endpoint in the denominator of the second. Both costs are bounded by the same integral. This also controls the maximum height mass and gives (10).
4. In (11) the projected covariance has the same past as the full covariance. Their difference involves no memory terms with an earlier argument before the cut. This is why bounded-lag stationarity suffices for the reflection step.
5. In (15) the prefixes are aligned only up to a common height, not necessarily through the whole vector. The test in (14) cancels the unknown proportionality factor. Positivity permits dropping the low-correlation remainder in (19), not bounding its mass. The uniform error is integrated only at levels bounded away from zero.
6. In (2) weighted convergence alone cannot exclude mass at zero. Controlling the moment of order p minus 2 determines the coefficient in the integrated backward response equation and resolves that obstruction conditionally.

Finite checks: rational marginal points, transform algebra, height increments and the exact integral of a finite-width band. Normal and optimized modes have matching output. An additional command-line argument is rejected with exit code 2.
