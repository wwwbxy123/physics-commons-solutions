"""Exact verification suite for PC-90834.

Checks all algebraic identities, exact interval-arithmetic certificates
(using python-flint arb balls and exact Fractions, with zero float literals),
and multiscale quenched-percolation threshold inequalities.
"""

from fractions import Fraction
import sys

from flint import arb, ctx


def fail(msg):
  sys.stderr.write("VERIFICATION FAILED: " + msg + "\n")
  sys.exit(1)


def require(cond, msg):
  if not cond:
    fail(msg)


def frac_to_arb(fr):
  return arb(fr.numerator) / arb(fr.denominator)


def iv_from_fracs(lo_fr, hi_fr):
  return frac_to_arb(lo_fr).union(frac_to_arb(hi_fr))


def check_1_benchmarks():
  ctx.dps = 50
  tc_2d = arb(2) / (arb(1) + arb(2).sqrt()).log()
  tdob_2d = arb(4) / arb(3).log()
  tdob_3d = arb(4) / arb(2).log()

  require(
      frac_to_arb(Fraction(2269185, 1000000)) < tc_2d
      and tc_2d < frac_to_arb(Fraction(2269186, 1000000)),
      "2D T_c enclosure failed",
  )
  require(
      frac_to_arb(Fraction(3640956, 1000000)) < tdob_2d
      and tdob_2d < frac_to_arb(Fraction(3640957, 1000000)),
      "2D Dobrushin threshold enclosure failed",
  )
  require(
      frac_to_arb(Fraction(5770780, 1000000)) < tdob_3d
      and tdob_3d < frac_to_arb(Fraction(5770781, 1000000)),
      "3D Dobrushin threshold enclosure failed",
  )

  t_be_2d = frac_to_arb(Fraction(1000, 513))
  t_as_2d = frac_to_arb(Fraction(59, 20))
  t_be_3d = frac_to_arb(Fraction(67, 20))
  require(t_be_2d < frac_to_arb(Fraction(195, 100)), "T_BE_2D >= 1.95")
  require(t_be_2d < tc_2d, "T_BE_2D >= T_c(Z^2)")
  require(t_as_2d < tdob_2d, "T_AS_2D >= T_Dob(Z^2)")
  require(t_be_3d < frac_to_arb(Fraction(45, 10)), "T_BE_3D >= 4.5")
  require(t_be_3d < tdob_3d, "T_BE_3D >= T_Dob(Z^3)")

  print(
      "Check 1 OK: T_c(Z^2) in (2.269185, 2.269186), "
      "T_Dob(Z^2) in (3.640956, 3.640957), "
      "T_Dob(Z^3) in (5.770780, 5.770781)."
  )


def share_2d_frac(sh_val, is_sat, wu_fracs):
  if sh_val == 4 or sh_val == -4:
    return Fraction(1, 4)
  if sh_val == 2:
    w = wu_fracs[2]
    return (Fraction(1, 1) - w) / Fraction(3, 1) if is_sat else w
  if sh_val == 0:
    w = wu_fracs[1]
    return (Fraction(1, 1) - Fraction(2, 1) * w) / Fraction(2, 1) if is_sat else w
  w = wu_fracs[0]
  return (Fraction(1, 1) - Fraction(3, 1) * w) if is_sat else w


def build_3x3_torus_J(kind):
  n_sites = 9
  J = [[0] * n_sites for _ in range(n_sites)]
  for x in range(3):
    for y in range(3):
      u = x * 3 + y
      v1 = ((x + 1) % 3) * 3 + y
      v2 = x * 3 + ((y + 1) % 3)
      if kind == "uniform":
        s1, s2 = 1, 1
      elif kind == "pi_flux":
        s1 = 1 if (y % 2 == 0) else -1
        s2 = 1
      else:
        s1 = 1 if ((x * 5 + y * 3 + 1) % 2 == 0) else -1
        s2 = 1 if ((x * 7 + y * 2) % 2 == 0) else -1
      J[u][v1] = s1
      J[v1][u] = -s1
      J[u][v2] = s2
      J[v2][u] = -s2
  return J


def check_2_finite_spin_identities():
  ctx.dps = 40
  tol = frac_to_arb(Fraction(1, 10**28))
  beta = frac_to_arb(Fraction(1, 2))  # T = 2 < T_c(Z^2)
  psi_fracs = [
      Fraction(1, 1),
      Fraction(11, 10),
      Fraction(1, 1),
      Fraction(9, 10),
      Fraction(4, 5),
  ]
  wu_fracs = [Fraction(1, 5), Fraction(3, 8), Fraction(39, 100)]
  psi_arb = [frac_to_arb(p) for p in psi_fracs]

  # 2a. Verify on 3x3 periodic one-way tori (3 distinct orientations, 512 states)
  n_sites = 9
  dim = 1 << n_sites
  # Deterministic non-trivial test function f on {+-1}^9 in exact Fractions
  f_frac = [
      Fraction(((s * 37 + 13) ^ (s >> 3)) % 19 - 9, 10) for s in range(dim)
  ]
  f_arb = [frac_to_arb(v) for v in f_frac]

  # Exact Fraction check of w_{x,i} == +sx * si * w_{i,x}
  v_frac = [[Fraction(0, 1)] * n_sites for _ in range(dim)]
  for s in range(dim):
    for x in range(n_sites):
      sp = s | (1 << x)
      sm = s & ~(1 << x)
      v_frac[s][x] = (f_frac[sp] - f_frac[sm]) / Fraction(2, 1)

  for s in range(dim):
    for x in range(n_sites):
      sx = 1 if ((s >> x) & 1) else -1
      for i in range(n_sites):
        if i == x:
          continue
        si = 1 if ((s >> i) & 1) else -1
        w_xi = v_frac[s ^ (1 << x)][i] - v_frac[s][i]
        w_ix = v_frac[s ^ (1 << i)][x] - v_frac[s][x]
        require(
            w_xi == Fraction(sx * si, 1) * w_ix,
            "Exact mixed-derivative sign identity failed",
        )

  v_arb = [[frac_to_arb(v_frac[s][x]) for x in range(n_sites)] for s in range(dim)]

  for kind in ("uniform", "pi_flux", "mixed"):
    J = build_3x3_torus_J(kind)
    # Precompute h, sh, c, psi
    h_int = [[0] * n_sites for _ in range(dim)]
    sh_int = [[0] * n_sites for _ in range(dim)]
    c_arb = [[arb(0)] * n_sites for _ in range(dim)]
    p_arb = [[arb(0)] * n_sites for _ in range(dim)]
    for s in range(dim):
      spins = [1 if ((s >> i) & 1) else -1 for i in range(n_sites)]
      for i in range(n_sites):
        hi = 0
        for j in range(n_sites):
          if J[i][j] != 0:
            hi += J[i][j] * spins[j]
        h_int[s][i] = hi
        shi = spins[i] * hi
        sh_int[s][i] = shi
        c_arb[s][i] = arb(1) / (arb(1) + (arb(2) * beta * arb(shi)).exp())
        p_arb[s][i] = psi_arb[(shi + 4) // 2]

    def apply_L(arr):
      out = [arb(0)] * dim
      for s in range(dim):
        acc = arb(0)
        for i in range(n_sites):
          acc += c_arb[s][i] * (arr[s ^ (1 << i)] - arr[s])
        out[s] = acc
      return out

    Lf = apply_L(f_arb)
    D_Lf = [[arb(0)] * n_sites for _ in range(dim)]
    for s in range(dim):
      for x in range(n_sites):
        sp = s | (1 << x)
        sm = s & ~(1 << x)
        D_Lf[s][x] = (Lf[sp] - Lf[sm]) / arb(2)

    # Check commutator identity (1) for every site x and every state s
    for x in range(n_sites):
      vx_col = [v_arb[s][x] for s in range(dim)]
      L_vx = apply_L(vx_col)
      nbrs_x = [i for i in range(n_sites) if J[i][x] != 0]
      for s in range(dim):
        sx = 1 if ((s >> x) & 1) else -1
        rhs = L_vx[s] - v_arb[s][x]
        for i in nbrs_x:
          hi0 = h_int[s][i] - J[i][x] * sx
          b_ix = (
              (beta * arb(hi0 + J[i][x])).tanh()
              - (beta * arb(hi0 - J[i][x])).tanh()
          ) / arb(2)
          rhs += b_ix * v_arb[s ^ (1 << x)][i]
        require(
            abs(D_Lf[s][x] - rhs) < tol,
            "Commutator identity (1) failed on 3x3 " + kind,
        )

    # Check Bakry-Emery edge decomposition H_exact == H_edge + H_nonnbr
    H_exact = [arb(0)] * dim
    for x in range(n_sites):
      pv2 = [p_arb[s][x] * v_arb[s][x] * v_arb[s][x] for s in range(dim)]
      L_pv2 = apply_L(pv2)
      for s in range(dim):
        H_exact[s] += -L_pv2[s] + arb(2) * p_arb[s][x] * v_arb[s][x] * D_Lf[s][x]

    H_nonnbr = [arb(0)] * dim
    for s in range(dim):
      acc = arb(0)
      for x in range(n_sites):
        for y in range(n_sites):
          if y != x and J[x][y] == 0:
            dv = v_arb[s ^ (1 << y)][x] - v_arb[s][x]
            acc += -c_arb[s][y] * p_arb[s][x] * dv * dv
      H_nonnbr[s] = acc
      require(not (H_nonnbr[s] > arb(0)), "H_nonnbr positive on 3x3 " + kind)

    H_edge = [arb(0)] * dim
    for x in range(n_sites):
      for i in range(n_sites):
        if J[i][x] == 1:
          require(J[x][i] == -1, "Non-antisymmetric edge in 3x3 " + kind)
          for s in range(dim):
            sx = 1 if ((s >> x) & 1) else -1
            si = 1 if ((s >> i) & 1) else -1
            sgn = sx * si
            hx0 = h_int[s][x] + si
            hi0 = h_int[s][i] - sx
            b1 = ((beta * arb(hi0 + 1)).tanh() - (beta * arb(hi0 - 1)).tanh()) / arb(2)
            b2 = ((beta * arb(hx0 + 1)).tanh() - (beta * arb(hx0 - 1)).tanh()) / arb(2)
            px = p_arb[s][x]
            pi = p_arb[s][i]
            px_fi = p_arb[s ^ (1 << i)][x]
            pi_fx = p_arb[s ^ (1 << x)][i]
            px_fx = p_arb[s ^ (1 << x)][x]
            pi_fi = p_arb[s ^ (1 << i)][i]
            dpx = px_fi - px
            dpi = pi_fx - pi
            cx = c_arb[s][x]
            ci = c_arb[s][i]
            Dx = px + cx * (px_fx - px) / arb(2)
            Di = pi + ci * (pi_fi - pi) / arb(2)
            wx = frac_to_arb(share_2d_frac(sh_int[s][x], sgn == -1, wu_fracs))
            wi = frac_to_arb(share_2d_frac(sh_int[s][i], sgn == 1, wu_fracs))
            vx = v_arb[s][x]
            vi = v_arb[s][i]
            w = v_arb[s ^ (1 << i)][x] - vx
            edge_val = (
                -arb(2) * wx * Dx * vx * vx
                - arb(2) * wi * Di * vi * vi
                - ci * dpx * vx * vx
                - cx * dpi * vi * vi
                + arb(2) * (px * b1 - pi * b2) * vx * vi
                + arb(2) * (arb(sgn) * px * b1 - ci * dpx) * vx * w
                + arb(2) * (-pi * b2 - arb(sgn) * cx * dpi) * vi * w
                - (ci * px_fi + cx * pi_fx) * w * w
            )
            H_edge[s] += edge_val

    gamma_cert = frac_to_arb(Fraction(3, 100))
    for s in range(dim):
      require(
          abs(H_exact[s] - (H_edge[s] + H_nonnbr[s])) < tol,
          "Edge decomposition H_exact != H_edge + H_nonnbr on 3x3 " + kind,
      )
      energy_s = arb(0)
      for x in range(n_sites):
        energy_s += p_arb[s][x] * v_arb[s][x] * v_arb[s][x]
      require(
          H_exact[s] < -arb(2) * gamma_cert * energy_s + tol,
          "Pointwise Bakry-Emery decay violated on 3x3 " + kind,
      )

  # 2b. Verify on open 2x2x2 cube in Z^3 with frozen exterior boundary (256 states)
  # Each site in {0,1}^3 has 3 internal one-way neighbors and 3 frozen exterior spins (+1).
  n3 = 8
  dim3 = 1 << n3
  beta3 = frac_to_arb(Fraction(1, 4))  # T = 4 < T_c(Z^3) ~ 4.5115
  J3 = [[0] * n3 for _ in range(n3)]
  # Fixed exterior field sum at each of the 8 corners (3 frozen exterior one-way bonds)
  ext_field = [0] * n3
  for x in range(2):
    for y in range(2):
      for z in range(2):
        u = (x << 2) | (y << 1) | z
        # Internal edges along +x, +y, +z
        if x == 0:
          v = (1 << 2) | (y << 1) | z
          J3[u][v] = 1
          J3[v][u] = -1
        if y == 0:
          v = (x << 2) | (1 << 1) | z
          J3[u][v] = 1
          J3[v][u] = -1
        if z == 0:
          v = (x << 2) | (y << 1) | 1
          J3[u][v] = 1
          J3[v][u] = -1
        # 3 frozen exterior neighbors (spins = +1), alternating +/-1 couplings
        ext_field[u] = (1 if x == 0 else -1) + (1 if y == 0 else -1) + (1 if z == 0 else -1)

  f3 = [frac_to_arb(Fraction(((s * 29 + 7) % 17) - 8, 10)) for s in range(dim3)]
  v3 = [[arb(0)] * n3 for _ in range(dim3)]
  h3 = [[0] * n3 for _ in range(dim3)]
  c3 = [[arb(0)] * n3 for _ in range(dim3)]
  for s in range(dim3):
    spins = [1 if ((s >> i) & 1) else -1 for i in range(n3)]
    for i in range(n3):
      sp = s | (1 << i)
      sm = s & ~(1 << i)
      v3[s][i] = (f3[sp] - f3[sm]) / arb(2)
      hi = ext_field[i]
      for j in range(n3):
        if J3[i][j] != 0:
          hi += J3[i][j] * spins[j]
      h3[s][i] = hi
      c3[s][i] = arb(1) / (arb(1) + (arb(2) * beta3 * arb(spins[i] * hi)).exp())

  def apply_L3(arr):
    out = [arb(0)] * dim3
    for s in range(dim3):
      acc = arb(0)
      for i in range(n3):
        acc += c3[s][i] * (arr[s ^ (1 << i)] - arr[s])
      out[s] = acc
    return out

  Lf3 = apply_L3(f3)
  H3_exact = [arb(0)] * dim3
  H3_edge = [arb(0)] * dim3
  H3_nonnbr = [arb(0)] * dim3
  for x in range(n3):
    v2 = [v3[s][x] * v3[s][x] for s in range(dim3)]
    Lv2 = apply_L3(v2)
    for s in range(dim3):
      sp = s | (1 << x)
      sm = s & ~(1 << x)
      dlf_x = (Lf3[sp] - Lf3[sm]) / arb(2)
      H3_exact[s] += -Lv2[s] + arb(2) * v3[s][x] * dlf_x
      # 3 frozen boundary edges at x each contribute -2 * (1/6) * v_x^2 = -v_x^2 / 3
      H3_edge[s] += -v3[s][x] * v3[s][x]
      for y in range(n3):
        if y != x and J3[x][y] == 0:
          dv = v3[s ^ (1 << y)][x] - v3[s][x]
          H3_nonnbr[s] += -c3[s][y] * dv * dv
  for x in range(n3):
    for i in range(n3):
      if J3[i][x] == 1:
        for s in range(dim3):
          sx = 1 if ((s >> x) & 1) else -1
          si = 1 if ((s >> i) & 1) else -1
          sgn = sx * si
          hx0 = h3[s][x] + si
          hi0 = h3[s][i] - sx
          b1 = ((beta3 * arb(hi0 + 1)).tanh() - (beta3 * arb(hi0 - 1)).tanh()) / arb(2)
          b2 = ((beta3 * arb(hx0 + 1)).tanh() - (beta3 * arb(hx0 - 1)).tanh()) / arb(2)
          vx = v3[s][x]
          vi = v3[s][i]
          w = v3[s ^ (1 << i)][x] - vx
          H3_edge[s] += (
              -(vx * vx + vi * vi) / arb(3)
              + arb(2) * (b1 - b2) * vx * vi
              + arb(2) * (arb(sgn) * b1 * vx - b2 * vi) * w
              - (c3[s][i] + c3[s][x]) * w * w
          )

  gamma3 = frac_to_arb(Fraction(1, 100))
  for s in range(dim3):
    require(
        abs(H3_exact[s] - (H3_edge[s] + H3_nonnbr[s])) < tol,
        "3D open-cube Bakry-Emery edge decomposition failed",
    )
    require(not (H3_nonnbr[s] > arb(0)), "3D open-cube H_nonnbr positive")
    e3 = arb(0)
    for x in range(n3):
      e3 += v3[s][x] * v3[s][x]
    require(
        H3_exact[s] < -arb(2) * gamma3 * e3 + tol,
        "3D open-cube pointwise Bakry-Emery decay violated",
    )

  print(
      "Check 2 OK: Exact commutator, mixed-derivative sign, and Bakry-Emery "
      "edge identities verified on 3x3 2D one-way tori (3 orientations, 512 "
      "states) and open 2x2x2 3D cube with frozen boundary (256 states)."
  )


def certify_2d_be_interval(b_lo, b_hi, n_sub, psi_fracs, wu_fracs, eps_frac, gamma_req):
  psi = [frac_to_arb(p) for p in psi_fracs]
  eps = frac_to_arb(eps_frac)
  rhos = [(-arb(2) * eps).exp(), arb(1), (arb(2) * eps).exp()]
  gamma_a = frac_to_arb(gamma_req)

  # Exact Fraction partition-of-unity & positivity check
  for sh_val, n_sat, n_unsat in [(-4, 0, 4), (-2, 1, 3), (0, 2, 2), (2, 3, 1), (4, 4, 0)]:
    total = Fraction(0, 1)
    if n_sat > 0:
      ws = share_2d_frac(sh_val, True, wu_fracs)
      require(ws > Fraction(0, 1), "Non-positive satisfied share")
      total += Fraction(n_sat, 1) * ws
    if n_unsat > 0:
      wu = share_2d_frac(sh_val, False, wu_fracs)
      require(wu > Fraction(0, 1), "Non-positive unsatisfied share")
      total += Fraction(n_unsat, 1) * wu
    require(total == Fraction(1, 1), "Edge shares do not sum to 1")

  # Check over n_sub subintervals
  min_dx_ratio_req = frac_to_arb(Fraction(9, 10))
  for k in range(n_sub):
    lo_f = b_lo + (b_hi - b_lo) * Fraction(k, n_sub)
    hi_f = b_lo + (b_hi - b_lo) * Fraction(k + 1, n_sub)
    b_iv = iv_from_fracs(lo_f, hi_f)

    # Check frozen-boundary ratio D_x / psi_x > 9/10 > gamma_req
    for sh in (-4, -2, 0, 2, 4):
      cx = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh)).exp())
      px = psi[(sh + 4) // 2]
      pm = psi[(-sh + 4) // 2]
      Dx = px + cx * (pm - px) / arb(2)
      require(Dx / px > min_dx_ratio_req, "D_x / psi_x below 9/10")

    for rho in rhos:
      for hx0 in (-3, -1, 1, 3):
        b2 = ((b_iv * arb(hx0 + 1)).tanh() - (b_iv * arb(hx0 - 1)).tanh()) / arb(2)
        for hi0 in (-3, -1, 1, 3):
          b1 = ((b_iv * arb(hi0 + 1)).tanh() - (b_iv * arb(hi0 - 1)).tanh()) / arb(2)
          for sx in (-1, 1):
            for si in (-1, 1):
              s = sx * si
              sh_x = sx * (hx0 - si)
              sh_i = si * (hi0 + sx)
              sh_x_fi = sx * (hx0 + si)
              sh_i_fx = si * (hi0 - sx)
              cx = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh_x)).exp())
              ci = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh_i)).exp())
              px = psi[(sh_x + 4) // 2]
              pi = psi[(sh_i + 4) // 2]
              px_fi = psi[(sh_x_fi + 4) // 2]
              pi_fx = psi[(sh_i_fx + 4) // 2]
              dpx = px_fi - px
              dpi = pi_fx - pi
              Dx = px + cx * (psi[(-sh_x + 4) // 2] - px) / arb(2)
              Di = pi + ci * (psi[(-sh_i + 4) // 2] - pi) / arb(2)
              wx = frac_to_arb(share_2d_frac(sh_x, s == -1, wu_fracs))
              wi = frac_to_arb(share_2d_frac(sh_i, s == 1, wu_fracs))
              C = (rho * ci * px_fi + cx * pi_fx) / arb(2)
              require(C > arb(0), "C <= 0")
              L1 = rho * (arb(s) * px * b1 - ci * dpx)
              L2 = -pi * b2 - arb(s) * cx * dpi
              q11 = rho * (-wx * Dx - ci * dpx / arb(2)) + (L1 * L1) / (arb(4) * C)
              q22 = (-wi * Di - cx * dpi / arb(2)) + (L2 * L2) / (arb(4) * C)
              q12 = (rho * px * b1 - pi * b2) / arb(2) + (L1 * L2) / (arb(4) * C)
              d1 = rho * wx * px
              d2 = wi * pi
              # Negative definiteness of Q + gamma * diag(d1, d2):
              # check a11 < 0, a22 < 0, and a11*a22 - q12^2 > 0 (Sylvester criterion!)
              a11 = q11 + gamma_a * d1
              a22 = q22 + gamma_a * d2
              require(a11 < arb(0), "Sylvester a11 >= 0 in 2D BE")
              require(a22 < arb(0), "Sylvester a22 >= 0 in 2D BE")
              require(a11 * a22 - q12 * q12 > arb(0), "Sylvester det <= 0 in 2D BE")


def certify_2d_two_way_M2(b_lo, b_hi, n_sub, psi_fracs, wu_fracs, eps_frac, m2_bound):
  psi = [frac_to_arb(p) for p in psi_fracs]
  eps = frac_to_arb(eps_frac)
  rhos = [(-arb(2) * eps).exp(), arb(1), (arb(2) * eps).exp()]
  m2_a = frac_to_arb(m2_bound)
  for k in range(n_sub):
    lo_f = b_lo + (b_hi - b_lo) * Fraction(k, n_sub)
    hi_f = b_lo + (b_hi - b_lo) * Fraction(k + 1, n_sub)
    b_iv = iv_from_fracs(lo_f, hi_f)
    for rho in rhos:
      for hx0 in (-3, -1, 1, 3):
        b2 = ((b_iv * arb(hx0 + 1)).tanh() - (b_iv * arb(hx0 - 1)).tanh()) / arb(2)
        for hi0 in (-3, -1, 1, 3):
          b1 = ((b_iv * arb(hi0 + 1)).tanh() - (b_iv * arb(hi0 - 1)).tanh()) / arb(2)
          for sx in (-1, 1):
            for si in (-1, 1):
              s = sx * si
              sh_x = sx * (hx0 + si)
              sh_i = si * (hi0 + sx)
              sh_x_fi = sx * (hx0 - si)
              sh_i_fx = si * (hi0 - sx)
              cx = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh_x)).exp())
              ci = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh_i)).exp())
              px = psi[(sh_x + 4) // 2]
              pi = psi[(sh_i + 4) // 2]
              px_fi = psi[(sh_x_fi + 4) // 2]
              pi_fx = psi[(sh_i_fx + 4) // 2]
              dpx = px_fi - px
              dpi = pi_fx - pi
              Dx = px + cx * (psi[(-sh_x + 4) // 2] - px) / arb(2)
              Di = pi + ci * (psi[(-sh_i + 4) // 2] - pi) / arb(2)
              wx = frac_to_arb(share_2d_frac(sh_x, s == 1, wu_fracs))
              wi = frac_to_arb(share_2d_frac(sh_i, s == 1, wu_fracs))
              C = (rho * ci * px_fi + cx * pi_fx) / arb(2)
              L1 = rho * (arb(s) * px * b1 - ci * dpx)
              L2 = pi * b2 - arb(s) * cx * dpi
              q11 = rho * (-wx * Dx - ci * dpx / arb(2)) + (L1 * L1) / (arb(4) * C)
              q22 = (-wi * Di - cx * dpi / arb(2)) + (L2 * L2) / (arb(4) * C)
              q12 = (rho * px * b1 + pi * b2) / arb(2) + (L1 * L2) / (arb(4) * C)
              # Verify Q <= m2_bound * diag(rho * px, pi) via Sylvester on Q - m2*D < 0
              a11 = q11 - m2_a * rho * px
              a22 = q22 - m2_a * pi
              require(a11 < arb(0), "Two-way M2 bound a11 failed")
              require(a22 < arb(0), "Two-way M2 bound a22 failed")
              require(a11 * a22 - q12 * q12 > arb(0), "Two-way M2 bound det failed")


def check_3_2d_bakry_emery():
  ctx.dps = 50
  psi_unw = [Fraction(1, 1)] * 5
  wu_unw = [Fraction(1, 4)] * 3
  psi_w = [
      Fraction(1, 1),
      Fraction(11, 10),
      Fraction(1, 1),
      Fraction(9, 10),
      Fraction(4, 5),
  ]
  wu_w = [Fraction(1, 5), Fraction(3, 8), Fraction(39, 100)]

  certify_2d_be_interval(
      Fraction(0, 1),
      Fraction(9, 25),
      36,
      psi_unw,
      wu_unw,
      Fraction(1, 50),
      Fraction(1, 5),
  )
  certify_2d_be_interval(
      Fraction(9, 25),
      Fraction(513, 1000),
      153,
      psi_w,
      wu_w,
      Fraction(1, 50),
      Fraction(3, 100),
  )
  certify_2d_two_way_M2(
      Fraction(0, 1), Fraction(9, 25), 18, psi_unw, wu_unw, Fraction(1, 50), Fraction(4, 5)
  )
  certify_2d_two_way_M2(
      Fraction(9, 25), Fraction(513, 1000), 32, psi_w, wu_w, Fraction(1, 50), Fraction(4, 5)
  )
  print(
      "Check 3 OK: 2D Weighted Bakry-Emery certified via Sylvester criterion "
      "on beta in [0, 513/1000] (all T >= 1000/513 < 1.95 < T_c) with "
      "eps = 1/50, gamma_eps >= 3/100, D_x/psi_x > 9/10, and two-way M_2 < 4/5."
  )


def check_4_3d_bakry_emery():
  ctx.dps = 50
  b_max = Fraction(20, 67)  # T >= 3.35 << T_c(Z^3) ~ 4.5115
  eps = frac_to_arb(Fraction(1, 100))
  gamma_a = frac_to_arb(Fraction(1, 100))
  sixth = frac_to_arb(Fraction(1, 6))
  rhos = [(-arb(2) * eps).exp(), arb(1), (arb(2) * eps).exp()]
  n_sub = 30
  for k in range(n_sub):
    b_iv = iv_from_fracs(b_max * Fraction(k, n_sub), b_max * Fraction(k + 1, n_sub))
    for rho in rhos:
      for hx0 in (-5, -3, -1, 1, 3, 5):
        b2 = ((b_iv * arb(hx0 + 1)).tanh() - (b_iv * arb(hx0 - 1)).tanh()) / arb(2)
        for hi0 in (-5, -3, -1, 1, 3, 5):
          b1 = ((b_iv * arb(hi0 + 1)).tanh() - (b_iv * arb(hi0 - 1)).tanh()) / arb(2)
          for sx in (-1, 1):
            for si in (-1, 1):
              s = sx * si
              sh_x = sx * (hx0 - si)
              sh_i = si * (hi0 + sx)
              cx = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh_x)).exp())
              ci = arb(1) / (arb(1) + (arb(2) * b_iv * arb(sh_i)).exp())
              C = (rho * ci + cx) / arb(2)
              L1 = rho * arb(s) * b1
              L2 = -b2
              q11 = -rho * sixth + (L1 * L1) / (arb(4) * C)
              q22 = -sixth + (L2 * L2) / (arb(4) * C)
              q12 = (rho * b1 - b2) / arb(2) + (L1 * L2) / (arb(4) * C)
              a11 = q11 + gamma_a * rho * sixth
              a22 = q22 + gamma_a * sixth
              require(a11 < arb(0), "3D Sylvester a11 >= 0")
              require(a22 < arb(0), "3D Sylvester a22 >= 0")
              require(a11 * a22 - q12 * q12 > arb(0), "3D Sylvester det <= 0")
  print(
      "Check 4 OK: 3D Unweighted Bakry-Emery certified via Sylvester criterion "
      "on beta in [0, 20/67] (all T >= 3.35) with eps = 1/100, gamma_eps >= 1/100."
  )


def check_5_antisync_lyapunov():
  ctx.dps = 50
  # Verify exact satisfaction identity sum_{i in Delta} a_i = 0 on 3x3 one-way torus
  J = build_3x3_torus_J("mixed")
  for mask in (1, 3, 7, 27, 85, 511):
    for s in (0, 17, 170, 341, 511):
      spins = [1 if ((s >> i) & 1) else -1 for i in range(9)]
      total_a = 0
      for i in range(9):
        if (mask >> i) & 1:
          hi_int = 0
          for j in range(9):
            if ((mask >> j) & 1) and J[i][j] != 0:
              hi_int += J[i][j] * spins[j]
          total_a += spins[i] * hi_int
      require(total_a == 0, "One-way satisfaction identity sum a_i != 0")

  # Certify Phi(Delta) = |Delta| + lam * P(Delta) on beta in [0, 20/59] (T >= 2.95)
  b_max = Fraction(20, 59)
  lam = frac_to_arb(Fraction(3, 25))
  c_mu = frac_to_arb(Fraction(-7, 10))
  drift_req = frac_to_arb(Fraction(-7, 1000))
  n_sub = 80

  for step in range(n_sub):
    lo_f = b_max * Fraction(step, n_sub)
    hi_f = b_max * Fraction(step + 1, n_sub)
    b_iv = iv_from_fracs(lo_f, hi_f)
    mu = c_mu * b_iv

    # Build certified arb bounds for all (k, he, hi) on b_iv directly.
    inf_terms = []
    for k in (1, 2, 3, 4):
      for he in range(-(4 - k), 4 - k + 1, 2):
        for hi in range(-k, k + 1, 2):
          r = abs(((b_iv * arb(he + hi)).tanh() - (b_iv * arb(he - hi)).tanh()) / arb(2))
          inf_terms.append((r / arb(k)) * (arb(1) + lam * arb(4 - 2 * k)))
    # Test every candidate inf_term in drift, since max_t dr(t) = max_t (...)!
    # Even cleaner: dr is linear and increasing in inf_edge (coeff d_out >= 0),
    # so dr(max_t term_t) = max_t dr(term_t)!! Zero float conversion!
    for d_in in range(5):
      d_out = 4 - d_in
      denom = arb(1) + lam * arb(d_out)
      heal_dphi = arb(-1) + lam * arb(d_in - d_out)
      for a in range(-d_in, d_in + 1, 2):
        for x in range(-d_out, d_out + 1, 2):
          r = (
              arb(1) / (arb(1) + (arb(2) * b_iv * arb(a + x)).exp())
              + arb(1) / (arb(1) + (arb(2) * b_iv * arb(a - x)).exp())
          )
          base = r * heal_dphi + mu * arb(a)
          if d_out == 0:
            require(base / denom < drift_req, "Anti-sync drift failed at d_out=0")
          else:
            for term in inf_terms:
              val = (base + arb(d_out) * term) / denom
              require(val < drift_req, "Anti-sync drift failed")

  print(
      "Check 5 OK: Anti-synchronized coupling Lyapunov Phi = |Delta| + (3/25)P "
      "certified on beta in [0, 20/59] (all T >= 2.95 < T_Dob) with drift < -7/1000."
  )


def check_6_multiscale_and_saw():
  ctx.dps = 50
  # 6a. Elementary 2D SAW threshold p > 2/3: 3*(1 - p) < 1
  p_saw = Fraction(2, 3)
  require(Fraction(3, 1) * (Fraction(1, 1) - p_saw) == Fraction(1, 1), "SAW threshold check")

  # 6b. Verify all multiscale quenched space-time oriented percolation inequalities
  # for d = 1, 2, 3 under the exponential-moment induction M_n(x, l) <= 1:
  # R_{n+1} = R_n^{d+1}, r = d+2, beta_d = d(d+1)(d+2) + 2,
  # H_n = ceil(exp(R_n^{(2d+1)/(2(d+1))})), c_0 = 1, c_{n+1} = c_n - 3 * R_n^{-1/(2(d+1))}.
  for d, r_min in ((1, 10**4), (2, 10**6), (3, 10**9)):
    r = d + 2
    beta_d = d * (d + 1) * (d + 2) + 2
    rm = arb(r_min)
    r_next = rm ** (d + 1)
    alpha = arb(2 * d + 1) / arb(2 * (d + 1))

    # (i) Quenched probability recursion: 3^{dr} * R^{d(d+1)r - r*beta_d} <= R^{-(d+1)*beta_d}
    require(
        r * beta_d - (d + 1) * beta_d - d * (d + 1) * r == 2,
        "Quenched exponent margin != 2",
    )
    require(arb(3) ** (d * r) < rm**2, "Quenched base constant 3^{dr} >= R_min^2")

    # (ii) Sum of decrements: sum_{n>=0} 3 * R_n^{-1/(2(d+1))} < 1/2
    x0 = rm ** (-arb(1) / arb(2 * (d + 1)))
    sum_dec = arb(3) * x0 / (arb(1) - x0**d)
    require(sum_dec < frac_to_arb(Fraction(1, 2)), "Decrement sum >= 1/2")

    # (iii) Light-ray simplex & 1-site buffer bounds at M >= M_min = 20*d:
    # For M >= 50*d*Lambda_clk*L + 2 and M >= 20*d, (M-1) >= (19/20)*M >= 47.5*d*Lambda_clk*L,
    # so 2*d*e*Lambda_clk*L / (M-1) < e/23. Check (23/e)*M^d*(e/23)^M < e^{-M}
    # and monotonicity d/M < ln(23/e^2), plus base-case tail sum < 1/8.
    m_min = arb(20 * d)
    e1 = arb(1).exp()
    ratio_lr = arb(23) / (e1 * e1)
    require(arb(d) / m_min < ratio_lr.log(), "Light-ray bound not strictly decreasing")
    lhs_lr = (arb(23) / e1).log() + arb(d) * m_min.log() - m_min * ratio_lr.log()
    require(lhs_lr < arb(0), "Light-ray 1-site buffer bound failed at M_min")
    q_tail = (arb(d + 2) - m_min).exp()
    tail_sum = (arb(3) ** d) * (arb(2 * (d + 2)) - m_min).exp() / (arb(1) - q_tail)
    require(tail_sum < frac_to_arb(Fraction(1, 8)), "Base-case light-ray tail >= 1/8")

    # (iv) Base case n = 0 (M_0 <= 1):
    # Spatial exit term: (4/3) * (3^d * e^2 + 1) * e^{-(R_0 + 1)} < 1/2
    w_last_sum = (arb(3) ** d) * arb(2).exp() + arb(1)
    base_spatial = (arb(4) / arb(3)) * w_last_sum * (-(rm + arb(1))).exp()
    require(base_spatial < frac_to_arb(Fraction(1, 2)), "Base case spatial exit >= 1/2")
    # Temporal survival term: R_0 - H_0 * ln(4) < -ln(2), using H_0 >= exp(R_0^alpha) > R_0^2
    # Check directly R_0^alpha > 2*ln(R_0) and R_0 - R_0^2 * ln(4) < -ln(2).
    require(rm**alpha > arb(2) * rm.log(), "H_0 lower bound exp(R^alpha) > R^2 failed")
    require(rm - rm**2 * arb(4).log() < -arb(2).log(), "Base case temporal survival >= 1/2")

    # (v) Induction Case 1 (M_{n+1}^{Case 1} <= 1/2):
    # Type G single-step factor: exp(-2 * R_n^alpha) < 1/4
    require(arb(2) * (rm**alpha) > arb(4).log(), "Case 1 Type G factor >= 1/4")
    # Macro-scale Case 1 exponent bound:
    # ln(F_end * (d+2) * (4/3)^{d+2} * B_n^{d+1}) + ln(2) < R_n^{d + 1 - 1/(2(d+1))}
    # where ln(H_{n+1}) <= ln(2) + R_n^{d + 1/2},
    # ln(B_n) <= ln(d+1) + ln(2) + R_n^{d+1/2} + d*ln(9*R_n) + 8*R_n + ln(3^d*e + 1),
    # ln(F_end) <= ln(2) + ln(2) + R_n^{d+1/2} + d*ln(3*R_{n+1}) + R_n + ln(3^d*e + 1).
    w_tilt1 = (arb(3) ** d) * e1 + arb(1)
    log_h_next = arb(2).log() + rm ** (arb(2 * d + 1) / arb(2))
    log_bn = (
        arb(d + 1).log()
        + log_h_next
        + arb(d) * (arb(9) * rm).log()
        + arb(8) * rm
        + w_tilt1.log()
    )
    log_fend = (
        arb(2).log()
        + log_h_next
        + arb(d) * (arb(3) * r_next).log()
        + rm
        + w_tilt1.log()
    )
    case1_pos = (
        log_fend
        + arb(d + 2).log()
        + arb(d + 2) * (arb(4) / arb(3)).log()
        + arb(d + 1) * log_bn
        + arb(2).log()
    )
    case1_neg = rm ** (arb(d + 1) - arb(1) / arb(2 * (d + 1)))
    require(case1_pos < case1_neg, "Case 1 macro-scale exponent bound failed")

    # (vi) Induction Case 2 (M_{n+1}^{Case 2} <= 1/2):
    # Union bound over good centers in B_{n+1}(x): (3*R_{n+1})^d * exp(-R_n/2) < 1/2
    union_c2 = ((arb(3) * r_next) ** d) * (-rm / arb(2)).exp()
    require(union_c2 < frac_to_arb(Fraction(1, 2)), "Case 2 good-box union bound >= 1/2")
    # H_n + 1 <= 2 * exp((1/4) * R_n^{d+1/2})
    require(rm**alpha < (rm ** (arb(2 * d + 1) / arb(2))) / arb(4), "H_n exponent check failed")
    # K_time * q_kill >= (1/8) * exp((1/2) * R_n^{d+1/2}) > 2*R_{n+1} + d*ln(3*R_{n+1}) + ln(2)
    lhs_c2 = (rm ** (arb(2 * d + 1) / arb(2))) / arb(2) - arb(8).log()
    rhs_c2 = (arb(2) * r_next + arb(d) * (arb(3) * r_next).log() + arb(2).log()).log()
    require(lhs_c2 > rhs_c2, "Case 2 kill exponent insufficient")

    # (vii) Origin extinction Subcase 2a and Subcase 2b margins:
    # Subcase 2b stops at ||x_m||_inf <= 8*R_n, giving exponent loss <= 8*R_n:
    # verify (1/8)*R_{n+1} > case1_neg + 8*R_n.
    require(r_next / arb(8) > case1_neg + arb(8) * rm, "Origin extinction Subcase 2b margin failed")
    # Subcase 2a: light-ray of length r >= ceil(R_{n+1}/3) gives tail
    # <= H_{n+1}*(3*R_{n+1})^d * (3^d * e^d / (1 - e^{-(M-d)})) * exp(-(M-d)*(R_{n+1}/3 - 1)) < exp(-R_{n+1}).
    m_eff = m_min - arb(d)
    log_sub2a_tail = (
        log_h_next
        + arb(d) * (arb(3) * r_next).log()
        + arb(d) * arb(3).log()
        + arb(d)
        - (arb(1) - (-m_eff).exp()).log()
        - m_eff * (r_next / arb(3) - arb(1))
    )
    require(log_sub2a_tail < -r_next, "Origin extinction Subcase 2a margin failed")

  print(
      "Check 6 OK: Multiscale quenched space-time percolation inequalities "
      "certified for d = 1 (R_min = 10^4, beta_1 = 8), d = 2 (R_min = 10^6, "
      "beta_2 = 26), and d = 3 (R_min = 10^9, beta_3 = 62), plus 2D SAW p > 2/3."
  )


def check_7_monotone_nogo():
  # 7a. Exact check on all 2^4 = 16 sign patterns of (J_{ij})_{j~i} in {+1,-1}^4
  # and all 2^4 = 16 neighbor spin configurations eta in {+1,-1}^4:
  # The pointwise supremum of monotone functions <= h_i(eta) is
  # h_i^*(eta) = inf_{eta' >= eta} h_i(eta') = sum_{j: J_{ij}=+1} eta_j - b_i^-(J).
  for j_mask in range(16):
    J_inc = [1 if ((j_mask >> k) & 1) else -1 for k in range(4)]
    b_minus = sum(1 for v in J_inc if v == -1)
    for e_mask in range(16):
      eta = [1 if ((e_mask >> k) & 1) else -1 for k in range(4)]
      min_h = 100
      for ep_mask in range(16):
        if (ep_mask & e_mask) != e_mask:
          continue
        ep = [1 if ((ep_mask >> k) & 1) else -1 for k in range(4)]
        h_val = sum(J_inc[k] * ep[k] for k in range(4))
        if h_val < min_h:
          min_h = h_val
      formula = sum(eta[k] for k in range(4) if J_inc[k] == 1) - b_minus
      require(min_h == formula, "Monotone envelope formula mismatch")

  # 7b. Exact reversible ferromagnetic external-field bound:
  # For any symmetric coupling J_tilde >= 0 on a one-way bond (J_{ij}=+1, J_{ji}=-1),
  # |1 - J_tilde| + |0 - J_tilde| >= 1, so combined with -b_i^-(J) each one-way bond
  # contributes <= -2 to h_i^{ext} + h_j^{ext}, forcing E_p[h_0^{ext}] <= -2*d*p.
  for jt in (
      Fraction(0, 1),
      Fraction(1, 4),
      Fraction(1, 2),
      Fraction(1, 1),
      Fraction(3, 2),
      Fraction(2, 1),
  ):
    require(abs(Fraction(1, 1) - jt) + abs(jt) >= Fraction(1, 1), "Reversible bond penalty < 1")

  # Verify exact hyperbolic identity cosh(A+B)*cosh(A-B) == cosh(A)^2 + sinh(B)^2
  # used in the self-contained free-energy strict lower bound of Theorem 3(b).
  ctx.dps = 40
  tol = frac_to_arb(Fraction(1, 10**30))
  for a_num in (-3, -1, 0, 2, 5):
    A = frac_to_arb(Fraction(a_num, 3))
    for b_num in (1, 2, 4):
      B = frac_to_arb(Fraction(b_num, 5))
      lhs = (A + B).cosh() * (A - B).cosh()
      rhs = A.cosh() ** 2 + B.sinh() ** 2
      require(abs(lhs - rhs) < tol, "Hyperbolic identity cosh(A+B)cosh(A-B) failed")

  print(
      "Check 7 OK: Exact monotone lower-envelope identity verified across all "
      "256 (J, eta) configurations, plus reversible bond penalty >= 1 and "
      "hyperbolic free-energy identity."
  )


def main(argv):
  if len(argv) != 1:
    sys.stderr.write("Usage: verify.py (takes no arguments)\n")
    sys.exit(2)
  check_1_benchmarks()
  check_2_finite_spin_identities()
  check_3_2d_bakry_emery()
  check_4_3d_bakry_emery()
  check_5_antisync_lyapunov()
  check_6_multiscale_and_saw()
  check_7_monotone_nogo()
  print("VERIFIED")


if __name__ == "__main__":
  main(sys.argv)
