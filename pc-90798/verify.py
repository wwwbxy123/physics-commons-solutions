"""Exact algebra checks accompanying the pre-catastrophe argument."""

import argparse


def main():
    argparse.ArgumentParser(description=__doc__, allow_abbrev=False).parse_args()
    import sympy as s

    def zero(label, expr):
        reduced = s.cancel(s.together(expr))
        if reduced != 0:
            raise ArithmeticError(f"{label}: nonzero remainder {reduced}")
        print(f"ok  {label}")

    i = s.I
    a, v, ax, vx = s.symbols("a v ax vx", real=True)
    amp_t = -v * ax - a * vx / 2
    vel_t = -v * vx + 2 * a * ax / (1 + a**2)**2
    angle_deriv = 2 / (1 + a**2)
    speed = a / (1 + a**2)
    for sign, name in [(1, "R"), (-1, "S")]:
        left = angle_deriv * amp_t + sign * i * vel_t
        right = (i * v + sign * speed) * i * (angle_deriv * ax + sign * i * vx)
        zero(f"diagonal equation for {name}", left - right)

    L, M, P, Q, Lp, Mq = s.symbols("L M P Q Lp Mq")
    cross = (-Mq * P + Lp * Q) / (M + L)
    zero("closed space form", Mq * P + M * cross - Lp * Q + L * cross)
    jac = s.Matrix([[M * P, L * Q], [P, -Q]])
    zero("characteristic determinant", jac.det() + (L + M) * P * Q)
    scaled = s.Matrix([[-1, -L], [1, -M]]) * jac * s.diag(-1, 1)
    difference = scaled - (L + M) * s.diag(P, Q)
    if difference != s.zeros(2):
        if any(s.expand(x) != 0 for x in difference):
            raise ArithmeticError("wrong shifted linear part")
    print("ok  shifted linear part")

    e, k, z, w, h = s.symbols("e k z w h", positive=True)
    theta = s.pi / 6
    G = theta / (1 - e**4 * z**2) + 2 * e**2 / (1 - z**2)
    for order, term in enumerate([(G - theta) / e, s.diff(G, z), e * s.diff(G, z, 2)]):
        edge = s.cancel(term.subs(z, 1 - e * k)).subs(e, 0)
        zero(f"pole scaling, order {order}", edge - s.factorial(order) / k**(order + 1))
    alpha = s.Rational(1, 2) + s.cos(theta) / 4
    beta = 1 - alpha
    zero("positive speed gap", alpha - beta - s.sqrt(3) / 4)
    zero("background speed", s.sin(theta) / 2 - s.Rational(1, 4))
    zero("tail monotonicity margin", 1 - 3 * s.tan(theta / 2)**2 - (12 * s.sqrt(3) - 20))
    if 12**2 * 3 <= 20**2:
        raise ArithmeticError("tail monotonicity fails")

    lam, X = s.symbols("lam X", positive=True)
    zero("outer root transform", lam / w**2 - (w + lam / w) / w + 1)
    zero("real deficit kernel", 1 / h - h / (h**2 + X**2) - X**2 / (h * (h**2 + X**2)))
    di, ai, root = s.symbols("di ai root", positive=True)
    yi = (root - di) / (2 * ai)
    zero("quadratic inverse", di * yi + ai * yi**2 - (root**2 - di**2) / (4 * ai))
    zero("quadratic inverse derivative", di + 2 * ai * yi - root)
    ell = s.symbols("ell", positive=True)
    norm = ell * a / 4 + a / (ell * (1 + a**2)**2)
    weight = 2 / (1 + a**2)
    zero("matched logarithmic norm", norm.subs(ell, weight) - speed)
    zero("stationarity in the weight", s.diff(norm, ell).subs(ell, weight))
    zero("matched amplitude derivative", s.diff(norm, a).subs(ell, weight) - s.diff(speed, a))

    u, Tu, Tv, Vp = s.symbols("u Tu Tv Vp")
    Xu, Xv = v * Tu + Vp * Tv, v * Tv - u * Tu
    zero("inverse mass equation", -Xv + v * Tv - u * Tu)
    zero("inverse velocity equation", Xu - v * Tu - Vp * Tv)
    zero("potential equation", Xu - v * Tu + Vp * (-u * Tv) / u)
    tpp, gp = s.symbols("tpp gp")
    zero("third derivative sign factor", -u * tpp * ((i / gp)**2 + (-i / (-gp))**2) - 2 * u * tpp / gp**2)

    eps, V, A, Ax, Axx = s.symbols("eps V A Ax Axx")
    At = -v * Ax - A * vx / 2 + i * eps * Axx / 2
    phase_t = V - v**2 / 2
    psi_t = At + i * A * phase_t / eps
    psi_xx = Axx + 2 * i * Ax * v / eps + i * A * vx / eps - A * v**2 / eps**2
    zero("reconstructed Schrodinger equation", i * eps * psi_t + eps**2 * psi_xx / 2 + V * A)
    y, yx, er = s.symbols("y yx er", real=True)
    current = s.im((a - i * y) * (er * (ax + i * yx) + i * v * (a + i * y)))
    zero("reconstructed current", current - (a**2 + y**2) * v - er * (a * yx - y * ax))
    print("Algebra checks passed. The analytic estimates are proved in PROOF.md.")


if __name__ == "__main__":
    main()
