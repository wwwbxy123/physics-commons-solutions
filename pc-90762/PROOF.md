# A logarithmic obstruction to linear heat transport in steady two-dimensional Darcy convection

## Result

Write $R=\mathrm{Ra}$. In the periodic strip of height one, with the equations, boundary data and solution class stated below, **every steady solution** satisfies

$$
\frac{\mathrm{Nu}}{R}\le \frac{26244}{(\log R)^2},\qquad R\ge e^2.
\tag{1}
$$

The constant is independent of the horizontal period. This proves Milestone 1 of PC-90762. The proof uses two features together: convective transport preserves the streamfunction, and Darcy's law bounds the kinetic energy where the streamfunction is small. Integrating the resulting flux estimates over a logarithmic range of heights gives (1). No assertion of sharpness is made.

For general time dependence we prove a necessary condition for linear transport. Put $h=R^{-1/2}$, choose $eh\le H\le1$, and set $\ell=\log(H/h)$. Define

$$
\mathcal V_H=\limsup_{\tau\to\infty}\frac{1}{\tau R}
\int_1^{1+\tau}\!\int_0^H\langle |T_t|\rangle\,dy\,dt,
\qquad \langle f\rangle=L^{-1}\int_0^L f(x,y,t)\,dx.
$$

Here $y$ denotes the vertical coordinate. Then

$$
\frac{\mathrm{Nu}}{R}\le \max\left\{\frac{17^4}{\ell^2},\ 2\mathcal V_H\right\}.
\tag{2}
$$

The same holds at the upper plate. In particular, if $\mathrm{Nu}/R\ge c>0$, choose a fixed $M\ge e$ with $17^4/(\log M)^2<c$. For all $R\ge M^2$ we must have $\mathcal V_{M h}\ge c/2$ at each plate separately. We also rule out nonconductive translating waves of nonzero speed. These results do **not** decide (L) versus (S) for unrestricted time dependence.

## 1. Normalization and identities

Let $\varepsilon=R^{-1}$, $v=\varepsilon\mathbf u=(v_1,v_2)$ and $P=\varepsilon p$, leaving time unchanged. On $(\mathbb R/L\mathbb Z)\times(0,1)$ the equations are

$$
v+\nabla P=T e_y,\qquad \nabla\cdot v=0,\qquad
F=vT-\varepsilon\nabla T,\qquad \nabla\cdot F=-\varepsilon T_t.
$$

All fields, including $P$, are periodic in $x$, smooth up to both walls for $t>0$, $v_2=0$ on each wall, $T=1$ at $y=0$, $T=0$ at $y=1$, and $0\le T\le1$. Write $[f]=\int_0^1\langle f\rangle\,dy$. Set

$$
\psi(x,y,t)=-\int_0^y v_1(x,s,t)\,ds.
$$

Then $v=(-\psi_y,\psi_x)$ by incompressibility and the lower boundary condition. Periodicity of $P$ gives $\langle v_1\rangle=0$, so $\langle\psi\rangle=0$ at each height and $\psi=0$ on both walls. Taking the curl of Darcy's law gives

$$
\Delta\psi=T_x. \tag{3}
$$

At fixed time use the nonnegative functions and totals

$$
d(y)=\varepsilon\langle|\nabla T|^2\rangle,\quad k(y)=\langle|v|^2\rangle,
\quad D=\int_0^1 d(y)\,dy,\quad K=\int_0^1 k(y)\,dy.
$$

Let $q_0=\langle F_2\rangle|_{y=0}$. Testing Darcy's law with $v$ gives $K=[v_2T]$ since the pressure term integrates to zero. In particular $K\le\sqrt K$ and $K\le1$. Testing the heat equation with $T$ and $1-y$, respectively, gives

$$
q_0=D+\frac{\varepsilon}{2}\frac{d}{dt}[T^2]
=\varepsilon+K+\varepsilon\frac{d}{dt}[(1-y)T]. \tag{4}
$$

Indeed the volume flux is $[F_2]=K+\varepsilon$, and the only boundary flux in either test is through the lower plate. Denote the average on $[1,1+\tau]$ by an overbar with subscript $\tau$. By the specified definition of $\mathrm{Nu}$,

$$
Q:=\mathrm{Nu}/R=\limsup_{\tau\to\infty}\overline D_\tau\in[\varepsilon,1+\varepsilon].
$$

Along any sequence realizing this limsup, $\overline{q_0}_\tau\to Q$ and $\overline K_\tau\to Q-\varepsilon$ by (4) and boundedness of $T$. For steady solutions $q_0=D=Q$ and $K=Q-\varepsilon$.

## 2. A flux test at one height

Suppress time. Fix an observation height $z\in[h,H]$, and put

$$
\lambda=\ell^{-1/2},\quad a=\lambda\sqrt{\varepsilon z},\quad
A(s)=a\arctan(s/a),\qquad g(s)=A'(s)=\frac{1}{1+(s/a)^2}.
$$

In all differentiations in $x,y$, the parameter $z$, hence also $a$, is fixed. We have $g(0)=1$, $0<g\le1$, $|A|\le2a$, and $|g'|\le\sqrt g/a$ since $2|s/a|\le1+(s/a)^2$. Define

$$
G_z(y)=\langle g(\psi)|\nabla\psi|^2\rangle,\qquad
V_H(t)=\varepsilon\int_0^H\langle |T_t|\rangle\,dy.
$$

Because $v\cdot\nabla\psi=0$,

$$
\nabla\cdot(g(\psi)F)=-\varepsilon g(\psi)T_t-\varepsilon g'(\psi)\nabla\psi\cdot\nabla T.
$$

Integrate from the lower wall to $z$. The bottom term is $q_0$. In the upper term, horizontal integration by parts gives $\langle g(\psi)v_2 T\rangle=-\langle A(\psi)T_x\rangle$. Hence by Cauchy–Schwarz,

$$
q_0\le (2a+\varepsilon)\sqrt{d(z)/\varepsilon}
+\frac{\sqrt\varepsilon}{a}\int_0^z\sqrt{d(y)G_z(y)}\,dy + V_H(t).
$$

As $\sqrt{\varepsilon/z}\le\sqrt h\le\lambda$ (use $h\ell\le h\log(1/h)\le1$), this is

$$
q_0\le 3\lambda\sqrt{z d(z)}
+\frac{1}{\lambda\sqrt z}\int_0^z\sqrt{d(y)G_z(y)}\,dy + V_H(t). \tag{5}
$$

## 3. A weighted kinetic estimate from Darcy's law

Write $\rho(y)=\max\{h,y\}$ and $b_z(y)=(z/\rho(y))^{1/4}$ for $0\le y\le z$. We claim

$$
B:=\int_h^H\frac{dz}{z^2}\int_0^z b_z(y)G_z(y)\,dy
\le\lambda\left(4\sqrt K+8\sqrt{D(1+\ell)}\right). \tag{6}
$$

Indeed multiply (3) by $b_z A(\psi)$ and integrate by parts in $0<y<z$. The continuous piecewise smooth weight has no jump at $h$, $b_z(z)=1$, and $A(\psi)=0$ at the bottom. Thus

$$
\int_0^z b_z G_z\,dy
=\langle A(\psi)\psi_y\rangle|_{y=z}
-\int_0^z b_z\langle A(\psi)T_x\rangle\,dy
-\int_0^z b_z'\langle A(\psi)\psi_y\rangle\,dy.
$$

Using $|A|\le2a$ bounds the right side above by

$$
2\lambda\sqrt{\varepsilon z}\left(
\sqrt{k(z)}+\varepsilon^{-1/2}\int_0^z b_z\sqrt{d(y)}\,dy
+\frac14\int_h^z b_z\frac{\sqrt{k(y)}}{y}\,dy\right).
$$

Integrate against $dz/z^2$ and reverse integration order. For $0\le y\le H$,

$$
\int_{\rho(y)}^H z^{-3/2} b_z(y)\,dz\le4\rho(y)^{-1/2}.
$$

Consequently the first and third contributions to $B$ are each at most

$$
2\lambda\sqrt\varepsilon\int_h^H z^{-3/2}\sqrt{k(z)}\,dz
\le2\lambda\sqrt\varepsilon\, h^{-1}\sqrt K=2\lambda\sqrt K.
$$

The middle contribution is at most $8\lambda\int_0^H\sqrt{d(y)/\rho(y)}\,dy\le8\lambda\sqrt{D(1+\ell)}$, since $\int_0^H\rho^{-1}\,dy=1+\ell$. This proves (6).

## 4. Summing the flux over heights

Integrate (5) against $dz/z$ on $[h,H]$. The first term contributes at most $3\lambda\sqrt{D\ell}=3\sqrt D$. For the double integral use Cauchy–Schwarz in the pair $(y,z)$, with factors $\sqrt{d(y)/(z b_z(y))}$ and $\sqrt{b_z(y)G_z(y)}/z$. The first squared norm is

$$
J=\int_0^H d(y)\int_{\rho(y)}^H (\rho(y)/z)^{1/4}\frac{dz}{z}\,dy\le4D,
$$

and the second is $B$. Thus

$$
q_0\ell\le 3\sqrt D+\lambda^{-1}\sqrt{JB}+\ell V_H(t). \tag{7}
$$

Average (7) in time. Cauchy–Schwarz bounds the averaged product by $\sqrt{\overline J_\tau\overline B_\tau}$, and the average of each square root by the square root of its average. Along the sequence from (4), using $\ell\ge1$,

$$
\limsup\overline J_\tau\le4Q,\qquad
\limsup\overline B_\tau\le\lambda(4\sqrt Q+8\sqrt{Q(1+\ell)})\le16\lambda\sqrt{Q\ell}.
$$

Since $\lambda=\ell^{-1/2}$, (7) implies

$$
Q\ell\le3\sqrt Q+8\sqrt\ell\,Q^{3/4}+\ell\mathcal V_H. \tag{8}
$$

For steady solutions take $H=1$ and $\mathcal V_H=0$. Dividing by $\sqrt Q>0$ gives $X^2\le3+8X$ with $X=Q^{1/4}\sqrt\ell$. This forces $X<9$, hence $Q\le9^4/\ell^2=26244/(\log R)^2$. This bound holds before either supremum over steady states or periods is taken.

More generally if $Q>2\mathcal V_H$, (8) gives $X^2\le6+16X$, so $X<17$. This proves (2), including the alternative $Q\le2\mathcal V_H$. To apply it at the other plate, reflect the height $y\mapsto1-y$ and evaluate $1-T$, $(v_1,-v_2)$ and $P$ at the reflected point, adding $y$ to the reflected pressure $P$. These transformed fields satisfy the same equations and data and have the same $D$.

## 5. Translating waves

For any solution, $[\psi T_t]=0$. Indeed $[\psi v\cdot\nabla T]=0$ by incompressibility, impermeability and $v\cdot\nabla\psi=0$. Moreover $[\psi\Delta T]=[T\Delta\psi]=[TT_x]=0$: the boundary terms vanish because $\psi=0$ on both walls, $T$ is constant on each and $\langle\psi_y\rangle=0$. If $T(x,y,t)=\Theta(x-ct,y)$ with $c\ne0$, then

$$
0=-c[\psi T_x]=c[v_2 T]=cK.
$$

Hence $v=0$ and $T_x=0$ by (3). The translating form now gives $T_t=0$, and the heat equation and wall values imply $T=1-y$.
