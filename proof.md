# 1. Silent boundary sources for internal waves

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal proposers, including equal supervision and computing resources.

## A new question about convexity

Take a bounded planar tank $\Omega$ with smooth simple closed boundary, convex with strictly positive curvature everywhere. Fix $0<\lambda<1$ and write
$$
 X=\frac{x_1}{\lambda}+\frac{x_2}{\sqrt{1-\lambda^2}},\qquad
 Y=-\frac{x_1}{\lambda}+\frac{x_2}{\sqrt{1-\lambda^2}}.
$$
Let $L(w)=\log|w|+i\pi\,{\bf1}_{w<0}$ for real $w\ne0$, with natural logarithm. For a smooth complex boundary density $v$ (a one-form, with positive boundary orientation) set
$$
 S v(x)=\int_{\partial\Omega}
 L\big((X(x)-X(y))(Y(x)-Y(y))\big)\,v(y),\qquad x\in\Omega .
$$
These interior integrals have only integrable logarithmic singularities. Use the kernel **as written**, including its additive normalization. All coordinates are nondimensional.

**Must $S v=0$ throughout the interior imply $v=0$ for every such tank and frequency?** No zero-mean constraint or condition on the exterior field is imposed. No dynamical hypothesis is required. We ask about the interior field, not just its boundary values.

## Results for review

We reduce the question to a strict sign for a constant in a Fourier decomposition on the circle. This gives injectivity for ellipses, reflection classes and a quantitative open set of shapes. Any kernel has dimension at most one. Even for more general tanks a silent source of zero total strength must vanish.

The curvature assumption changes the problem substantially. We construct smooth nonconvex counterexamples to injectivity in the larger class of [1,2], including both Morse–Smale and Diophantine ray dynamics. These are our arguments, not claims of those authors. They do not contradict the cited uniqueness theorems, which impose exterior support. We do not know the sign for general positive curvature.

\newpage

# 2. Physical setting and coordinates

In the two-dimensional inviscid uniformly stratified nonrotating model the stream function can satisfy
$$
 (\partial_t^2\Delta+\partial_{x_2}^2)u=f(x)\cos(\lambda t),
 \qquad u|_{\partial\Omega}=0,
$$
with buoyancy frequency one. At the forcing frequency the spatial operator is
$(1-\lambda^2)\partial_{x_2}^2-\lambda^2\partial_{x_1}^2$. The characteristic coordinates are $X,Y$ of Section 1. Our $S$, times $i/(4\pi\lambda\sqrt{1-\lambda^2})$, is the limiting single layer $S_{\lambda+i0}$ in [1, (4-11), (4-32)]. The other sign follows by conjugation. The question concerns uniqueness of this representation, not a new homogeneous tank mode.

## A larger class for the reduction

For Sections 2–6 require only a smooth Jordan boundary on which each of $X,Y$ has exactly two critical points, nondegenerate. This is $\lambda$-simplicity in [1]. Positive curvature suffices; the linear change of coordinates preserves orientation and strict positivity of curvature.

Translate and write the boundary as
$$
 X=A\cos s,\qquad Y=B\cos h(s),\qquad A,B>0 .
$$
Here $A,B$ are the coordinate half-spans, $s$ increases counterclockwise, and $h$ is a smooth lift of an increasing circle diffeomorphism. Indeed each normalized coordinate can be written as a cosine by taking the appropriate branches of arccosine on its two monotone arcs. The inverse angular coordinates are smooth with positive derivative even at extrema, by the nondegenerate quadratic normal form. Fix the lift by
$$
 -\pi<h(0)<0,\qquad 0<h(\pi)<\pi .
$$
At the rightmost point the tangent points up and at the leftmost it points down, giving these inequalities.

For smooth $v=p(s)\,ds/(2\pi)=q(t)\,dt/(2\pi)$ with $t=h(s)$, our Fourier convention is $p(s)=\sum p_n e^{ins}$, and similarly for $q$. Averages in either variable are denoted by angle brackets with a subscript. In particular $p_0=q_0=\int v$.

\newpage

# 3. Two one-sided Fourier conditions

At an interior point let $X=A\cos\alpha$, $Y=B\cos\beta$, with $\alpha,\beta\in(0,\pi)$. Put $D(s)=s-h(s)$. We claim that
$$
 \begin{aligned}
 S v={}&p_0\log(AB/4)+i\langle Dp\rangle_s\\
       &-2\sum_{n\ge1}\frac{p_n\cos(n\alpha)+q_{-n}\cos(n\beta)}n .
 \end{aligned} \tag{1}
$$

## The branch matters

For $0<s<2\pi$, use the logarithm of $\cos\alpha-\cos s$ with imaginary part $-\pi\operatorname{sgn}(\sin s)$ when the argument is negative and zero otherwise. Its Fourier expression is
$$
 -\log 2+i(s-\pi)-2\sum_{n\ge1}\frac{e^{-ins}\cos(n\alpha)}n .
$$
Indeed add the power-series logarithms of $1-e^{-i(s\pm\alpha)}$ by radial limits. The product is $-2e^{-is}(\cos\alpha-\cos s)$; the two individual arguments in the sum follow from $\arg(1-e^{-iu})=(\pi-u)/2$ for $0<u<2\pi$. The formula holds in $L^1$ (also $L^2$ by square summability). Use the conjugate expression for the second coordinate with $t=h(s)$ reduced to $(0,2\pi)$.

By [1, Lemma 2.2 and (4-37)], to recover the product logarithm add $2\pi i$ exactly when $X'<0$ and $Y'>0$. This can also be checked by listing the two signs of the coordinate differences, excluding the exterior quadrant by (2-8) there. With our lift that correction occurs precisely for $h(s)<0$. It converts the linear terms to $i(s-h(s))$. Adding $\log(AB)$ and integrating proves (1).

## Constant field criterion

The two series are smooth functions of separate coordinates. If their sum is constant on the tank, each derivative vanishes throughout its projected open interval, hence all the nonconstant cosine coefficients vanish. Conversely this suffices. Thus a constant field is equivalent to
$$
 p_n=q_{-n}=0 \quad(n\ge1).
 \tag{2}
$$

\newpage

# 4. A scalar criterion for silence

For mass one, (2) is equivalent by integration to
$$
 s+V(s)=h(s)+U(h(s))+K, \tag{3}
$$
where $V$ has only strictly negative modes and $U$ only strictly positive modes. In that case $p=1+V'$ and $q=1+U'$. We give the functional details to justify solving and varying (3).

## Solvability of the splitting

Use the complex Hilbert space of functions modulo constants with
$$
 E(f)=\|f\|^2=\sum_{n\ne0}|n|\,|f_n|^2.
$$
Let $P_+,P_-$ denote the orthogonal sign projections. Composition $C_h f=f\circ h$ is bounded and invertible: the norm squared is equivalently the double integral of $|f(s)-f(t)|^2/|e^{is}-e^{it}|^2$ with normalized measures, by Fourier orthogonality. Smooth diffeomorphisms distort distances and measures by bounded factors.

Composition preserves $\sum n|f_n|^2=\langle\overline f f'\rangle/i$ by change of variables and density. Hence the positive block $H=P_+ C_h|_+$ expands norms:
$$
 \|Hf\|^2=\|f\|^2+\|P_- C_h f\|^2\quad(f=P_+f).
$$
Its adjoint is the positive block of $C_{h^{-1}}$ by polarization of the preserved form. Thus $H$ has closed range with trivial orthogonal complement and inverse norm at most one.

Solve $HU=P_+D$. The negative modes then give $V$ and the mean gives $K=\langle D-U(h)\rangle_s$. These solutions are smooth: the off-diagonal block is smoothing, since its entries are integrals of $e^{i(nh(s)+ms)}$ for $n,m>0$ with normalized measure. Repeated integration by parts gives $O_j((n+m)^{-j})$ for all $j$, by factoring $n+m$ out of the phase. Both projections of $U(h)$ are therefore smooth, and composition back gives smoothness of $U$.

For mass zero the same primitive equation has no linear terms $s,h$. Invertibility of $H$ forces both corrections to vanish. So the kernel of $S$ has dimension at most one.

\newpage

# 5. The real sign and an energy bound

Integrate (3) rearranged as $D=K+U(h)-V$ against $p$. The $U$ and $V$ terms vanish since $\langle U(1+U')\rangle_t=\langle V(1+V')\rangle_s=0$. Hence
$$
 \langle Dp\rangle_s=K,\qquad
 S v=\log(AB/4)+iK\quad\text{for the mass-one solution}.
$$
In particular silence at some scale is equivalent to
$$
 \operatorname{Re}K=0,\qquad AB=4\exp(\operatorname{Im}K)
 \tag{4}
$$
with the second equation fixing the scale. The first is independent of the scale. For any fixed frequency the inverse linear change back to the physical plane realizes the chosen half-spans.

## Bounds from the unweighted angular difference

Because $D$ is real, integration instead against $\bar p$ gives
$$
 \bar K=K-i E(U)-i E(V).
$$
Here $\langle U\overline{U'}\rangle_t=-i E(U)$ and the sign for $V$ is opposite. Write $K=x+iy$, $d=\langle D\rangle_s$ and $E_s=E(D)$. Since $K-d=\langle D V'\rangle_s$, one-sided Cauchy–Schwarz gives
$$
 y=\tfrac12(E(U)+E(V)),\qquad
 (x-d)^2+y^2\le\tfrac12 E_s E(V)\le E_s y. \tag{5}
$$
Thus $y\le E_s$ and $|x-d|\le E_s/2$.

In the other angle $\langle D\circ h^{-1}\rangle_t=d$ as $\langle DD'\rangle_s=0$. With $E_t=E(D\circ h^{-1})$ we likewise have $|K-d|^2\le E_t E(U)/2$. Adding the two estimates after division gives
$$
 |x-d|\le\frac{E_s E_t}{2(E_s+E_t)} .
$$
Use zero on the right for a constant shift. In particular $d>E_s/2$ suffices for injectivity at every scale. These estimates are sufficient, not necessary.

\newpage

# 6. Changing the shape

Along smooth families of increasing lifts, $U,V,K$ vary continuously in all smooth norms. To see this, the bounds for composition and integration by parts in Section 4 are locally uniform. Composition is strongly continuous in the energy norm by density of polynomials. The identity
$$
 U_{\rm new}-U=H_{\rm new}^{-1}
       [P_+(D_{\rm new}-D)-(H_{\rm new}-H)U]
$$
therefore gives continuity in that norm. The negative block $P_- C_{h_{\rm new}} U_{\rm new}$ then varies continuously in all smooth norms by the uniform rapid decay of entries. The positive block equals $P_+D_{\rm new}$. The mean varies continuously as well, by $L^2$ control and change of variables. Composing back proves the assertion.

For a smooth parameter variation the scalar derivative is
$$
 \dot K=-\langle p(s)q(h(s))\,\dot h(s)\rangle_s. \tag{6}
$$
Indeed subtract (3) for the two lifts and integrate against the old $p$. Differences of $V$ and differences of $U$ evaluated at the old $h$ integrate to zero by (2). What remains is the change in $h+U_{\rm new}(h)$ from changing its argument, giving (6) by the continuity just proved. This calculation also works at a lift describing a collapsed curve, as long as the lift itself is a diffeomorphism. Equation (3) makes sense there without the physical interpretation.

## A disk automorphism

For $0\le r<1$ use the increasing odd lift $m_r$ given by
$$
 e^{im_r(s)}=\frac{e^{is}-r}{1-r e^{is}},
 \qquad m_r(s)=s-2\arg(1-r e^{is}).
$$
At $h=m_r$ we have
$$
 \begin{aligned}
 V_r(s)&=-i\log(1-r e^{-is}),& p_r(s)&=1/(1-r e^{-is}),\\
 U_r(t)&= i\log(1+r e^{it}),& q_r(t)&=1/(1+r e^{it}),\\
 K_r&=-i\log(1-r^2).
 \end{aligned} \tag{7}
$$
Use the power-series logarithms. Substitution or differentiation and evaluation at zero verifies (3). The phase $x$ is zero, and the normalized boundary at this base lift is just a graph traversed twice.

\newpage

# 7. Opening the collapsed tank

Consider a strictly increasing lift $g$ with $0<s-g(s)<\pi$ everywhere and let $h=m_r\circ g$. The curve $(\cos s,\cos g(s))$ is smooth, simple and positively oriented. For $0<s<\pi$, $g(s)+g(-s)\in(-2\pi,0)$ and $0<g(s)-g(-s)<2\pi$, so the point at $s$ is strictly above the one at $-s$. At $s=0,\pi$ the vertical velocity, $-\sin(g(s))g'(s)$, does not vanish. Each coordinate has just two nondegenerate extrema. Applying $m_r$ effects the increasing vertical transformation
$$
 y\mapsto \frac{(1+r^2)y-2r}{1+r^2-2ry}
$$
on $[-1,1]$, so all these properties persist. This also shows why the two level-set involutions do not depend on $r$.

## An exact sign crossing

Take $g_\epsilon$ starting at the identity and satisfying
$$
 \left.\partial_\epsilon g_\epsilon(s)\right|_0=-u(s),\qquad
 u(s)=1-\tfrac89\cos(2s).
$$
For sufficiently small $\epsilon>0$ it meets the strict inequalities above. With $h_\epsilon=m_r\circ g_\epsilon$, (6) gives
$$
 \left.\partial_\epsilon K(h_\epsilon)\right|_0
  =\langle p_r^2 u\rangle_s=1-\tfrac43 r^2 .
$$
Here $q_r(m_r)m_r'=p_r$ and the coefficient of $e^{-2is}$ in $p_r^2$ is $3r^2$. Thus at $r=4/5$ and $r=91/100$ the real parts of $K$ have opposite signs, respectively positive and negative, for every sufficiently small positive opening. By continuity some intermediate $r$ gives $x=0$. Choose the scale by (4). The mass-one density is smooth, nonzero and gives a zero interior field.

These examples really are nonconvex. Uniformly on the closed $r$ interval, the upper graph on compact subintervals of $-1<X<1$ in normalized coordinates converges in $C^2$ to the displayed transformation applied to $X$. Its second derivative is strictly positive since $r>0$. A convex tank would have a concave upper graph. Section 11 gives a separate finite-opening check for $g_\epsilon=s-\epsilon u$.

\newpage

# 8. Controlling the ray dynamics

In the notation of [1], $\gamma^+$ exchanges the ends of constant-$X$ chords, $\gamma^-$ those of constant-$Y$ chords. The chess billiard is $b=\gamma^+\gamma^-$. In our angular variable these involutions are $J:s\mapsto-s$ and $g^{-1}Jg$ modulo $2\pi$, since $m_r$ is odd. Our scale choice does not affect them.

Let $k$ be the odd increasing lift with $k(0)=0$ and $k'=c/u$, where $c=1/\langle1/u\rangle_s$. Put
$$
 \delta=c\epsilon,\qquad
 g_\epsilon=k^{-1}\circ(z\mapsto z-\delta)\circ k .
$$
Its initial derivative is $-u$ as required. In the $z=k(s)$ coordinate, $b$ is translation by $-2\delta$. Taking $\delta/\pi$ Diophantine and small gives the ergodic regime of [2]. For example one can take $\sqrt2/j$ for large integers $j$, which is Diophantine by the quadratic equation.

## Hyperbolic cycles

Instead set $\delta=\pi/j$ with $j$ a sufficiently large fixed integer and perturb the middle translation to
$$
 H(z)=z-\delta+\eta\cos(jz),\qquad g=k^{-1}Hk .
$$
For sufficiently small $\eta>0$ the strict opening inequalities, nonconvexity on the indicated parameter range, and the opposite signs at the two $r$ endpoints persist. Take $j\eta<1$. In $z$ coordinates put $B_0(z)=-H^{-1}(-H(z))$, a lift of $b$. It commutes with translation by $2\delta$. The map $F(z)=B_0(z)+2\delta$ has fixed points precisely where $\cos(jz)=0$, by comparing $H(-z+2\delta)$ to $-H(z)$. Its derivative there is
$$
 F'(z)=\frac{1-j\eta\sin(jz)}{1+j\eta\sin(jz)}.
$$
Thus $b$ permutes these points by a step of $-2\delta$; the first return derivative is $F'(z)^j\ne1$. There are no others: modulo $2\pi$, $B_0^j=F^j$, and on each open interval between successive fixed points of $F$ its iterates move strictly in one direction. This is the Morse–Smale condition [1, Definition 1.2].

We have thus obtained smooth densities, hence also members of the conormal spaces of [1, (4-39)]. Neither construction meets the *additional* support condition of [1, Lemma 7.2] or [2, Lemma 6.2]: in fact the exterior potential of a mass-one source grows logarithmically along a ray with both coordinates nonzero.

\newpage

# 9. What changes with convexity?

Normalize the coordinate ranges to $[-1,1]$. Then every strictly convex example of Section 1 satisfies
$$
 0<D(s)=s-h(s)<\pi \quad\text{for all }s. \tag{8}
$$
To prove the first inequality, equality at an interior angular point would give $X=Y=a$ with $|a|<1$, and positive tangent slope $m=h'(s)>0$. At that point $Y-mX=(1-m)a$ would be a support value. But the maximum is at least $|1-m|$ by testing the points $Y=1$ and $X=-1$, and the minimum at most $-|1-m|$ by the other extrema. For $m=1$ the support value zero is also impossible: a square corner would have to be on the curve, forcing simultaneous extrema. Equality is excluded at the angular endpoints too. Since $D(0)>0$, the first inequality follows. For $D=\pi$ use the same support argument at $Y=-X$ after reflecting the vertical coordinate. The lift at zero fixes the side.

The sign of the real part of $p$ in $K=\langle Dp\rangle_s$ is not controlled by this proof. The open problem is equivalently whether $\operatorname{Re}K>0$ for all the convex examples. Indeed a circle has positive sign; a negative example could be joined to the circle by convex interpolation of support functions. A smooth positive radius of curvature equals the support function plus its second derivative, so it stays positive all along this interpolation. The critical points and half-spans then vary smoothly, as do the angle coordinates by the parameter-dependent quadratic normal form. Sections 5 and 6 give a zero on the path and then a silent tank by scaling.

## Cases with positive sign

For an ellipse the two normalized projections are shifted cosines of the same angle, hence $h=s-d$, $0<d<\pi$ and $K=d$. More generally (5) works in a smooth neighborhood of each such shape. Reflection in the horizontal axis of normalized coordinates gives the lift $\tilde h(s)=-h(-s)-\pi$, with the correct lift at zero. The transformed density in $s$ is $\overline{p(-s)}$ by (2) and uniqueness. Thus $\tilde K=\pi-\bar K$. For a tank invariant under this reflection, $x=\pi/2$.

\newpage

# 10. Verifying a strict sign

Conversely, even a zero of $x$ at positive curvature would imply a nearby negative example. Replace $h$ by $h+\delta$ for small positive $\delta$. The curve stays embedded with positive curvature. In (3) replace $U(t)$ by $U(t-\delta)$, leaving $V$ fixed and **subtracting** $\delta$ from $K$. Thus a strict negative sign with positive curvature suffices and is also necessary for a counterexample to exist.

## Error estimate

Use $h=m_r\circ g$ as in Section 7; $r=0$ permits an arbitrary lift satisfying (8). Write $a=s-g$. Use an approximate negative primitive $V_*$ and an approximate positive primitive of the form
$$
 U_*(t)=U_r(t)+W(m_r^{-1}(t))-W_{\rm disk}(r).
$$
Here $W(t)=\sum_{j\ge1} Z_j e^{ijt}$ is a polynomial on the circle and $W_{\rm disk}(z)=\sum Z_j z^j$. The last term removes the mean, since the inverse disk automorphism maps zero to $r$. The composition has no negative modes by analyticity. Using (7), the residual is
$$
 \begin{aligned}
 R(s)&=D(s)+V_*(s)-U_*(h(s))\\
     &=a(s)+V_*(s)-V_r(g(s))-W(g(s))+K_r+W_{\rm disk}(r).
 \end{aligned}
$$
We know $\langle R p\rangle_s=K$ since the trial corrections integrate to zero against the exact mass-one solution. With normalized $L^2$ norms we have
$$
 \begin{aligned}
 |K-\langle R\rangle_s|&=|\langle R V'\rangle_s|
 \le\sqrt{E(R)E(V)}\\
 &\le\sqrt{2}\,\|R'\|_2\,\|D'\|_2 .
 \end{aligned}
$$
The second inequality uses (5) and $E(f)\le\|f'\|_2^2$. The residual is complex; the extra one-sided factor for real $D$ in (5) is not used for $R$.

The real part of the residual mean is the real part of
$\langle a-V_r(g)-W(g)\rangle_s+W_{\rm disk}(r)$. The derivative to test is
$$
 R'=1+V_*'-g'(p_r(g)+W'(g)).
$$
A trial only has to make these bounds decisive. Neither exact satisfaction of a truncated system nor stability of a numerical inversion is assumed.

\newpage

# 11. Interval calculation

Write $a=d_0+\sum_{j\ge1}(a_j\cos js+b_j\sin js)$, $c_j=|a_j+i b_j|$, and $V_*'=\sum v_j e^{-ijs}$, $W'=\sum w_j e^{ijt}$. All sums in the certificates are finite. For strip width $b>0$ take
$$
 L=d_0+\sum c_j\cosh(jb),\quad G=b+\sum c_j\sinh(jb),\quad
 M=1+\sum j c_j\cosh(jb).
$$
For $d_0>0$ these bound $|a|,|\operatorname{Im}g|,|g'|$ on $|\operatorname{Im}s|\le b$ respectively. Require $t_0=r e^G<1$. Then $a-V_r(g)-W(g)$ and $R'$ have bounds
$$
 C=L-\log(1-t_0)+\sum |w_j|e^{jG}/j,\qquad
 B_*=1+\sum |v_j|e^{jb}+M\left(\frac1{1-t_0}+\sum |w_j|e^{jG}\right).
$$
The bounds follow by the logarithm series and (7). On the real axis $|D'|\le1+M(1+r)/(1-r)$. For the uniform $N$-node averages of the first expression and of $|R'|^2$, add errors at most
$$
 \frac{2C}{e^{Nb}-1},\qquad \frac{2B_*^2}{e^{Nb}-1}.
$$
Indeed shift the Fourier coefficient integrals to the strip edges and sum the geometric bound over nonzero multiples of $N$. For the square use the analytic extension $R'(z)\overline{R'(\bar z)}$.

## Geometry and examples

On closed cells covering the circle the program checks $0<a<\pi$, $g'>0$ and evaluates the curvature numerator
$$
 \sin s\,[\cos h\,(h')^2+\sin h\,h'']-\cos s\,\sin h\,h'.
$$
Positive sign everywhere certifies the required geometry. A negative cell witnesses a dent. For $a=.09-.08\cos(2s)$, interval bounds at $r=.80,.91$ give respectively
$$
 0.01349<x<0.01358,\qquad -0.009243<x<-0.009240 .
$$
Both endpoints have dents. A separate positive-curvature control has $1.048<x<1.056$. Only a **negative** sign **and** positive curvature in one example would disprove convex injectivity. No example here meets both.

\newpage

# 12. Checks and remaining gap

## A finite instance in the larger class

For the two endpoints in Section 11, $g'=1-.16\sin(2s)>0$ and $.01\le a\le .17$. Interpolation in $r$ alone gives some $r$ with $x=0$. The tank is nonconvex all along this interpolation. At $s=\pi/2$, $g=\pi/2-.17$, $g'=1$, $g''=.32$. Write $P=(1-r^2)/J$ with $J=1+r^2-2r\cos g$. Then
$$
 \cos h=\frac{(1+r^2)\cos g-2r}{J}<0,\quad \sin h=P\sin g>0,\quad
 h''=P(.32-2r\sin g/J)<0
$$
since $J\le2$ and $\sin g>.9$. Thus the curvature numerator is negative. The analytic small-opening argument of Sections 7–8 is independent of this finite test.

## A limitation of the energy estimate

For $0<\eta<1$, take $h(s)=\arg(\eta\cos s+i\sin s)-\pi/2$ with continuous argument starting at zero. The upper graph is
$$
 Y=\frac{\sqrt{1-X^2}}{\sqrt{1-(1-\eta^2)X^2}}.
$$
Its derivative is $-\eta^2 X/[\sqrt{1-X^2}(1-(1-\eta^2)X^2)^{3/2}]$, strictly decreasing. The smooth parametrization has positive curvature also at $X=\pm1$. The lower graph is its reflection, so $x=\pi/2$.

However, with $r=(1-\eta)/(1+\eta)$ the argument in $h$ equals $s+\arg(1-r e^{-2is})$. Inverting the diagonal scaling likewise gives $s=t+\pi/2+\arg(1+r e^{-2i(t+\pi/2)})$. Thus $d=\pi/2$ and
$$
 E_s=E_t=\sum_{n\ge1} r^{2n}/n=-\log(1-r^2)
$$
by expanding both logarithms. The energies diverge as $\eta\downarrow0$ while $d$ stays fixed; even the combined bound in Section 5 eventually stops certifying positivity. Reflection settles these examples but gives no sign theorem for general asymmetric tanks.

\newpage

# 13. Scope of the reduction and verification

## Distributional extension away from tangencies

Although the question only asks about smooth densities, the same kernel results hold for distributions smooth near all four coordinate extrema. In fact (1) holds as an identity of distributions on the interior. Approximate the boundary distribution by smooth densities. The left side converges distributionally by convolution with the locally integrable fundamental solution and restriction to the open tank. On the right the cosine series converge distributionally by polynomial bounds on Fourier coefficients and rapid decay of test coefficients; locally $\alpha,\beta$ are smooth independent coordinates.

For a constant field, differentiation as in Section 3 makes the two series individually constant on the open angle intervals. By evenness each is therefore constant on the circle except possibly at $0,\pi$. They are smooth near those angles: the positive-mode series with coefficients divided by $n$ is convolution with the series $\sum_{n>0} e^{ins}/n$, smooth off zero by the explicit logarithm. Localize the density near the extrema and use smoothness of the kernel on the separated remainder. Reflection and the negative-mode version give the same conclusion. Thus no point-supported terms remain and (2) holds.

Now $q_n$ for $n>0$ is the pairing of $p$ with $e^{-inh(s)}$ using normalized measure. Only modes $p_{-j}$ with $j\ge0$ occur. Each integral with phase $-nh(s)-js$ decays faster than every inverse power of $n+j$ by Section 4. Summing against polynomially growing coefficients gives rapid decay in $n$. The negative modes of $q$ are zero, so $q$ and $p$ are smooth. This covers the one-sided conormal spaces in [1] under its dynamical hypothesis, since the periodic points avoid the extrema by (2-3) there.

## What the strict verifier can detect

If a convex counterexample exists, the strict perturbation on page 10 and smooth approximation allow a rational trigonometric $a$ with $r=0$, still with strict sign and positive curvature. Indeed the requirements $0<a<\pi$, $g'>0$, positive curvature and $x<0$ are open under smooth perturbation. Approximate the two exact corrections in (3) in $C^1$ by rational complex finite series of the indicated signs. The residual error can then be made arbitrarily small. For fixed polynomials, increasing the mesh and working precision makes the strip and cell tests decisive. There is no asserted degree bound.

\newpage

# 14. Sources and comparison

1. S. Dyatlov, J. Wang and M. Zworski, [Mathematics of internal waves in a two-dimensional aquarium](https://doi.org/10.2140/apde.2025.18.1), *Analysis & PDE* **18** (2025), 1–92. See Definitions 1.1 and 1.2, Lemma 2.2, (4-11), (4-32), (4-37), (4-39) and especially the remark following Lemma 7.2 on p. 75 of the [published text](https://msp.org/apde/2025/18-1/apde-v18-n1-p01-s.pdf). The authors raise injectivity of the limiting single layer under their dynamical assumptions. Their uniqueness result uses the support condition (7-10). The preprint [arXiv:2112.10191v3](https://arxiv.org/abs/2112.10191v3) has different numbering.

2. Z. Li, [2D internal waves in an ergodic setting](https://arxiv.org/abs/2301.12365v1), paragraph before Lemma 6.2, p. 55, and (6.2). The smooth-density injectivity issue is noted for the Diophantine regime, again with exterior support in the uniqueness lemma.

3. Y. Colin de Verdière and Z. Li, [Internal waves in 2D domains with ergodic classical dynamics](https://doi.org/10.2140/pmp.2024.5.735), also [arXiv:2306.13834v2](https://arxiv.org/abs/2306.13834v2). The question of eigenvalues and dynamical response is different from uniqueness of the layer density.

4. M. Jézéquel and J. Wang, [Stationary internal waves in a two-dimensional aquarium at low viscosity](https://arxiv.org/abs/2601.07391v1), Section 4, especially Lemmas 4.9 and 4.12, for related layer operators in a deformed problem.

## What is new here

The nonconvex constructions are proposed answers for review to the general injectivity doubts described in [1,2]. We use their model and log splitting. We are not aware of a source asking or resolving the precise **positive-curvature** question on page 1. We pose that restriction after finding the counterexamples above. All proofs concern the specified kernel and smooth domains; we have not addressed corners, viscosity, or recovery of the source from noisy data.
