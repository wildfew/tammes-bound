# Supplement to A power-law improvement of the Tammes bound and coordination defects on curved surfaces

**Qiwei Zhang**

We use the notation of the [main article](PAPER_TAMMES.md). The prefix S marks sections, statements, and equations of this supplement.

## S1. Planar cell benchmarks and the cutoff exponent

### Bounds on the planar cell constant

The unit triangular lattice has fundamental area $\sqrt3/2$. Its intersection with a square of side $R$ contains $2R^2/\sqrt3+O(R)$ points. At equal masses only the diagonal contributes, and the energy is the reciprocal of this count. This gives $c_2\le b$, recovering the asymptotic upper bound of Finster and Schiefeneder. Their spherical lower bounds also use positive-definite minorants [1, §5.2].

For the lower bound use the radial function on $\mathbb R^2$

$$
g(x)=(1-|x|^2)(1-2|x|^2/5+|x|^4/30)^2e^{-|x|^2}.
$$

For $|x|\le1$ the extra factors are at most one and nonnegative, and for $|x|\ge1$ the function is nonpositive. This gives $g(x)\le W(|x|)$. With Fourier convention $e^{-2\pi i x\cdot\xi}$ and $t=\pi^2|\xi|^2$, differentiation of the Gaussian transform gives

$$
\widehat g(\xi)=\frac{\pi}{900}e^{-t}(240+228t+72t^2+28t^3+t^5)\ge0.
$$

Periodize $g$ and $W$ on the square torus of side $R+1$. For points in $[0,R]^2$ all nontrivial translates of $W$ vanish, since translated differences have length at least one. The periodized $g$ is a minorant with nonnegative Fourier coefficients $(R+1)^{-2}\widehat g(m/(R+1))$ for $m\in\mathbb Z^2$. Its uniformly convergent Fourier expansion bounds the energy of any probability below by the constant term $\widehat g(0)/(R+1)^2$. Thus $e_2(R)\ge\widehat g(0)/(R+1)^2$. Equation (4) gives $c_2\ge4\pi/15$.

### The transition at the quadratic cutoff

**Proposition S1.1.** Let $c_2(p)$ be the planar cell coefficient of $W_p$, defined as in (4). It equals $b$ for $0<p\le1$ and is strictly smaller for $p>1$. Put $t_\delta=[6(1+\delta)]^{-1/\delta}$ for $\delta=p-1\downarrow0$. Then

$$
b-c_2(1+\delta)=b\,\frac{\delta}{1+\delta}\,t_\delta+O(t_\delta^2)
\ \sim\ \frac{b}{e}\,\delta\,6^{-1/\delta}.
$$

**Proof.** For $0<p\le1$, comparison with $W$ gives the lower bound and the unit triangular lattice gives the upper bound. For $p>1$, compress the lattice to squared spacing $1-t$ and use equal weights at unit mean density. For small $t>0$ only the first shell interacts, giving energy per area $b(1-t)(1+6t^p)<b$. Restricting this lattice to a large square and rescaling its mass gives the corresponding bound for the cell coefficient. At $t=t_\delta$ the resulting gap is at least $b\,g_\delta(k)$, where $k=1/6$ and

$$
g_\delta(a)=\max_{t\ge0}(t-t^{1+\delta}/a)
=\frac{\delta}{1+\delta}\left(\frac{a}{1+\delta}\right)^{1/\delta}.
$$

For the reverse bound set $F(t)=f(\sqrt{1-t},0)$ on $[0,1]$. The first-shell slope $f_r(1)=-1/3$ from Section 3 gives $F'(0)=1/6$.

Smoothness gives $F(t)=kt+O(t^2)$, and the positive lower bound on $F''$ gives monotonicity and $F(t)\le t-c\,t(1-t)$ for a fixed $c>0$. Set $T=e^2t_\delta$, $a_\delta=k+C T$ for a sufficiently large fixed $C$, and $\varepsilon=g_\delta(a_\delta)$. By the formula for $g_\delta$ and $T/\delta\to0$, one has $\varepsilon=g_\delta(k)+O(t_\delta^2)=O(\delta t_\delta)$. Rescale to the positive-definite function $f_\delta(x)=f(x/\sqrt{1-\varepsilon})$.

In the variable $t=1-|x|^2$, the rescaled function is nonpositive for $t\le\varepsilon$ by (10). For $\varepsilon<t\le T$, write $t'=(t-\varepsilon)/(1-\varepsilon)$. Taylor's estimate and the choice of $C$ give $F(t')\le a_\delta(t-\varepsilon)\le t^{1+\delta}$, where the last inequality follows from the definition of $\varepsilon$. For $T\le t\le\delta^2$ one has $F(t')\le F(t)$ by monotonicity and $F(t)/t\le k+O(\delta^2)$, while $t^\delta\ge T^\delta=k e^{2\delta}/(1+\delta)$. For $\delta^2\le t\le t_0$, fix $t_0>0$ small enough that $F(t)/t\le1/2$ and use $t^\delta\ge \delta^{2\delta}\ge1/2$ for small $\delta$. On $[t_0,1]$ the bound $t^\delta\ge1-(\delta/t_0)(1-t)$ suffices by strict convexity. This proves $f_\delta(x)\le W_{1+\delta}(|x|)$. Periodizing as in Theorem 5 gives $c_2(1+\delta)\ge\widehat f_\delta(0)=b(1-\varepsilon)$. Combine this with the compressed lattice bound and use $(1+\delta)^{-1/\delta}\to 1/e$ to obtain the expansion. ∎

### The hard-cutoff limit

For fixed $\theta$, the hard-packing endpoint is exactly

$$
\lim_{p\downarrow0}\min_{\mu} F_{\theta,p}^M(\mu)=\frac1{\theta^2P_M(\theta)}.
$$

The hard kernel $\mathbf 1_{\{d_g(x,y)<\theta\}}$ has minimum $1/P_M(\theta)$ before scaling. To see this, join finite sites at distance at least $\theta$. The graph has clique number at most $P_M(\theta)$, and the hard energy is one minus the ordered weighted edge sum. If two nonadjacent sites have positive weight, merge their weights at whichever has the larger weighted neighbor sum. The edge sum cannot decrease. After finitely many mergers the positive weights are supported on a clique of size at most $P_M(\theta)$. There the ordered edge sum is one minus the sum of the squared weights, which by Cauchy–Schwarz is at most $1-1/P_M(\theta)$. This is the Motzkin–Straus bound [2]. Apply this to empirical samples and take expectations to pass to arbitrary probabilities. Equal weights on a best packing attain the bound. For $p_j\downarrow0$ choose a weak limit of minimizing measures. Its energy for any fixed $q>0$ is at most the limit of their $p_j$-energies, since $W_q\le W_{p_j}$ eventually and $W_q$ is continuous. Monotone convergence as $q\downarrow0$ gives the asserted equality of minima. Thus any excess bound $O(a_\theta)$ uniform in $0<p\le1$ for $a_\theta\to0$ is equivalent to a packing deficit $O(a_\theta/\theta^2)$.

## S2. Microscopic limits and the support of minimizers

### Crystallization of asymptotically minimizing trials

**Proposition S2.1.** For $0<p\le1$, the random microscopic limit in Theorem 8 holds for every sequence of probabilities with $F_{\theta,p}^M(\mu_\theta)\to b/A$. It also holds for the causal action under $I_h(\mu_\theta)/\theta^4\to b/A$ and for the unit-range indicator $\mathbf 1_{\{r<1\}}$ in place of $W_p$, under the same leading-order energy assumption as in (1).

**Proof.** Use a separated net to partition $M$ into cells of diameter at most $\theta/2$. For their masses $m_i$, the energy bound gives $\sum_i m_i^2\le C\theta^2$. At fixed $L$, separation bounds the number of neighboring cells within $L\theta$. Sum $m_i m_j\le(m_i^2+m_j^2)/2$ over such pairs to get

$$
\theta^{-2}\iint_{d_g(x,y)\le L\theta}d\mu_\theta(x)d\mu_\theta(y)\le C_L.
$$

A radius-$L$ window contains a given pair with probability at most $C_L\theta^2$, and only if their distance is at most $2L\theta$. The pair bound gives uniformly bounded second moments of window masses. It follows that the views are vaguely tight and first moments pass to every limiting law. The same frame sampling and transport as in Theorem 8 give stationarity, isotropy and intensity $\rho\,du$, $\rho=1/A$. The translation error tends to zero in probability by the bound on local masses.

For a fixed square $Q_R$ the conditional probability that a given first point lies in the coordinate square of a random view is $\theta^2(\rho R^2+o(1))$, uniformly in the point by the normal volume formula. The comparison $W_1(|u-v|)\le W_p(d_g/\theta)+C_R\theta^2\mathbf 1_{\{d_g\le2\theta\}}$ therefore bounds the expected $W_1$-energy of the scaled measure in $Q_R$ by $(\rho R^2+o(1))F_{\theta,p}^M(\mu_\theta)+o(1)$. For the indicator use $W_1\le\mathbf 1_{\{r<1\}}$, and on the causal sphere use the multiplicative kernel comparison. In the limit the boundary has zero mass almost surely by intensity, and truncation of the nonnegative energy gives $\mathbb E J_{W_1}(\lambda|_{Q_R})\le b\rho^2R^2$. Keeping the first point in $Q_{R-2}$ captures its full unit-range interaction. By stationarity $(R-2)^2\mathcal E_{W_1}(\lambda)\le \mathbb E J_{W_1}(\lambda|_{Q_R})$. Letting $R\to\infty$ gives $\mathcal E_{W_1}(\lambda)\le b\rho^2$. Proposition 3.1 and isotropy identify the law as in Theorem 8. ∎

### Support geometry for the quadratic soft cutoff

**Proposition S2.2.** The support of a planar microscopic limit $\lambda$ of exact $W_1$ minimizers is locally finite. Every subset of diameter strictly less than one lies on a circle in its affine span, with a point allowed as a degenerate circle. On a fixed compact flat surface exact minimizers have finite support for small $\theta$. On an arbitrary fixed smooth closed surface, their support for small $\theta$ lies in a finite union of Lipschitz curves and has upper box dimension at most one. For any fixed $1/\sqrt2<a<1$ and small enough $\theta$, each support point $p$ lies on the boundary of a geodesic ball of radius $a\theta$ whose interior contains every other support point in $B_{\theta/4}(p)$.

**Proof.** The normal-coordinate argument of Section 2 gives compact mass-preserving minimality, $W_1*\lambda\ge w=b/A$, and equality on the support. To see that the kernel is positive semidefinite on that support, first take a finite signed combination of Dirac masses of total mass zero. Approximate each Dirac mass by the normalized restriction of $\lambda$ to a small neighborhood of its support point. Small multiples are admissible. The first variation vanishes by the potential equality, so the quadratic term is nonnegative. Pass to the limit by continuity. For a signed combination of mass $m$, compensate its mass on $n$ mutually unit-separated support points at distance at least one from its support. Such points exist arbitrarily far out by the potential lower bound. The compensating self-energy is $m^2/n$ and the cross term is zero, so $n\to\infty$ proves the assertion for arbitrary combinations. For a compact minimizing probability the same argument can instead use the original probability to compensate, whose cross term is determined by its constant potential. Continuity extends the positive semidefinite restriction to signed measures on compact subsets of the support.

Take a subset $C$ of the planar support of diameter less than one, and a finitely supported signed measure $\sigma$ on $C$ of mass and first moment zero. Within $C$ all interactions are on the quadratic branch, so $J_{W_1}(\sigma)=0$. The Cauchy–Schwarz inequality for the restricted kernel gives $W_1*\sigma(y)=0$ for every support point $y$. For $y\in C$ this says $\int |x|^2\,d\sigma(x)=0$. It follows that $|x|^2$ is affine on $C$, by first choosing an affine basis of its affine span. Completing the square places $C$ on a circle and excludes three distinct collinear points. The same null-vector test makes $x\mapsto W_1(|x-y|)$ affine on $C$ for every support point $y$.

Suppose $C$ has at least five points, so its circle has center $a$ and radius $\rho>0$ in the plane. On the circle the untruncated branch $L_y(x)=1-|x-y|^2$ is affine in $x$. At least one of the sets $L_y\ge0$ and $L_y\le0$ contains three noncollinear points of $C$. The affine restriction of $\max(L_y,0)$ therefore agrees throughout $C$ with either $L_y$ or zero, so $L_y$ has a fixed weak sign there. Let $E$ be the union of the open unit disks about points of $C$, and put $m_E=\lambda(E)>0$. Define

$$
P(z)=\int_E(1-|z-y|^2)\,d\lambda(y).
$$

On $C$ this quadratic agrees with the potential and equals $w$. Since it is constant on at least three noncollinear points of the circle, its center is $a$. The outward radial derivative of $P$ at $x\in C$ is $-2m_E\rho$. Along the same ray, the right derivative of $W_1*\lambda-P$ comes from the contact circle $\{|x-y|=1\}$ and is bounded above by twice the mass there. This follows by differentiating the positive part pointwise and using dominated convergence in a fixed compact neighborhood. When $\rho=1$, the possible contact $y=a$ gives zero derivative along the outward ray. Since the total potential cannot decrease below $w$, the contact mass with that exceptional point omitted is at least $m_E\rho$. For every other $y$, the circle of radius one centered at $y$ meets the circle of $C$ in at most two points. Sum over finite subsets to get $|C|\le 2\lambda(\overline{C+B_1})/(m_E\rho)$. Cover a compact window by finitely many sets of diameter less than one to obtain local finiteness. On a compact flat surface and at small range, the same proof applies in Euclidean charts containing a support patch of diameter a fixed fraction of $\theta$ and its interaction neighborhood. A finite cover gives finite support.

For the supporting ball, use physical normal coordinates at $p$ and write

$$
d_g(\exp_p u,\exp_p v)^2=|u-v|^2+O(|u|^2|v|^2).
$$

Indeed the error and its first derivative in each variable vanish when that variable is zero, by the distance formula for radial geodesics and the first variation of squared distance. Taylor expansion in both variables gives the uniform mixed bound. For a probability $\nu$ carried by the coordinates of $B_{\theta/4}(p)\cap\operatorname{supp}\mu$, put $\bar u=\int u\,d\nu$ and $m_2=\int |u|^2\,d\nu$. All pairs in this ball are on the quadratic branch. The energy of $\sigma=\delta_p-\nu$ is at most $(2|\bar u|^2+Cm_2^2)/\theta^2$. Testing against $\delta_p$ in the positive semidefinite kernel gives the lower bound $m_2^2/\theta^4$. Thus $|\bar u|\ge (c_*/\theta)m_2$ for every fixed $c_*<1/\sqrt2$ and sufficiently small $\theta$. Given a finite convex combination of $u/|u|^2$ for nonzero $u$, reweight its coefficients by $1/|u|^2$ and normalize to obtain $\nu$. The preceding bound places the closed convex hull of these vectors at distance at least $c_*/\theta$ from zero. The nearest point to zero gives a unit vector $n$ with $n\cdot u\ge(c_*/\theta)|u|^2$ throughout the patch. Choose $c_*$ so that $2ac_*>1$. The mixed distance bound gives

$$
d_g(\exp_p u,\exp_p(a\theta n))^2
\le a^2\theta^2+\big(1-2ac_*+O(\theta^2)\big)|u|^2
<a^2\theta^2,
$$

for every nonzero $u$ in the patch. At a point that is alone in its patch, take any unit $n$.

Cover the support by finitely many radius-$\theta/16$ closed geodesic disks. Intersect each disk with the closed supporting balls of all support points in it to form $Q$. Strong convexity of small balls makes $Q$ geodesically convex, and the patch lies on its boundary. A convex $Q$ with empty interior lies in a geodesic segment, since three points off a common segment would span a geodesic triangle with interior. If $Q$ has interior, choose $B_\eta(o)\subset Q$ and represent its boundary by the exit time of rays from $o$. For each intersected ball with center $c$ and radius $r$, its radial exit time $t(e)$ in direction $e$ is Lipschitz uniformly over the balls. Squared distance to $c$ is convex along the ray in the neighborhood, so its derivative at the exit is at least $(r^2-d_g(o,c)^2)/t(e)$. Here $d_g(o,c)\le r-\eta$ and $t(e)\le2r$, so this derivative is at least $\eta/2$. Smoothness bounds the angular derivatives uniformly. Implicit differentiation gives the common Lipschitz bound for exit times, and their infimum parametrizes $\partial Q$ by a Lipschitz curve. A finite union of these curves has covering number $O(\varepsilon^{-1})$ as $\varepsilon\downarrow0$. ∎

### The number of heavy sites on the sphere

**Corollary S2.3.** In the spherical causal model the number of selected heavy sites satisfies

$$
\#X_\theta=\frac{4\pi}{b\theta^2}\bigl(1+O(\Delta_\theta+\theta^2)\bigr)
=\frac{2\pi}{\sqrt3}\tau^2\bigl(1+O(\tau^{-2/3})\bigr).
$$

In particular $\liminf_{\tau\to\infty}\tau^{-2}\#\operatorname{supp}\mu_\theta\ge 2\pi/\sqrt3$ uniformly over exact minimizers. Indeed the total area of the equilateral mesh equals $b\theta^2(\#X_\theta-2)$ by Euler's relation. Uniform metric comparability bounds its area difference from $4\pi$ by a constant times the integrated strain, and that strain is $O(\Delta_\theta+\theta^2)$ by (27). The set $X_\theta$ is contained in the original support.

## S3. Further transport and conformal estimates

### Wasserstein distance to uniform area

The nonconstant spectral sum in (26) bounds a fixed multiple of $\sum_{0<\lambda_j\le c\theta^{-2}}|\int\phi_j\,d\mu|^2$, since $\widehat f(0)=b>0$. The same estimate controls transport to uniform area

$$
W_1^g(\mu,dA_g/A)
\le C\left[(1+C'\theta^2)\mathcal E_\theta(\mu)-b/A\right]^{1/2},
\tag{S1}
$$

with $C'$ larger than the constant in (26), where $W_1^g$ is the $1$-Wasserstein distance. Indeed, heat smoothing at time $\theta^2$ moves $\mu$ by at most $C\theta$ in $W_1^g$, by integrating distance against the heat kernel. The same heat-kernel bounds and pair mass estimate give $\|e^{-\theta^2\mathcal L}\mu\|_2^2\le C\mathcal E_\theta(\mu)$ by the semigroup identity at time $2\theta^2$. For the squared homogeneous $H^{-1}$ norm of the smoothed difference from $dA_g/A$, the low modes are bounded by (26) using $\lambda_1>0$. In the high modes $1/\lambda_j\le C\theta^2$, so their contribution is at most $C\theta^2\mathcal E_\theta(\mu)$. The Lipschitz test functions in the dual formula for $W_1^g$ have gradient bounded in $L^2(dA_g)$. This controls the distance after smoothing by that $H^{-1}$ norm. Increasing $C'$ absorbs both the high-mode contribution and the smoothing error, since (26) gives a uniform positive lower bound on $\mathcal E_\theta(\mu)$.

### Conformal positions of a finite defect set

**Proposition S3.1.** Suppose a planar limit has only finitely many charged mesh vertices. Use one global conformal coordinate $z$ for its equilateral metric, let $z_j$ be the conformal positions of the charged vertices, and put $q_j=6-k_j$. The sixth power of the differential of the equilateral development is

$$
(dG)^6=C_*\prod_j(z-z_j)^{-q_j}(dz)^6,\qquad C_*\ne0.
$$

The exterior Burgers vector is

$$
B=\frac{\pi i}{3}\,C_*^{1/6}\sum_j q_j z_j.
$$

The choice of sixth root specifies the lattice rotation. Two charged vertices have nonzero period. If there are three and the period vanishes, the vertex whose sign occurs once lies at the charge-weighted barycenter of the other two in this coordinate.

**Proof.** The transitions of equilateral developing charts are translations and rotations by multiples of $\pi/3$. The sixth power of their differentials therefore agrees on overlaps. Near a cone with angle $k_j\pi/3$ an intrinsic conformal coordinate writes the developing differential as a nonzero factor times $(z-z_j)^{k_j/6-1}dz$. Thus its sixth power has divisor order $-q_j$ exactly. A global conformal coordinate is obtained from the measurable Riemann mapping theorem, since the equilateral metric matrix is uniformly elliptic relative to the physical plane. Normalize it as a global quasiconformal map $\Phi$ fixing zero and infinity [3].

To bound the coefficient of $(dG)^6$ at infinity, take a large physical point $x$. The ball $B_{|x|/4}(x)$ is simply connected and contains no charged vertex. Its development, composed with $\Phi^{-1}$, is holomorphic on the image ball and has oscillation at most $C|x|$ by the metric comparison along straight physical segments. With $z=\Phi(x)$, quasisymmetry puts a disk of radius $c|z|$ about $z$ inside the image ball. The Cauchy derivative estimate gives $|G'(z)|\le C|x|/|z|$. Iteration of the quasisymmetry inequality on dyadic radii gives polynomial growth of the inverse map and thus of the coefficient. Multiplying it by $\prod_j(z-z_j)^{q_j}$ therefore gives an entire function with polynomial growth and no zeros, which is a nonzero constant.

By Proposition 8.1, $\sum_j q_j=0$. On the exterior a branch of $G'$ has expansion $C_*^{1/6}(1+\sum_j q_j z_j/(6z)+O(|z|^{-2}))$. Integrate once around the core to obtain the period formula. Two opposite charges at distinct points have nonzero first moment. If three charges sum to zero and their first moment vanishes, the two charges of the same sign give the positive barycentric weights. ∎

## S4. Spherical trial constructions and numerical diagnostics

### The cost of a seam

**Proposition S4.1.** Let $\{P_i\}$ be the geodesic quadrilateral patches obtained by dividing each face of a cube into a square grid and projecting radially to the unit sphere. Let $\delta\asymp\theta^{1/3}$ be their diameter scale, $p_i$ their centers, and $\Sigma$ their seams counted once. For the spherical causal action and $W_1$, orthographic triangular-lattice trials give, for every fixed $0<t\le1$,

$$
\begin{gathered}
m_\theta\le \frac bA+
\frac{1}{A^2}\left[
b\sum_i\int_{P_i}(1-\cos d_S(x,p_i))\,dA_g(x)
+c(t)\theta\,\mathcal H^1(\Sigma)\right]+o(\theta^{2/3}),\\
c(t)=bt+\frac83\int_t^1(s-t)(1-s^2)^{3/2}\,ds,
\end{gathered}
$$

where $A=4\pi$. The seam coefficient is minimized at $t_*\approx0.27451$ with $c(t_*)\approx0.43846$. The full gap has $c(1)=b$.

**Proof.** Trim each patch by the intrinsic margin $t\theta/2$ and project it orthographically to the tangent plane at $p_i$. Fill the image with a triangular lattice of spacing $\theta$, with an independent uniform translation in each patch. Lift the retained sites to the sphere. Orthographic projection is nonexpanding, so within-patch distances are at least $\theta$. The margins give separation $t\theta$ across patches. The patch angles and aspect ratios are uniformly controlled, so the covering radius is $O(\theta)$ and Proposition B.5 applies to the Delaunay mesh.

Write $n$ for the total number of sites. The projected-area Jacobian at $x$ is $\cos d_S(x,p_i)$. Translation averaging and the margin area formula give

$$
A-b\theta^2\mathbb E n
=\sum_i\int_{P_i}(1-\cos d_S(x,p_i))\,dA_g(x)
+t\theta\,\mathcal H^1(\Sigma)+o(\theta^{2/3}).
$$

Each seam loses width $t\theta/2$ on either side. The $O(\delta^{-2})$ corners cost $O(\theta^2)$ each, and using area factor one in the lost strips costs $O(\delta^2\theta/\delta)$ in all. Counting the lattice tiles that meet patch boundaries gives a uniform error $O(\theta/\delta)$ after multiplying the count by $b\theta^2$. We may therefore linearize the diagonal contribution $1/(\theta^2 n)$ at $b\theta^2n=A$, with error $o(\theta^{2/3})$.

Off-diagonal contributions come from pairs across seams. Their expected counting measure is the product of the two lattice densities by independence, with relative error $O(\delta^2)$ from projection. In signed Fermi distance away from the seam endpoints by $C\theta$, integrate over the tangential displacement and the two normal distances, each at least $t\theta/2$. Rescaling by $\theta$ gives $\theta^3$ per unit seam length times the planar integral $\int_{\mathbb R^2}(|v_1|-t)_+W_1(|v|)\,dv$. The factor $(|v_1|-t)_+$ counts the allowed normal locations for the ordered pair. Both points lie within $O(\theta)$ of the seam, so the relative metric error tends to zero. Corner contributions, including pairs from cells meeting only at a corner, occupy at most $C\theta^4\delta^{-2}$ in the two area variables.

The expected unnormalized interaction is therefore $\theta^3\mathcal H^1(\Sigma)$ times the planar integral divided by $b^2\theta^4$, up to the smaller-order terms above. Replacing $n^{-2}$ in the normalization by $(b\theta^2/A)^2$ has relative error $O(\delta^2+\theta/\delta)$. Tangential integration gives $(8/3)\int_t^1(s-t)(1-s^2)^{3/2}ds$ for the planar integral. Add the diagonal term and choose phases with energy at most the mean. The normalized causal and $W_1$ energies differ by $O(\theta^2)$ on these trials.

The derivative $c'(t)=b-(8/3)\int_t^1(1-s^2)^{3/2}\,ds$ is strictly increasing and changes sign. Its zero gives $t_*$. ∎

**Corollary S4.2.** For the causal action and the kernel $W_1$ on the sphere, regular hexagonal patches give

$$
\limsup_{\theta\downarrow0}\frac{\Delta_\theta}{\theta^{2/3}}
\le \frac{5b}{8A}\left(\frac{12c(t_*)}{5b^2}\right)^{2/3}
=0.0539828\ldots .
$$

For the maximum spherical packing count the construction with $t=1$ gives

$$
\limsup_{\theta\downarrow0}
\frac{A-b\theta^2P_{S^2}(\theta)}{\theta^{2/3}}
\le \frac{5A}{8}\left(\frac{12}{5b}\right)^{2/3}
=15.4957\ldots .
$$

**Proof.** For a target hexagon side $h$ comparable to $\theta^{1/3}$, take intermediate cubed-sphere patches of diameter $\rho$ with $\rho\to0$ and $h/\rho\to0$, for example $\rho\asymp\sqrt h$. In the gnomonic chart of each intermediate patch, lay a regular Euclidean hexagonal tiling of side $h$ and clip it at the patch boundary. The images of straight tile sides are geodesic segments. The metric and area distortions at this intermediate scale are $1+O(\rho^2)$. Full hexagons have area $3bh^2$ and mean squared radius $5h^2/12$, the latter by integrating on their six equilateral subtriangles. The full-hexagon contributions to the mean orthographic area loss and seam length therefore satisfy

$$
\frac{1}{A}\sum_i\int_{P_i}(1-\cos d_S(x,p_i))\,dA_g(x)
=\frac{5h^2}{24}+o(h^2),\qquad
\frac{\mathcal H^1(\Sigma)}{A}=\frac{1}{bh}+o(h^{-1}).
$$

Intermediate chart boundaries meet $O(1/(\rho h))$ hexagons. The clipped cells therefore occupy area $O(h/\rho)$ and have perimeter $O(1/\rho)$ in total. Fill them by the same lattice rule with a full margin. Each clipped polygon has a bounded number of sides of total length $O(h)$, so its width-$C\theta$ boundary neighborhood has area at most $C(\theta\,\mathrm{perimeter}+\theta^2)$. This controls the counting errors and the pairs that could interact with a neighboring full cell. The resulting seam and corner cost is $O(\theta/\rho+\theta^2/(\rho h))=o(\theta^{2/3})$, and the bulk projection error on the clipped area is $O(h^3/\rho)=o(h^2)$.

Thus the proof of Proposition S4.1 gives an upper excess of

$$
\frac{1}{A}\left(\frac{5b}{24}h^2+\frac{c(t)}{b}\frac{\theta}{h}\right)+o(\theta^{2/3}).
$$

Optimize by $h=(12c(t)/(5b^2))^{1/3}\theta^{1/3}$ and use $t=t_*$. At $t=1$ the trial is a packing, and its area deficit is asymptotically $A^2/b$ times the excess of its normalized diagonal trial energy. The same optimization with $c(1)=b$ gives the second bound. ∎

### A logarithmic comparison scale

Use the notation of the proof of Theorem 1 in Section 1. In each component meeting $V'$, choose a charged vertex in $V'$. Its radius-$L\theta/3$ window lies in $U$ for $L\le c_0\theta^{-1/2}$, and windows from different components are disjoint. For sufficiently large $L$, Proposition 8.3 gives discrepancy at least $c\log L$ in each window, so

$$
F_U\ge c\theta^2M_\theta(L)\log L.
$$

Combine this with (3) at $L=\theta^{-1/4}$ to obtain $F_U\ge c_U\theta\sqrt{\log(1/\theta)}$, one of the scales used in the diagnostics below. If $F_U\le\theta\sqrt{\log(1/\theta)}$, then $L^2\theta^2(N')^2=o(F_U^{-1})$ and (3) gives $M_\theta(L)\ge c_U/F_U$. Substitute this into the logarithmic bound above.

### Numerical trials

We ran six causal-action searches at each of eight ranges, with $\theta=\sqrt{4\pi/(bn_0)}$ for the nominal count $n_0$. The starting configurations were a subdivided icosahedron at count $n_0$ and spherical Fibonacci sets at the rounded counts $0.91n_0,0.94n_0,0.97n_0,n_0,1.02n_0$. Each joint search over positions and weights used five successively narrower smooth cutoffs and at most 150 L-BFGS iterations per width. Positions were retracted to the sphere and the positive weights normalized to sum to one. We evaluated the original cutoff at the resulting configuration, making each reported energy a trial upper bound.

For the mesh, retain sites of weight at least $0.02(b/(4\pi))\theta^2$ and, in descending weight order, take a maximal $\theta/4$-separated subset. Form its spherical Delaunay triangulation and match individual charge units using a maximum bipartite matching. An isolated vertex in Table 1 belongs to a mutually nearest pair of equal and opposite charge with separation at most $1.5\theta$ and no third charged vertex within $3\theta$ of either endpoint.

**Table 1.** Lowest-energy trial at each range. The excess is $I_h/\theta^4-b/(4\pi)$, and charge units are matched within distance $1.5\theta$.

| $n_0$ | Support size | $\theta$ | Excess | Charged vertices | Unmatched units | Isolated vertices |
|---:|---:|---:|---:|---:|---:|---:|
| 92 | 86 | 0.39714 | 0.005564 | 28 | 12 | 0 |
| 162 | 162 | 0.29928 | 0.005059 | 36 | 12 | 0 |
| 362 | 351 | 0.20021 | 0.004457 | 24 | 12 | 0 |
| 642 | 642 | 0.15034 | 0.004847 | 36 | 12 | 0 |
| 1002 | 1002 | 0.12034 | 0.004301 | 104 | 12 | 0 |
| 1962 | 1962 | 0.08600 | 0.004583 | 168 | 12 | 0 |
| 3242 | 3242 | 0.06690 | 0.005032 | 231 | 12 | 0 |
| 4842 | 4842 | 0.05474 | 0.004881 | 405 | 12 | 2 |

At every sampled range the matching leaves exactly the twelve Euler units. The trial at the smallest range has two isolated vertices forming one pair, and the other seven trials in Table 1 have none. Figure 1 shows the mesh at that range and the matches in one window.

![Spherical defect map and a local view of opposite-sign matches](trial_defect_map.png)

**Figure 1.** The trial at $\theta=0.05474$ with 405 charged mesh vertices. Circles mark positive charge, triangles mark negative charge, and segments show matched pairs at range $1.5\theta$. The right panel uses local coordinates divided by $\theta$.

### Diagnostics for the Delaunay construction problem

Proposition B.5 suggests comparing energies with the edge departure $S_\theta=\theta^2\sum_e|d_S(e)/\theta-1|$. We measured it on the heavy-site meshes of all 48 trials. Both $S_\theta/(\theta\sqrt{\log(1/\theta)})$ and $S_\theta/\theta^{2/3}$ rise at the finer ranges of the lowest-energy trials.

We also compared the gaps in Proposition S4.1 over six ranges from $\theta=0.20$ to $0.019$. The cubed-sphere subdivision count per face direction was $\max(2,\operatorname{round}(\theta^{-1/3}))$. At each range the same five lattice phases were used for $t=t_*,0.5,1$. The optimized margin gave smaller mean strain and mean energy at every range than the full gap. At $\theta=0.019$, the mean $S_\theta$ fell from $2.499$ to $1.245$, and the mean causal excess fell from $0.008626$ to $0.004527$ (Figure 2).

![Energy excess and Delaunay edge departure for three seam gaps](patch_seam_comparison.png)

**Figure 2.** Causal energy excess and Delaunay edge departure for the three gaps. Points are means over the same five lattice phases at each range. Bands span the smallest and largest values.

Two further searches started from the optimized-gap configurations, with two phases at each range. The five-stage energy relaxation at $\theta=0.019$ reduced the mean energy excess from $0.004545$ to $0.003962$ while the mean heavy-mesh $S_\theta$ rose from $1.242$ to $1.313$.

For the direct geometric search, bounded tangent displacements came from smoothing the absolute edge departures on the current mesh. After each proposal we rebuilt the Delaunay triangulation and accepted only a decrease of $S_\theta$, with separation at least $\theta/4$, covering radius at most $2\theta$, and equal weights. The search reduced $S_\theta$ in all 12 paired trials. At $\theta=0.019$, mean $S_\theta$ fell from $1.242$ to $1.089$, and mean energy excess from $0.004545$ to $0.004320$. A one-phase trial at $\theta=0.012$ used $97{,}757$ sites and a shorter search. Its $S_\theta$ fell from $0.89128$ to $0.86031$ while the energy excess rose from $0.003156$ to $0.003724$. Thus the two objectives can respond differently to local changes of the mesh.

## S5. Prescribed observers and the scale of local averaging

Translations and rotations of the unit triangular crystal of mass $w_M=b/A$ per site form a vaguely compact family $\mathscr C_M$. Use the microscopic views of Sections 2 and 5 and the discrepancy $\mathcal D_{\theta,L}^M$ of (13), including on the causal sphere.

**Theorem S5.1.** Let $\theta_n\downarrow0$ and choose exact minimizers on the causal sphere or for (1) with $0<p\le1$ on a smooth connected closed surface.

1. At any prescribed points $x_n$ and in any orthonormal frames, all microscopic cluster points belong to $\mathscr C_M$ if and only if $\mathcal D_{\theta_n,L}^M(x_n)\to0$ for every fixed integer $L\ge1$.
2. Let $r_n\to0$ with $r_n/\theta_n\to\infty$. Sample the observation point uniformly in $B_{r_n}(x_n)$ and the frame uniformly there. For every sequence of centers $x_n$, the resulting views converge in law to the triangular crystal with uniform orientation and phase. Each sequence of centers can be moved by at most $r_n$ to points where every cluster point is crystalline in any choice of frame. On a surface with nonzero curvature somewhere, convergence uniformly over centers requires $r_n/\theta_n\to\infty$.
3. Let $E$ be the set of fixed points with a noncrystalline microscopic cluster point. This set is independent of the choice of frames. In each open patch where $|K_g|$ is bounded below by a positive constant, a residual set of fixed observers has both crystalline and noncrystalline cluster points. If $\sum_n\theta_n^{2/3}<\infty$, the set $E$ has area zero. If $\theta_n\le Cq^n$ with $q<1$, then $\dim_{\mathrm H} E\le4/3$. In every open set $U$ containing a point of nonzero curvature, $\mathcal H^{2/3}(E\cap U)=\infty$ for every sequence $\theta_n\downarrow0$.

**Proof.** Cap bounds give uniform vague precompactness. Scaled intrinsic distances converge to Euclidean distances on bounded chart sets. For any continuous cutoff supported in $B_L$, the cutoff discrepancy therefore converges along a vague subsequence to the corresponding integral of the limiting product measure. Approximate the continuous integrand by sums of separated tests and use the local mass bound. If all the discrepancies in part 1 tend to zero, these tests give $D=0$ on all support pairs of any limit. The lower potential bound and equality on the support then give the classification in Section 3, with $W_p$ in the surface case. In the other direction, a cutoff equal to one on $B_L$ and supported in $B_{L+1}$ bounds the open-ball discrepancy from above and integrates to zero for a crystal. Thus a positive lower bound on $\mathcal D_{\theta,L}^M$ along a subsequence excludes crystalline limits there. If all limits are crystalline, $d_g(x_n,Z_n)/\theta_n\to\infty$, since the window in (14) or its surface counterpart can be enlarged by any fixed observer offset. Compactness of the orthogonal group and invariance of $\mathscr C_M$ under it give frame independence for every assertion about the occurrence of either type of limit.

Fix $L$ and take $C_L\theta\le r$ with $r$ small. Averaging the square discrepancy estimate behind (21) gives, uniformly in $x$,

$$
\frac{1}{|B_r(x)|}\int_{B_r(x)}\mathcal D_{\theta,L}^M(y)\,dA_g(y)
\le C_L\bigl(r^2+\theta/r\bigr).
\tag{S2}
$$

Indeed, each pair has a set of possible centers of area at most $C_L\theta^2$. Pairs contributing on the left have distance at most $2L\theta$ and both lie in a normal-coordinate square of side comparable to $r$. The square contributes at most $C_L(r^4+r\theta)$ in normalized discrepancy, proving (S2). By the cutoff test, every limiting law of the shrinking-ball views is supported on $\mathscr C_M$. Uniform frames make it isotropic. To obtain stationarity, move the observation point along the geodesic in the frame direction $z/|z|$ by time $\theta_n|z|$ and transport the frame. This preserves the full frame measure by Section 5. The moved law and the original law conditioned on the ball differ in total variation by at most the relative area of the boundary shell of width $\theta_n|z|$, which is $O_z(\theta_n/r_n)$ in normal polar coordinates. The chart change converges uniformly on bounded windows to translation by $-z$. Hence the limiting law is stationary, and Section 3 identifies it with the uniform orientation and phase law.

To choose deterministic points in the balls, let the window size tend to infinity sufficiently slowly that (S2) bounds its mean discrepancy by a quantity tending to zero. Choose a point with discrepancy no more than twice that mean and apply part 1. If $r_n/\theta_n$ stays bounded on a subsequence, choose a charged vertex for each $x_n$ there. The test of (14), or its surface version in Section 6, then gives discrepancy at least $\eta$ about every sampled point in a fixed enlarged window. The cutoff test excludes the crystalline law along this subsequence.

For the assertions about fixed points, write $Z_n=Z_{\theta_n}$ for any allowed mesh and fix $a>0$. Each tail union $\bigcup_{n\ge N}\bigcup_{v\in Z_n} B_{a\theta_n}(v)$ is open and dense in every patch of nonvanishing curvature by the covering bound of Theorem 10. Their intersection over $N$ is residual there by Baire's theorem. Every point of this intersection lies within $a\theta_n$ of a charged vertex infinitely often, and so belongs to $E$ by the enlarged-window discrepancy bound. For crystalline subsequences, use continuous radial cutoffs in (13) equal to one on $B_{L\theta}(x)$ and zero outside $B_{(L+1)\theta}(x)$. The resulting integral is continuous in $x$ and bounded above by $\mathcal D_{\theta,L+1}^M$. For each positive integer $L$, the set where this integral is less than $1/L$ has area tending to full area, by the averaged discrepancy bound proved below. The union of these open sets over any tail of indices is dense. Intersect over $L$ and all tails. At each point of the resulting residual set, select an increasing sequence of indices for which the first $L$ windows are bounded by $1/L$, using nonnegativity and monotonicity of the open-window integrals. Part 1 gives crystalline cluster points. Intersecting the two residual sets gives the claimed coexistence for every frame choice.

On the whole surface the same Fubini argument and (27) give

$$
\int_M \mathcal D_{\theta,L}^M(x)\,dA_g(x)
\le C_L(\Delta_\theta+\theta^2)\le C_L'\theta^{2/3}.
\tag{S3}
$$

By part 1, $E$ is the countable union over positive integers $L,j$ of the limsup sets defined by $\mathcal D_{\theta_n,L}^M(x)\ge1/j$. Markov's inequality and Borel–Cantelli give the area assertion, also under the more general summability condition $\sum_n(\Delta_{\theta_n}+\theta_n^2)<\infty$. For Hausdorff measure, each set $\{\mathcal D_{\theta_n,L}^M\ge1/j\}$ is covered by radius-$2\theta_n$ balls at a maximal $\theta_n$-separated subset of it. The disjoint balls of radius $\theta_n/3$ about the selected centers lie in $\{\mathcal D_{\theta_n,L+1}^M\ge1/j\}$. Equation (S3) bounds their number by $C_{L,j}(\Delta_{\theta_n}+\theta_n^2)/\theta_n^2$. Thus $\mathcal H^s(E)=0$ whenever $\sum_n(\Delta_{\theta_n}+\theta_n^2)\theta_n^{s-2}<\infty$.

For the lower bound take a closed small geodesic disk $X$ in $U$ with $|K_g|\ge\kappa_0>0$ on a neighborhood. Use the relative balls in $X$ about $v\in Z_n\cap X$ of radius $a\theta_n$, where $a$ is sufficiently large. Their limsup lies in $E$. With $g(t)=t^2$ and $f_{\mathrm H}(t)=t^{2/3}$, the radius enlargement $g^{-1}(f_{\mathrm H}(a\theta_n))=(a\theta_n)^{1/3}$ covers each interior point of $X$ at every sufficiently large $n$ by Theorem 10. For a fixed interior point, the nearby covering vertex is eventually in $X$. The boundary of $X$ has area zero and its small relative balls have $\mathcal H^2$ comparable to their squared radii. The mass transference principle gives the original limsup full $\mathcal H^{2/3}$ measure in every relative ball, hence infinite $\mathcal H^{2/3}$ measure in the interior [4, Theorem 3]. ∎

**Corollary S5.2.** On the sphere fix any sequence of exact minimizers and any prescribed sequence of observation points and oriented frames, including a single fixed point and frame. Within the rotation orbits of those same minimizers one can realize any chosen $\nu\in\mathscr C_{S^2}$ as the full microscopic limit at the prescribed frames. One can also choose rotations so that every microscopic cluster point there is noncrystalline.

Indeed, the uniform-view law in Theorem 6 has full support on $\mathscr C_{S^2}$. Each open neighborhood of a desired crystal in the vague topology therefore has positive probability for all sufficiently large indices. Selecting views in shrinking neighborhoods and carrying their frames to the prescribed frames gives the first claim. For the second claim rotate a charged vertex to the prescribed point for each index and use (14). By Theorem 10 the vertex can be chosen at distance at most $C\theta_n^{1/3}$, so the second alternative needs only rotations of angle at most $C\theta_n^{1/3}$. For an arbitrary surface model, the same covering bound allows the prescribed centers in any compact patch of nonvanishing curvature to be moved by at most $C\theta_n^{1/3}$ to charged vertices in the original minimizers, from either sign.

There is an area-typical obstruction for slowly decreasing ranges on the sphere. Start from any sequence of exact minimizers and take independent Haar rotations. The disjoint radius-$\theta_n/16$ balls about its charged vertices have union of area comparable to $\theta_n^2\#Z_n$. At each fixed observer the rotated membership events are independent, so visits occur infinitely often almost surely if $\sum_n\theta_n^2\#Z_n=\infty$. By Theorem 3, $\sum_n\theta_n=\infty$ suffices. Fubini gives a deterministic choice of rotations for which area-almost every fixed observer has noncrystalline cluster points. Along a subsequence with summable $\theta_n^{2/3}$, Theorem S5.1 gives crystalline cluster points for area-almost every observer of that same rotated sequence.

If the ranges can also be chosen, one sequence can give both types of cluster points at every fixed observer on the sphere. Choose disjoint blocks of ranges $[a_k/2,a_k]$ with $a_k\downarrow0$ so rapidly that (S3) supplies a center of discrepancy at most $1/k$ in its $(k+1)$-window for every range in block $k$. Assign two distinct ranges in that block to each member of an $(a_k/32)$-net. At the first range rotate a center of small discrepancy to that net point. At the second range rotate a charged vertex there. Every fixed point is within $a_k/32$ of some net point in each block. By window inclusion its $k$-window at the first range has discrepancy at most $1/k$ and its radius-five window at the second range has discrepancy at least $\eta$. Precompactness and part 1 give the two types of limits.

Exact minimality matters for local sampling. Remove the mass of exact minimizers in prescribed balls of radii $r_n\to0$ with $r_n/\theta_n\to\infty$, then renormalize. The cap bound controls the removed mass by $O(r_n^2)$, and nonnegativity controls the increase of normalized energy by $O(r_n^2)$. These are asymptotically minimizing trials under Proposition S2.1, with empty fixed microscopic windows at the prescribed centers for large $n$.

**Corollary S5.3.** Along geometrically decreasing ranges, if $\Delta_\theta=O(\theta^\alpha)$ for some $0<\alpha<1$, the exceptional set of Theorem S5.1 has Hausdorff dimension at most $2-\alpha$, and its intersection with every open set containing nonzero curvature has dimension at least $\alpha$.

The covering estimate in Theorem S5.1 gives $\mathcal H^s(E)=0$ for $s>2-\alpha$ on geometric scales. For the lower bound, fix a small closed disk $X$ inside a patch where $|K_g|$ is bounded below. At points of $X$ at distance greater than $t$ from the charge set, disjoint disks of radius $t/3$ each cost strain at least $ct^4$, by the proof of Theorem 9. A maximal separated set and the strain bound following (27) give an area bound $C(\Delta_\theta+\theta^2)/t^2$ for those points. For each $0<s<\alpha$, take $t=\theta^{s/2}$. The uncovered area tends to zero. Restricting the centers to $X$ adds at most a boundary strip of area $O(t)$, so the limsup of the enlarged balls has full area in $X$. Apply mass transference with $f_{\mathrm H}(r)=r^s$ to balls of radii $\theta$ at the charged vertices, whose limsup lies in $E$. Letting $s$ increase to $\alpha$ proves the lower bound.

## S6. Multiscale charge transport

Proposition 7.1 gives a lower bound on the transport cost. Here nested conformal partitions organize the matching cost by scale and yield a weighted strain estimate near the charged sites. This appendix also gives bounds for isolated neutral pairs and for compact charge components across scales. The interaction-scale count and matching in Theorem 3 follow from the Voronoi flux construction in Section 11.

**Theorem S6.1 (hierarchical transport).** For the causal sphere and the surface models of Theorem 10 on a smooth connected closed surface with $K_g\not\equiv0$, write $F_\theta=\Delta_\theta+\theta^2$ and $N_\theta=N_\theta^++N_\theta^-$. Then

$$
\theta N_\theta\left(1+\log_+\frac{F_\theta}{N_\theta\theta^2}\right)\ge c,
\qquad
\frac{c}{\theta\bigl(1+\log_+(F_\theta/\theta)\bigr)}
\le N_\theta^\pm\le C\frac{F_\theta}{\theta^2},
$$

where $\log_+ t=\max(0,\log t)$. In particular each sign has at least $c/(\theta\log(1/\theta))$ vertices for small $\theta$, also in every fixed open set containing a point of nonzero curvature, with a local constant. A matching up to the Euler excess can be chosen with mean distance $O(\theta\log(1/\theta))$. Among all charged vertices, the fraction forming microscopic neutral pairs isolated to a fixed positive multiple of the mean spacing $N_\theta^{-1/2}$ in a compact curved patch is $O(\theta^{1/6}\sqrt{\log(1/\theta)})$. On the sphere this estimate is global.

### A common family of conformal coordinates

Take finitely many isothermal disks with a smooth partition of unity $\{\omega_\alpha\}$ compactly supported in them. Let $\Phi_\alpha$ be the principal Beltrami maps used to obtain (20), constructed on disks larger than the supports. Since $S_\theta(M)=O(F_\theta)$, the maps tend uniformly to the identity.

On fixed interior subdisks compare physical and conformal distances down to $c\theta$, for any fixed $c>0$. Proposition 7.1 gives the upper capacity estimate. For the lower one, pull an admissible potential back from the image of $r<|z-x|<R$. Its Dirichlet energy dominates the radial derivative energy with weight $(1+C|\mu_B|)^{-1}$. Weighted Cauchy–Schwarz along almost every ray, followed by Jensen's inequality on the angles, gives the lower bound

$$
\operatorname{Cap}\bigl(\Phi_\alpha(A_{r,R})\bigr)
\ \ge\
\frac{(2\pi)^2}{2\pi\log(R/r)+C\int_{A_{r,R}}|\mu_B(z)|\,|z-x|^{-2}\,dz}
\ \ge\ \frac{2\pi}{\log(R/r)+C}.
$$

Here the last integral is uniformly bounded for $r\ge L_0\theta$ as in Proposition 7.1. Write $M_r$ for the maximal image distance from $\Phi_\alpha(x)$ on the inner circle and $m_R$ for the minimal one on the outer circle. A round radial potential gives capacity at most $2\pi/\log(m_R/M_r)$ when $M_r<m_R$. Since $R$ is fixed and $m_R\ge R/2$ for small $\theta$, this implies $M_r\ge c'r$. If $M_r\ge m_R$, the same lower bound holds directly. Quasisymmetry compares minimum and maximum image distances on a circle, and extends the estimate from $L_0\theta$ down to any fixed fraction of $\theta$. All comparisons are on charts with fixed margins. In particular a ball of conformal radius $s\ge L_0\theta$ whose center is in an interior subdisk has preimage in a physical ball of radius $Cs$.

Normalize the pulled-back functions to retain a partition of unity at the physical points

$$
w_\alpha(x)=
\frac{\omega_\alpha(\Phi_\alpha(x))}
{\sum_\beta\omega_\beta(\Phi_\beta(x))}.
$$

Coordinates and extension by zero at the edge of each chart are understood in this formula. The maps converge uniformly and the original weights sum to one, so the denominator is bounded below. In the $\Phi_\alpha$ chart on the support of $w_\alpha$, the weights and their first two derivatives are uniformly bounded. The coordinate transitions are holomorphic or antiholomorphic, according to orientation. Chart margins and uniform closeness bound their images on disks of fixed radius near each nonzero term. Apply Cauchy's estimates there and extend the functions by zero off their interior supports.

Now take a cutoff $\xi$ in a $\Phi_\alpha$ chart with support of conformal diameter $Cs$ and derivatives of order $j\le2$ bounded by $C_js^{-j}$. For $|\xi|\le1$ and $L_0\theta\le s\le s_0$, with $L_0$ large and $s_0$ small,

$$
\left|\langle\kappa_\theta,\xi\rangle\right|\le C(s^2+\theta/s).
$$

To see this, center a separately normalized isothermal coordinate disk about a point of its physical support. Take its radius a large fixed multiple of $s$. Distance comparison places the support strictly in the interior. Rescale by $s$ and use a local principal solution there. In these scaled coordinates the strain is $O(s^2+\theta/s)$ by (21), and the principal solution is uniformly close to the identity when $L_0$ is large and $s_0$ small. The transition to $\Phi_\alpha$, after subtracting its value at the center and dividing its coordinate lengths by $s$, has bounded image on the local disk by distance comparison. Cauchy's estimates bound its first two derivatives on the interior and hence the Hessian of the cutoff in the local principal coordinate. Apply (20) there, with smooth curvature contribution $O(s^2)$.

### Signed charge on nested smooth partitions

Let $B_m$ be the cardinal spline given by the $m$-fold convolution of $\mathbf 1_{[0,1]}$, with fixed $m\ge5$. Its integer translates form a nonnegative partition of unity and the dyadic refinement identity is

$$
B_m(t)=2^{1-m}\sum_{\ell=0}^m\binom m\ell B_m(2t-\ell).
$$

Convolving the unit-interval partition and its refinement into halves gives these identities. At scale $r>0$ use the partition

$$
\chi_{\alpha,k}^{r}(x)=w_\alpha(x)\prod_{j=1}^2
B_m\bigl(\Phi_\alpha(x)_j/r-k_j\bigr),
\qquad k\in\mathbb Z^2.
$$

The partition sums to one on $M$, with bounded overlap, support diameter $Cr$ and Hessian bound $Cr^{-2}$ in the respective conformal charts. For a subset of positive charge units retain every partition function positive at one of its vertices. Their sum is at most one and exactly one on the selected units. Its negative sites lie within physical distance $Cs$ of the subset when the scale is $s$, by distance comparison. Each retained function contributes at most $C(s^2+\theta/s)$ in the cutoff estimate, and their number is at most a fixed multiple of the number of selected units. The same reasoning applies with signs reversed. Hall's theorem gives a partial matching at distances at most $Cs$. With the fixed net charge included in the deficiency, the number of unmatched units is at most

$$
C N_\theta(s^2+\theta/s).
$$

The bound absorbs the fixed net charge since $N_\theta\ge c\theta^{-2/3}$ by Theorem 9 and the minimum of $s^2+\theta/s$ has order $\theta^{2/3}$.

Put $a_{\alpha,k}(r)=\langle (3/\pi)\kappa_\theta,\chi_{\alpha,k}^{r}\rangle$ and let $A(r)=\sum_{\alpha,k}|a_{\alpha,k}(r)|$. One bound comes from testing (20) in each fixed chart against the sum of partition functions weighted by the signs of their amounts. This sum has sup norm at most one and Hessian at most $Cr^{-2}$ by bounded overlap in $\Phi_\alpha$ coordinates. Summing the finitely many comparisons yields

$$
A(r)\le C(1+F_\theta/r^2).
$$

Bounded overlap leaves at most $C N_\theta$ nonzero amounts. Applying the local cutoff estimate to each gives the other bound

$$
A(r)\le C N_\theta(r^2+\theta/r).
$$

Both estimates hold for $L_0\theta\le r\le r_0$.

### Transport through the hierarchy

Take dyadic radii from $r_0$ down to a scale between $L_0\theta$ and $2L_0\theta$. Split each unit among the finest nodes by the partition weights, at total cost at most $C N_\theta\theta$. The coordinate planes remain separate. At each node cancel opposite amounts and send the residual to the next coarser scale. The refinement coefficients are nonnegative and their sum over possible parents of a child is one, since the sums of the even and odd binomial coefficients both equal $2^{m-1}$. It follows inductively that the uncancelled signed amount at a node of scale $r$ is $a_{\alpha,k}(r)$. The coordinate length of any transport edge to its parent is $O(r)$. At the coarsest level at most $A(r_0)$ units remain. Cancellations always occur within the same chart, where the coordinate distance between distinct original mesh vertices controls their physical distance. Thus, by following the paths of the labeled fractional amounts, this gives a partial fractional matching in the physical metric of cost at most

$$
C\left[N_\theta\theta+\sum_{r}r A(r)\right]
\le C\left[r_0+\frac{F_\theta}{\theta^{1/3}}+
N_\theta\theta\left(1+\log_+\frac{F_\theta}{N_\theta\theta^2}\right)\right].
$$

For $r\le\theta^{1/3}$ the local bound gives $rA(r)\le C N_\theta\theta$. The global bound gives $C(r+F_\theta/r)$ at every scale. Sum the minimum below $\theta^{1/3}$ and use the global bound above. The terms $r$ sum to $O(r_0)$, and $F_\theta/r$ sums to $O(F_\theta/\theta^{1/3})$ above $\theta^{1/3}$. Below, the constant cost $C N_\theta\theta$ occurs on at most $C(1+\log_+(F_\theta/(N_\theta\theta^2)))$ dyadic levels before the crossover, and the remaining terms decay geometrically. The finitely many chart constants are independent of $r_0$. Scale the fractional flow proportionally to the integer part of its matched mass. The finite bipartite minimum-cost flow with this required value and unit vertex capacities has an integral minimizer of no greater cost. At most two additional units remain unmatched.

For fixed $r_0$, $A(r_0)\le C(1+F_\theta/r_0^2)$ is bounded by a constant independent of $r_0$ for sufficiently small $\theta$. Proposition 7.1 therefore bounds the cost of the resulting matching below by a fixed positive constant. Choose $r_0$ small to absorb its additive contribution in the cost bound and use $F_\theta/\theta^{1/3}=O(\theta^{1/3})$. This gives the first inequality of the theorem. With $x=N_\theta\theta$, use $\log_+(F_\theta/(N_\theta\theta^2))\le\log_+(F_\theta/\theta)+\log_+(1/x)$ and the fact that $x\log_+(1/x)\to0$ as $x\downarrow0$. This gives the stated count lower bound. Bounded valence and the fixed Euler excess give it for each sign. Pair any remaining opposite units at arbitrary distances to leave only the Euler excess. This costs $O(1)$ and, on dividing the total bound by the number of pairs, gives the asserted mean distance. Finally the fraction of charges belonging to the isolated pairs described in Corollary B.3 is at most $CF_\theta/(\theta\sqrt{N_\theta})$, which gives the claimed decay using $F_\theta\le C\theta^{2/3}$.

For the localized lower bound let $U$ be the given curved open set and fix a smaller disk $V$ in $U$ where curvature has a strict sign. Choose $r_0$ small relative to the distance from $V$ to the complement of $U$. Keep fractional paths with an endpoint in $V$. Nonnegative refinement allows a label to reach a node only if its original site lies in the node's support. Thus two sites reaching a common node are at distance at most $Cr_0$, and every visited support lies within another $Cr_0$ of the sites. With the chosen $r_0$, these supports lie in $U$. The same observation counts any unmatched mass originating in $V$ in the restricted top-level residual. In the cost bound use the sums over just those nodes with support in $U$, and use $N_\theta(U)$ in the local estimate for $A(r)$. The global estimate for $A(r)$ also bounds the restricted sums.

For each sign in $V$, require at least the floor of its fractionally matched mass. Impose these two lower capacities on group arcs in the bipartite network. Integral minimum-cost flow meets the capacities at no greater cost. This leaves only $O(1)$ unmatched labels in $V$. The test in Proposition 7.1 can be supported in a smaller curvature disk inside $V$, avoiding only these labels. For small $\theta$ the conformal displacement keeps all sites outside $V$ out of the test. The same cost lower bound and the same scale sum now give $N_\theta(U)\ge c_U/(\theta\log(1/\theta))$. Apply the total count bound in a still smaller curved open set. Every vertex there has an opposite sign within $C\theta$, and separation bounds the multiplicity of the resulting assignment. Both sign counts in $U$ satisfy the same lower bound. ∎

### Weighted strain near the charged set

**Proposition S6.2.** Put $d_\theta(x)=d_g(x,Z_\theta)$. For the models of Theorem S6.1, for sufficiently small $\theta$,

$$
1\le C\left[\theta N_\theta+
\int_M\frac{|h_\theta-g|_g}{\theta+d_\theta(x)}\,dA_g(x)\right].
$$

**Proof.** In the estimate of each nonzero $a_{\alpha,k}(r)$, retain the actual strain of its local chart. Choose its chart center at a charged vertex where the partition function is positive. The cutoff comparison gives

$$
|a_{\alpha,k}(r)|\le C\left[r^2+
\frac1{r^2}\int_{B_{Cr}(x_{\alpha,k})}|h_\theta-g|_g\,dA_g\right].
$$

There are $O(r^{-2})$ such coordinate nodes. Their comparison disks have bounded overlap by the distance comparisons in Section S6, and all lie where $d_\theta\le Cr$. It follows that

$$
r A(r)\le Cr+\frac C r\int_{d_\theta\le Cr}|h_\theta-g|_g\,dA_g.
$$

Insert the bound in the cost of the hierarchy and interchange the sum and integral. The inverse radii with $Cr\ge d_\theta(x)$ sum to at most $C/(\theta+d_\theta(x))$. The first terms sum to $Cr_0$. Once $r_0$ is fixed the matching leaves a bounded number of units unmatched, so Proposition 7.1 gives a positive lower bound on its cost. Take $r_0$ small to absorb $Cr_0$. ∎

### Compact charge components across scales

**Proposition S6.3.** In the spherical causal model and the surface model $W_1$, choose joining lengths $L_j\theta$ with $L_j=L_0 A_0^j\le c_0\theta^{-1/2}$, where $A_0,L_0$ are sufficiently large fixed constants and $c_0$ is small. At each scale join two charged vertices when their distance is at most $L_j\theta$. Mark a connected component if its diameter is at most $aL_j\theta$, where $a>0$ is a sufficiently small fixed constant. If $h(v)$ is the number of marked components containing a vertex $v$ across these scales, then for some $\gamma>0$,

$$
\theta^2\sum_{v\in Z_\theta}(1+\gamma)^{h(v)}
\le C(\Delta_\theta+\theta^2).
$$

In particular, if a fixed positive fraction of the charged vertices belongs to marked components at at least $s\log(1/\theta)$ scales for a fixed $s>0$, then $N_\theta\le C\theta^{-4/3+\kappa}$ for some $\kappa>0$. In a sequence with $\Delta_\theta+\theta^2=O(\theta^2 N_\theta)$ the fraction of vertices with $h(v)\ge m$ is $O((1+\gamma)^{-m})$.

**Proof.** At each marked component root the normal chart at one of its charge vertices and put $R=\varepsilon L_j$ in Proposition 8.4. Choose small $\varepsilon$, then $a\ll\varepsilon$, then large $A_0,L_0$. The inner square $H_{R/2}$ contains the component and a fixed microscopic window about each of its vertices. The outer square $H_{5R}$ is contained in the physical ball of radius $5\sqrt2\,\varepsilon L_j\theta$ about the root. Every other component is at distance greater than $L_j\theta$, so the working annulus is charge-free. Proposition 8.4 and nonnegativity make the outer discrepancy at least $1+\gamma$ times the inner one.

As the joining threshold increases, components are nested or disjoint. For nested marks, the child outer square lies in the parent inner square. Their roots are within $aL_{\rm parent}\theta$ and the child outer radius is at most $5\sqrt2\,\varepsilon L_{\rm parent}\theta/A_0$. For disjoint marks, their roots are separated by more than the larger joining length, so their outer squares are disjoint. Fixed microscopic windows of the parent's vertices that lie outside a child component are also disjoint from that child's outer square by the same separation at the child's scale. The microscopic windows themselves have uniformly bounded overlap.

Each fixed charge window contributes at least $\eta$ by (14) or Section 6. Assign each vertex the base contribution $\eta/K$, where $K$ bounds the overlap of fixed charge windows. Inside each marked square sum the discrepancies of the child squares and the base contributions of vertices outside them. The parent's charge-free annulus multiplies this sum by $1+\gamma$. If the same component is marked at several scales, its corresponding squares are nested and each mark contributes its own factor. At the top the outer squares are disjoint, and the uncovered charge windows give their base contributions by the same overlap bound. Positivity of $D_0$ gives the sum of the weighted contributions. Finally (27), with its uniform global error, bounds this sum times $\theta^2$ by $C(\Delta_\theta+\theta^2)$. Both consequences follow directly by counting the indicated vertices and using $\Delta_\theta=O(\theta^{2/3})$ for the first. ∎

## Data and code availability

The [interval verification program](check_planar_minorant.py) reproduces the bound in Appendix A of the article.

The numerical results in Section S4 use the [weighted configurations](trial_configurations.npz), [trial records](trial_results.json) and [edge measurements](trial_strain.csv). The seam and relaxation records include the [seam measurements](patch_seam_results.json), [patch relaxation data](patch_relaxation_results.json), [strain relaxation data](strain_relaxation_results.json) and [finest strain trial](strain_fine_results.json).

The [sphere search](sphere_trials.py), [seam trials](patch_seam_trials.py) and [strain trials](strain_trials.py) implement the experiments. The [sphere plotting script](plot_sphere_trials.py) and [strain plotting script](plot_strain_trials.py) plot the diagnostics.

## References

1. Finster, F., Schiefeneder, D. On the support of minimizers of causal variational principles. *Archive for Rational Mechanics and Analysis* **210**, 321–364 (2013). [DOI: 10.1007/s00205-013-0649-1](https://doi.org/10.1007/s00205-013-0649-1) [Revised preprint](https://arxiv.org/abs/1012.1589v4)

2. Motzkin, T. S., Straus, E. G. Maxima for graphs and a new proof of a theorem of Turán. *Canadian Journal of Mathematics* **17**, 533–540 (1965). [DOI: 10.4153/CJM-1965-053-6](https://doi.org/10.4153/CJM-1965-053-6)

3. Iwaniec, T., Martin, G. The Beltrami equation. *Memoirs of the American Mathematical Society* **191**(893) (2008). [DOI: 10.1090/memo/0893](https://doi.org/10.1090/memo/0893)

4. Beresnevich, V., Velani, S. A mass transference principle and the Duffin–Schaeffer conjecture for Hausdorff measures. *Annals of Mathematics* **164**(3), 971–992 (2006). [DOI: 10.4007/annals.2006.164.971](https://doi.org/10.4007/annals.2006.164.971)
