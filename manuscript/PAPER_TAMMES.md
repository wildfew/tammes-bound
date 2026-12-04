# A power-law improvement of the Tammes bound and coordination defects on curved surfaces

**Qiwei Zhang**

## Abstract

Let $d_N$ be the largest possible minimum geodesic distance among $N$ points on the unit sphere. We improve Fejes Tóth's 1943 bound for the Tammes problem. For some $c,\eta>0$ and all sufficiently large $N$,

$$
d_N\le \sqrt{\frac{8\pi}{\sqrt3\,N}}-cN^{-1+\eta/2}.
$$

The power-law deficit extends to smooth connected closed surfaces with nonzero Gaussian curvature somewhere. A construction with geodesic strips gives an upper bound of order $N^{-5/6}$ for the deficit, with an explicit curvature-dependent coefficient.

In a maximum-cardinality packing at separation $\theta$, every fixed open patch $U$ containing a point of nonzero curvature has at least $c_U/\theta$ Delaunay vertices of degree below six and at least $c_U/\theta$ of degree above six. The same lower bounds hold for every triangulation of the intrinsic Delaunay faces. Opposite charge units can be paired at mean geodesic distance $O(\theta)$. On the sphere the count holds in every nonempty open patch, and twelve positive units remain unpaired. At each sufficiently large $N$, some $N$-point best packing has at least $c\sqrt N$ defects of each sign.

A Fourier minorant measures the departure from the triangular lattice. A replacement argument at successive annuli amplifies the discrepancy around a defect and gives the power in the packing bound. The flux of a rotation angle across Voronoi sides gives the two sign counts.

**Keywords.** Tammes problem, spherical cap packing, Gaussian curvature, coordination defects, Delaunay triangulation, triangular crystallization, short-range interaction energies.

**Mathematics Subject Classification (2020).** Primary 52C17. Secondary 49J45, 53C21, 82D25.

## 1. Introduction and main results

Tammes's 1930 study of pollen grains led to the problem of packing $N$ equal caps on the unit sphere [1]. Their largest common radius is half the greatest achievable minimum distance between their centers. Write $d_N(M)$ for this optimal separation on a closed surface $M$ and $P_M(\theta)$ for the largest number of sites whose mutual distances are at least $\theta$. On the sphere, write $d_N=d_N(S^2)$.

Fejes Tóth's 1943 upper bound has leading term $C_\triangle N^{-1/2}$, where $C_\triangle=\sqrt{8\pi/\sqrt3}$, and a correction of order $N^{-3/2}$ [2]. Böröczky showed in 2001 that the actual deficit $C_\triangle N^{-1/2}-d_N$ is $\omega(N^{-3/2})$ [3, (4)–(5) and the remark on p. 308]. Theorem 1 gives a power-law lower bound for that deficit. The argument works on any smooth connected closed surface with nonzero Gaussian curvature somewhere.

Böröczky also obtained the $O(N^{-5/6})$ upper bound for the spherical deficit [3, eq. (4)]. The strip construction in Section 9 gives an explicit bound of approximately $2.491204$ for the limit superior of $N^{5/6}(C_\triangle N^{-1/2}-d_N)$. On a general surface the coefficient comes from an integral of the curvature.

Curvature also affects the arrangement of neighbors. A Delaunay vertex of degree $k$ has charge $6-k$. Euler's identity fixes the sum of the charges at $6\chi(M)$, which is twelve on the sphere and zero on a torus. Theorem 2 counts the two signs separately, even in a curved patch of a torus. The bounds hold for every triangulation of the Delaunay faces. They give a scale for the excess dislocations seen in spherical colloidal crystals [4].

### Short-range interaction models

Let $(M,g)$ be a smooth connected closed Riemannian surface of area $A$, with geodesic distance $d_g$, Gaussian curvature $K_g$ and Euler characteristic $\chi(M)$. For $p>0$ we use the repulsion

$$
I_{\theta,p}^M(\mu)=\iint W_p(d_g(x,y)/\theta)\,d\mu(x)d\mu(y),
\qquad F_{\theta,p}^M=\theta^{-2}I_{\theta,p}^M,
\qquad W_p(r)=(1-r^2)_+^p .
\tag{1}
$$

We minimize over Borel probability measures. Write $W=W_1$, set $W_0(r)=\mathbf 1_{\{r<1\}}$, and let $b=\sqrt3/2$, the covolume of the unit triangular lattice. Equal weights on a maximum-cardinality $\theta$-packing give $F_{\theta,p}^M=1/(\theta^2P_M(\theta))$ for every $p\ge0$, since only the diagonal contributes. The clique bound of Motzkin and Straus gives this exact minimum for the hard cutoff [5]. To bound $P_M(\theta)$ from above we use the lower bound for the soft cutoff $W_1$.

The same short-range limit occurs in the spherical causal model of Finster and Schiefeneder [6]. Let $\tau\ge1$, $h=1-2/\tau^2$ and $\theta=\arccos h=2\arcsin(1/\tau)$. The energy on $S^d$ and its minimum are

$$
k_h(t)=(1+t)(t-h)_+,\qquad
I_h(\mu)=\iint k_h(x\cdot y)\,d\mu(x)\,d\mu(y),\qquad
E_\theta=\min_{\mu\in\mathcal P(S^d)} I_{\cos\theta}(\mu).
$$

Here $\mathcal P$ denotes the Borel probability measures and $a_+=\max(a,0)$. On $S^2$ the original action is $2\tau^4I_h$. Zhang's local cap estimates give the uniform mass and atom bounds needed for the causal rescaling [7, Proposition 7.1].

Let $J(\mu)$ denote the energy for a continuous kernel $K$ and let $U_\mu(x)=\int K(x,y)\,d\mu(y)$ be its potential. If $\mu$ minimizes $J$, the right derivative at zero along $(1-t)\mu+t\delta_x$ is nonnegative. This derivative is $2(U_\mu(x)-J(\mu))$. Integration against $\mu$ and continuity give

$$
U_\mu\ge J(\mu)\quad\text{everywhere},\qquad
U_\mu=J(\mu)\quad\text{on }\operatorname{supp}\mu .
\tag{2}
$$

On the surface put $m_\theta=\min F_{\theta,p}^M$ for $0<p\le1$. On the causal sphere $S^2$ put $A=4\pi$ and $m_\theta=E_\theta/\theta^4$. In both cases write $\Delta_\theta=m_\theta-b/A$ and $F_\theta=\Delta_\theta+\theta^2$. The radial discrepancy is $D_0(r)=W_1(r)-f(r,0)$, where $f$ is the planar Fourier minorant constructed from [8] in Section 3.

### Packing deficit and charge estimates

**Theorem 1.** Let $M$ be a smooth connected closed surface with $K_g\not\equiv0$. There are constants $c,\eta>0$ such that for sufficiently small $\theta$ and sufficiently large $N$, respectively,

$$
P_M(\theta)\le \frac{A}{b\theta^2}-c\theta^{-1-\eta},
\qquad
d_N(M)\le \sqrt{\frac{A}{bN}}-cN^{-1+\eta/2}.
$$

The normalized energy excess satisfies $\Delta_\theta\ge c\theta^{1-\eta}$, uniformly for $W_p$ with $0<p\le1$ and also for the spherical causal action. Let $\mu_\theta$ be an exact minimizer for $W_1$ or the spherical causal action. In every fixed open set $U$ containing a point of nonzero curvature there are $c_U,\eta_U>0$ such that, for all sufficiently small $\theta$,

$$
\theta^{-2}\iint_{U\times U}D_0(d_g(x,y)/\theta)\,d\mu_\theta(x)d\mu_\theta(y)
\ge c_U\theta^{1-\eta_U}.
$$

**Theorem 2.** Let $(M,g)$ be a smooth connected closed surface of area $A$ with $K_g\not\equiv0$. For sufficiently small $\theta$, let $X_\theta$ be a maximum-cardinality $\theta$-packing on $M$ and triangulate its intrinsic Delaunay faces in any way. Set

$$
G_\theta=A-b\theta^2\#X_\theta,\qquad F_\theta^{\rm pack}=G_\theta+\theta^2.
$$

Let $N_\theta^+(U)$ and $N_\theta^-(U)$ count the vertices in $U$ with positive and negative charge $6-k$, respectively. For every fixed open set $U\subseteq M$ containing a point of nonzero Gaussian curvature and all sufficiently small $\theta$,

$$
\frac{c_U}{\theta}\le N_\theta^\pm(U)\le N_\theta^\pm(M)
\le C\frac{F_\theta^{\rm pack}}{\theta^2}.
$$

On $M$, opposite charge units admit a matching of mean geodesic length $O(\theta)$ leaving $6|\chi(M)|$ units unpaired. There is a choice of $N$-point best-packing optimizer for every sufficiently large $N$ with between $c\sqrt N$ and $CN^{2/3}$ charged vertices of each sign. For each fixed $U$ as above, these optimizers have at least $c_U\sqrt N$ vertices of each sign in $U$ for all sufficiently large $N$ depending on $U$. The bounds hold for every triangulation of the intrinsic Delaunay faces. At a cardinality where $d_{N+1}(M)<d_N(M)$ they hold for every optimizer. In particular, on $S^2$ the local counts hold in every nonempty open patch and the matching leaves twelve units unpaired.

**Theorem 3.** Let $\mu_\theta$ minimize the causal action on $S^2$ or $F_{\theta,p}^M$ with $0<p\le1$ on a fixed smooth connected closed surface with $K_g\not\equiv0$. Use the heavy-atom mesh of Section 4 for the causal action and the cluster mesh of Section 6 for $F_{\theta,p}^M$. In every fixed open set $U$ containing a point of nonzero curvature, the mesh has at least $c_U/\theta$ charged vertices of each sign for all sufficiently small $\theta$. On the whole surface, opposite charge units admit a matching of mean geodesic length at most $C\theta$, leaving $6|\chi(M)|$ units unpaired.

### From local strain to the Tammes bound

**Proof of Theorem 1.** In a curved patch, a charge-free disk of radius $r$ costs at least $cr^4$ in strain. We use that cost to bound the number of charged components in the patch. Around each small component there are many empty annuli, and a replacement at each such scale gives a fixed factor of growth in the discrepancy. Sections 4 and 6–8 give the local estimates used below.

For $W_1$ and the causal action, take $V\Subset V'\Subset U'\Subset U$ with $|K_g|$ bounded below on $V$. Let $F_U$ be the local discrepancy in the theorem plus $\theta^2$. The charge detection and edge strain estimates in Sections 4 and 6, summed with bounded overlap, give $N'=\#(Z_\theta\cap U')\le CF_U/\theta^2$ and $S_\theta(V)\le CF_U$. Here $Z_\theta$ is the charged set of the minimizing mesh and $S_\theta(V)$ is the integrated strain of its equilateral comparison metric.

Join the charged vertices in $U'$ whose geodesic distance is at most $L\theta$, and let $M_\theta(L)$ count the components meeting $V'$. Span these components by trees of shortest geodesic edges. Their total length $\ell$ is at most $L\theta N'$. Traversing a tree of length $\ell_i$ twice covers its radius-$r$ neighborhood by $O(1+\ell_i/r)$ disks of radius $2r$. The total neighborhood area is at most $C(M_\theta(L)r^2+\ell r)$. Choose $r=c/(1+\sqrt{M_\theta(L)}+\ell)$. Take $c$ below the margin from $V$ to the complement of $V'$ and below the margin of a fixed interior subdisk of $V$. A further decrease of $c$ makes the neighborhoods cover at most half that subdisk. Every uncounted charge lies outside $V'$. A maximal packing of the remaining area gives at least $c'/r^2$ disjoint charge-free disks of radius $r/4$ in $V$. The local curvature estimate in Theorem 9 costs at least $c''r^4$ per disk. Summing gives

$$
F_U\ge\frac{c_U}{1+M_\theta(L)+L^2\theta^2(N')^2}.
\tag{3}
$$

Take $L=\theta^{-1/4}$ and suppose $F_U\le\theta^{1-\eta_U}$ for small $\eta_U>0$. Since $L^2 F_U^3/\theta^2\to0$ if $\eta_U<1/6$, the component bound (3) gives $M_\theta(L)\ge c_U/F_U$. The bound on $N'$ gives at least half of these components with at most $k\le C_U F_U^2/\theta^2\le C_U\theta^{-2\eta_U}$ vertices. Each meets $V'$ and has diameter at most $(k-1)L\theta=O_U(\theta^{3/4-2\eta_U})$. The margin between $V'$ and the complement of $U'$ puts the entire radius-$L\theta$ neighborhood in $U'$ for small $\theta$.

To find a root with many empty annuli, use the following observation. In a finite metric set $S$ of $k$ points, some root has other points in at most $C\log(2k)$ dyadic annuli. The same holds for any fixed ratio of consecutive radii. Start with a ball $B(c,R)$ containing $S$ and centered at one of its points. Let $d$ be the largest distance from $c$ to a site in the concentric half-ball. If $d=0$, take $c$ as the root. Otherwise choose $y$ at distance $d$. The balls of radius $d/8$ about $c$ and $y$ are disjoint and lie inside the old ball. Keep the one with fewer points and repeat. Each step at least halves the number of sites. The next center moves by at most half the current radius, and the next radius is at most one sixteenth of it. Thus the final root lies within distance $9R'/16$ of the center of each retained ball of radius $R'$.

Sites discarded on passing to $R'=d/8$ lie at least $cR'$ from the final root. If $d\le R/8$, the discarded sites in the old half-ball lie within $3d$ of the root, and the others lie at distances between $R/4$ and $2R$. These two intervals meet only a bounded number of dyadic annuli. If $d>R/8$, the ratio of largest to smallest distances of the discarded sites is bounded. The terminal ball also contributes a bounded number of annuli. Summing over the steps proves the selection claim.

Choose a root in each of these components by the selection claim. Its normal-chart annuli at radii $R_j=16^j R_0$ up to $cL$, for a small fixed $c$, lie in the radius-$L\theta/3$ window. The joining rule and the margin in $U'$ exclude every other component from that window. Distances from the root are comparable to the chart maximum norm, so at most $C_*\log(2k)$ annuli are occupied. There are $\log(1/\theta)/(4\log 16)+O(1)$ scales in all. Choose $\eta_U$ such that $2C_*\eta_U<1/(8\log 16)$. At least half of the annuli are then charge-free for small $\theta$.

At each charge-free scale, Proposition 8.4 adds at least a fixed positive fraction of the smaller square's discrepancy. The square and annulus in that proposition are disjoint, and $5R_j<R_{j+1}/2$. At intervening scales the discrepancy is nondecreasing. Starting with the positive root bound and iterating over the charge-free scales gives at least $cL^\gamma$ in the window, with $\gamma>0$ fixed once the fraction of charge-free scales is fixed. The windows are disjoint, and there are at least $c_U/F_U$ of them. Hence $F_U\ge c_U\theta^2 L^\gamma/F_U$, or $F_U\ge c_U\theta^{1-\gamma/8}$. We may choose $\eta_U<\gamma/8$, which contradicts the assumed upper bound for small $\theta$. The term $\theta^2$ in $F_U$ is of smaller order, giving the local statement.

The spectral inequality (27) bounds the normalized excess below by the local discrepancy minus $O(\theta^2)$. For $0<p\le1$, the pointwise comparison $W_p\ge W_1$ gives the same energy lower bound. Equal weights on a best packing give $\min F_{\theta,1}^{M}\le1/(\theta^2P_M(\theta))$. Expanding the reciprocal gives the bound on $P_M$. At $\theta=d_N(M)$, use $N\le P_M(d_N(M))$ and $d_N(M)\asymp N^{-1/2}$ to obtain the separation deficit. ∎

### Why both signs occur

For the defect count, a local curvature test puts a positive lower bound on the cost of pairing charges in a curved patch. The rotation of the equilateral development gives a flow across Voronoi sides. On a patch $U$ its cost is at most $C(\theta\#(Z_\theta\cap U)+\theta^{1/3})$. This forces at least $c_U/\theta$ charged vertices in $U$. Each has an opposite-sign neighbor within $C\theta$, and separation bounds how many vertices can share that neighbor. Applying the argument on a smaller patch keeps both signs inside $U$. Sections 10 and 11 give the details for optimal packings, using the curvature and strain estimates of Sections 6 and 7.

Sections 2–5 give the planar cell comparison and the microscopic estimates used to detect charges. Section 8 proves the annular replacement, and Section 9 gives the packing construction. Appendix A verifies the Fourier minorant, and Appendix B gives further estimates for defects and trial energies. The [supplement](PAPER_TAMMES_SUPPLEMENT.md) contains the other cutoff regimes and support results, prescribed-observer limits, multiscale transport, and numerical trials.

## 2. The Euclidean cell problem and the small-range limit

Let $A_d$ be surface area measure on $S^d$, let $d_S$ be geodesic distance, and write $W(r)=(1-r^2)_+$. For $R>0$ set

$$
e_d(R)=\min_{\lambda\in\mathcal P([0,R]^d)}
\iint W(|u-v|)\,d\lambda(u)d\lambda(v).
$$

With total mass $R^d$, the minimal energy per unit volume is $R^d e_d(R)$. The energy includes the diagonal and the masses may vary.

**Theorem 4.** There is a constant $0<c_d<\infty$ with

$$
c_d=\lim_{R\to\infty}R^d e_d(R)=\sup_{R>0}R^d e_d(R),\qquad
R^d e_d(R)\le c_d\le (R+1)^d e_d(R).
\tag{4}
$$

As $\theta\downarrow0$, the functionals $\theta^{-(d+2)}I_{\cos\theta}$ on $\mathcal P(S^d)$ $\Gamma$-converge in the weak topology to

$$
F(\mu)=
\begin{cases}
c_d\displaystyle\int_{S^d}\rho^2\,dA_d,&d\mu=\rho\,dA_d,\quad\rho\in L^2(dA_d),\\
+\infty,&\text{otherwise}.
\end{cases}
\tag{5}
$$

The minimizers converge weakly to uniform surface probability, and the rescaled minimum converges to $c_d/A_d(S^d)$. Using $\theta=2\arcsin(1/\tau)$ on $S^2$ gives

$$
\lim_{\tau\to\infty}\min_{\mu\in\mathcal P(S^2)}2\tau^4 I_h(\mu)=\frac{8c_2}{\pi}.
\tag{6}
$$

### Euclidean cell estimates

Partition a cube of side $L$ into at most $\lceil L/R\rceil^d$ cells with closures in translates of $[0,R]^d$, assigning shared boundary points to one cell. Dropping cross-cell interactions and summing the squares of the cell masses gives $e_d(L)\ge e_d(R)/\lceil L/R\rceil^d$. For the upper bound, place $\lfloor L/(R+1)\rfloor^d$ cubes of side $R$ a distance at least one apart and put equal masses in them with the optimal distribution. This gives $e_d(L)\le e_d(R)/\lfloor L/(R+1)\rfloor^d$ for $L\ge R+1$.

As $L\to\infty$ these estimates put the liminf and limsup of $L^d e_d(L)$ between $R^d e_d(R)$ and $(R+1)^d e_d(R)$ for every $R>0$. The limsup is finite by the upper bound at a fixed $R$, and the liminf is positive by choosing a cube of diameter less than one. Sending $R$ to infinity in the upper bound shows that the limsup is at most the supremum of $R^d e_d(R)$, proving (4).

For a bounded Jordan-measurable set $D\subset\mathbb R^d$ with volume $|D|>0$, the same construction gives

$$
s^{-d}\inf_{\lambda\in\mathcal P(D)}
\iint W(|u-v|/s)\,d\lambda(u)d\lambda(v)\ \longrightarrow\ c_d/|D|
\quad(s\downarrow0).
\tag{7}
$$

Since the boundary has zero volume, the grid of side $Rs$ has asymptotically $|D|/(Rs)^d$ cells meeting $D$, giving the lower estimate. For the upper estimate, place cubes of side $Rs$ in the grid cells of side $(R+1)s$ contained in the interior. The count is asymptotic to $|D|/((R+1)s)^d$. Let $s\downarrow0$ at fixed $R$, then let $R\to\infty$ and use (4).

### Passage to the sphere

Consider

$$
J_\theta(\mu)=\theta^{-d}\iint W(d_S(x,y)/\theta)\,d\mu(x)d\mu(y).
$$

For $0\le r<\theta$, the exact ratio between the causal kernel and the rescaled Euclidean kernel is

$$
\frac{k_{\cos\theta}(\cos r)}{\theta^2 W(r/\theta)}
=\frac{1+\cos r}{2}\,
\operatorname{sinc}\!\left(\frac{\theta+r}{2}\right)
\operatorname{sinc}\!\left(\frac{\theta-r}{2}\right)=1+O(\theta^2).
$$

Here $\operatorname{sinc}(v)=\sin(v)/v$ with value one at zero. Both kernels vanish for $r\ge\theta$, so the uniform factor $1+O(\theta^2)$ compares $\theta^{-(d+2)}I_{\cos\theta}$ with $J_\theta$.

Suppose $\mu_\theta$ converges weakly to $\mu$. Fix $0<\delta<1$ and choose a finite $\delta/2$-net. About each center take an open cap of radius between $\delta/2$ and $\delta$ with $\mu$-null boundary. Assign each point to the first cap containing it. The resulting cells $P_i$ have $\mu$-null boundaries, and their normal-coordinate images $D_i$ are bounded and Jordan measurable because their boundaries lie in finitely many cap boundaries. In each cap the distance is between $a_\delta|u-v|$ and $|u-v|$, with $a_\delta=\sin\delta/\delta$. Use the straight coordinate segment for the upper bound and the minimizing geodesic, which stays in the cap, for the lower bound. The area Jacobian is between $a_\delta^d$ and one. Cells of zero area lie in their boundaries and are $\mu$-null.

For the lower bound drop cross-cell interactions. Since $W$ is decreasing and $d_S\le|u-v|$, applying (7) with $s=\theta$ gives

$$
\liminf_{\theta\downarrow0}J_\theta(\mu_\theta)
\ge c_d\sum_{i:A_i>0}\frac{\mu(P_i)^2}{|D_i|}
\ge c_d a_\delta^d \sum_{i:A_i>0}\frac{\mu(P_i)^2}{A_i},
\qquad A_i=A_d(P_i).
$$

For a continuous function $f$ and sample points $p_i\in P_i$, the final sum without its prefactor is at least $2\sum_i f(p_i)\mu(P_i)-\sum_i f(p_i)^2A_i$. Let $\delta\downarrow0$ and take the supremum over $f$. If the supremum is finite, scaling $f$ bounds the linear functional $f\mapsto\int f\,d\mu$ in the $L^2$ norm, giving an $L^2$ density by representation. The supremum is then the squared norm of that density, as in (5).

For recovery with $d\mu=\rho\,dA_d$ and $\rho\in L^2$, take a finite union of closed cubes $D'_i$ inside each positive-area $D_i$, with $|D'_i|\ge(1-\delta)|D_i|$. Their images on the sphere are disjoint compact sets a positive distance apart. Put mass $\mu(P_i)$ in each using near-minimizers from (7) at $s=\theta/a_\delta$. Cross-cell interactions vanish for small $\theta$. The inequalities $d_S\ge a_\delta|u-v|$ and $A_i\le|D_i|$ give the limsup bound

$$
\frac{c_d}{a_\delta^d(1-\delta)}\sum_{i:A_i>0}\frac{\mu(P_i)^2}{A_i}
\le\frac{c_d}{a_\delta^d(1-\delta)}\int_{S^d}\rho^2\,dA_d .
$$

The recovery measures match the masses of $\mu$ on cells of diameter at most $2\delta$. A diagonal choice with $\delta\downarrow0$ gives weak convergence and the required limsup. At infinite limiting energy the constant sequence suffices. Weak compactness and uniqueness of the minimizer of (5) give convergence of the minimizers and their energies. On $S^2$, $2\tau^4\theta^4\to32$, giving the limit $32c_2/(4\pi)$ in (6).

### Microscopic limits

For the microscopic limit, take $d\ge2$. For any sequence of minimizers with $\theta\downarrow0$, choose base points $x_\theta$ and orthonormal frames. On the open hemisphere about $x_\theta$, push the measure forward by $\theta^{-1}\exp_{x_\theta}^{-1}$ and multiply its mass by $\theta^{-d}$ to obtain $\lambda_\theta$ on $\mathbb R^d$. The local estimates in [7, Proposition 7.1] bound both the mass and the atom count in each bounded region, so subsequences converge vaguely to a locally finite atomic measure $\lambda$. The rescaled kernel $\theta^{-2}k_{\cos\theta}(x\cdot y)$ converges uniformly to $W(|u-v|)$ on bounded coordinate sets. For bounded $u$, it is supported in a fixed bounded region of $v$. Passing to the limit in (2) using (5) gives

$$
\int W(|u-v|)\,d\lambda(v)\ge c_d/A_d(S^d),\qquad
\int W(|u-v|)\,d\lambda(v)=c_d/A_d(S^d)\quad (u\in\operatorname{supp}\lambda).
$$

To pass the equality to the limit, approximate each support point of $\lambda$ by support points of the rescaled minimizers. Vague convergence and the local mass bounds give convergence of the potentials at those points. The same kernel comparison applies to the self-energy of a weakly convergent sequence of finite measures in a fixed compact window, with spherical masses multiplied by $\theta^d$ and energies divided by $\theta^{2d+2}$.

The limit also minimizes against mass-preserving replacements in bounded regions. Let $B$ be a bounded closed ball with $\lambda(\partial B)=0$, and let $\eta$ be a positive measure there with $\eta(B)=\lambda(B)>0$. In the spherical minimizer replace the part corresponding to $\lambda_\theta|_B$ with the pushback of $\theta^d\lambda_\theta(B)\eta/\lambda(B)$. Pairs with both points outside $B$ cancel in the energy difference. All other contributing pairs lie in a fixed larger ball in rescaled coordinates, chosen with $\lambda$-null boundary. Divide by $\theta^{2d+2}$ and use weak convergence of the restrictions and uniform kernel convergence to get

$$
\iint W(|u-v|)\,d(\eta-\lambda|_B)(u)\,
d(\eta+\lambda|_B+2\lambda|_{B^c})(v)\ge0.
$$

If $\lambda(B)=0$, both replacements in $B$ are zero. Every compactly supported mass-preserving perturbation lies in some ball with $\lambda$-null boundary.

## 3. The sharp planar constant and triangular crystallization

Let $b=\sqrt3/2$ and let $\Lambda_\triangle=\mathbb Z(1,0)+\mathbb Z(1/2,b)$ be the unit triangular lattice. In this section $W(|x|)=(1-|x|^2)_+$ on $\mathbb R^2$.

**Theorem 5.** The planar coefficient in (4) is $c_2=b$. Consequently

$$
\lim_{\tau\to\infty}\min_{\mu\in\mathcal P(S^2)}2\tau^4 I_h(\mu)=\frac{4\sqrt3}{\pi}.
\tag{8}
$$

Among nonzero periodic positive measures of mean density $\rho$, the minimum $W$-energy per unit area is $b\rho^2$. The minimizers are the Euclidean isometric images of $b\rho\sum_{p\in\Lambda_\triangle}\delta_p$.

**Theorem 6.** Let $\mu_\theta$ be any minimizing measure on $S^2$ at range $\theta$. Choose the base point uniformly on the sphere and the oriented orthonormal tangent frame uniformly there. In these normal coordinates divide lengths by $\theta$ and masses by $\theta^2$, as in Section 2. As $\theta\downarrow0$, the resulting random measure converges in law in the vague topology to

$$
\frac{b}{4\pi}\sum_{p\in R(\Lambda_\triangle+u)}\delta_p,
\tag{9}
$$

where $R$ is a uniform rotation in $\mathrm{SO}(2)$ and $u$ is uniform in a fundamental cell of $\Lambda_\triangle$, independent of $R$.

### A sharp Fourier minorant for the soft kernel

OpenAI's planar circle-packing certificate gives a radial Schwartz function that is nonpositive outside the open unit disk and has nonnegative Fourier transform [8, Theorem 1.1 and §5.2]. Normalize it by $f(0)=1$. With the notation of the certificate and the Fourier convention of Section 2,

$$
f(x)=G_1(|x|^2)/G_1(0),\qquad
\widehat f(0)=b,\qquad
\widehat f(\xi)\ge0,\qquad
\{r^2:r\ge1,\ f(r,0)=0\}=\mathcal N.
\tag{10}
$$

Here $\mathcal N=(12\mathbb Z+\{0,1,3,4,7,9\})\cap(0,\infty)$.

For the soft cutoff we also need the profile inside the unit disk. The interval calculation in Appendix A proves $G_1''(s)>1$ on $[0,1]$. Since $G_1(0)>0$ and $G_1(1)=0$, the graph lies below its secant, $G_1(s)<(1-s)G_1(0)$ for $0<s<1$. Together with (10) this yields

$$
D(x):=W(|x|)-f(x)\ge0,\qquad
\{x:D(x)=0\}=\{0\}\cup\{x:|x|^2\in\mathcal N\}.
\tag{11}
$$

Periodize $f$ and $W$ on the square torus of side $R+1$ as in Section 2. The constant Fourier coefficient in (10) gives $e_2(R)\ge b/(R+1)^2$, hence $c_2\ge b$ by (4). The triangular lattice trial gives $c_2\le b$, which proves (8).

For a periodic measure, a cell of area $V$ carries mass $M=\rho V$. Write $J_W$ for the integral of the periodized kernel against the cell measure in both variables, so the energy per unit area is $J_W/V$. Periodizing $f$ on the same lattice gives $J_W\ge J_f\ge bM^2/V$. At equality the periodized $D$ has zero integral. Its summands are nonnegative, so continuity gives $D(p-q)=0$ for every pair in the lifted support. First variation on the torus at mass $M$ gives $U=W*\lambda\ge J_W/M=b\rho$ on the plane, with equality on the support of the lift $\lambda$.

More generally, suppose $\lambda$ is a locally finite positive measure with $D(p-q)=0$ on support pairs, $W*\lambda\ge w>0$ everywhere and $W*\lambda=w$ on its support. By (11) the support is unit separated, so $\lambda$ is atomic with mass $w$ at each atom. Translate a support point to the origin. If the unit contacts fail to span the plane, move the evaluation point a small distance $t$ perpendicular to them. The contacts stay inactive. All farther atoms also stay inactive, since the next allowed squared distance is at least three. The potential at the new point is $w(1-t^2)$, violating the lower bound. Thus there are two independent unit contacts.

Two independent unit contact vectors $a,c$ have squared difference strictly between zero and four, so (11) makes it either one or three. For any support point $x$, integer squared distances to the origin and the contacts give $2x\cdot a,2x\cdot c\in\mathbb Z$. For the coordinate calculation change the sign of $c$ if needed to arrange $a\cdot c=1/2$. With $j=2x\cdot a$ and $k=2x\cdot c$ one has $|x|^2=(j^2-jk+k^2)/3\in\mathbb Z$, so $j+k\equiv0\pmod 3$. Both coordinates in the basis $a,c$, namely $(2j-k)/3$ and $(2k-j)/3$, are integers. The support lies in the unit triangular lattice with basis $a,c$. A missing site would have zero potential because all occupied sites are at distance at least one. The support is therefore the full lattice. With $w=b\rho$ this classifies periodic equality, and the uniformly weighted lattice attains the bound.

We also need the radial slope at the first lattice shell. Poisson summation gives

$$
\sum_{v\in\Lambda_\triangle}f(sv)
=\frac{1}{bs^2}\sum_{\xi\in\Lambda_\triangle^*}\widehat f(\xi/s).
$$

Every nonzero triangular squared length $m^2+mn+n^2$ lies in $\mathcal N$ by reduction modulo $3$ and $4$. At $s=1$ the primal sum and the dual zero mode both equal one by (10), so all other dual terms vanish. Their first derivatives vanish by nonnegativity. The radial derivatives at primal shells beyond radius one vanish because $f\le0$ there and vanishes at the shells. Differentiating at $s=1$ leaves $6f_r(1)=-2$.

### Stationary minimizers with arbitrary weights

**Proposition 3.1.** Let $\lambda$ be a stationary random positive Radon measure on $\mathbb R^2$ of intensity $\rho\,dx$, where $\rho>0$. Write $Q=[0,1)^2$, and define its mean $W$-energy per area by $\mathcal E_W(\lambda)=\mathbb E\int_Q(W*\lambda)\,d\lambda$. Then

$$
\mathcal E_W(\lambda)\ \ge\ b\rho^2+\mathbb E\int_Q(D*\lambda)\,d\lambda .
$$

The minimizing laws describe triangular crystals of atom mass $b\rho$, with arbitrary orientation law and uniform phase conditional on orientation. The same minimum and equality cases hold for $W_p(r)=(1-r^2)_+^p$, $0<p\le1$, and for $W_0(r)=\mathbf 1_{\{r<1\}}$.

**Proof.** Write $J_K(\nu)=\iint K(u-v)\,d\nu(u)d\nu(v)$ for a planar kernel $K$. For the centered square $Q_R$ of side $R$, set $\lambda_R=\lambda|_{Q_R}$ and $\sigma_R=\rho\mathbf 1_{Q_R}\,dx$. Finite $\mathcal E_W$ gives finite second moments of the masses of bounded windows by covering them with squares of diameter less than one, where the pair energy controls squared mass. Expand the nonnegative energy of $\lambda_R-\sigma_R$ and use $\mathbb E\lambda_R=\sigma_R$ to get $\mathbb E J_f(\lambda_R)\ge J_f(\sigma_R)$. Stationarity and nonnegativity of $W$ give the first estimate below. Dominated convergence and (10) give the second.

$$
\mathbb E J_W(\lambda_R)\le R^2\mathcal E_W(\lambda),\qquad
J_f(\sigma_R)=\rho^2\int f(z)|Q_R\cap(Q_R-z)|\,dz
=b\rho^2R^2+o(R^2).
\tag{12}
$$

For the nonnegative $D$-energy restrict the first point to $Q_{R-2L}$ and the pair distance to at most $L$. By stationarity, $\mathbb E J_D(\lambda_R)$ is at least $(R-2L)^2\mathbb E\int_Q D_L*\lambda\,d\lambda$, where $D_L(z)=D(z)\mathbf 1_{\{|z|\le L\}}$. Combine this with $J_W=J_f+J_D$ and (12), then divide by $R^2$ and let $R\to\infty$ before $L$. At energy $b\rho^2$ the expected defect energy vanishes. By stationarity, nonnegativity and continuity, almost surely $D=0$ on every support pair.

To recover the potential condition, put $U=W*\lambda$. If $\mathbb P(U(0)<b\rho-\varepsilon)=a>0$, then $\eta=(\rho/a)\mathbf 1_{\{U<b\rho-\varepsilon\}}\,dx$ is jointly stationary with $\lambda$ and has intensity $\rho\,dx$. Their two averaged cross terms agree. In the coordinates $(x,y-x)$ the expected ordered-pair measure factors as Lebesgue measure in $x$ times a measure of displacement, by joint stationarity. Interchanging the variables reverses the displacement and preserves the radial kernel. The first variation of $\mathcal E_W$ along $(1-t)\lambda+t\eta$ is then $2(\mathbb E\int_Q U\,d\eta-b\rho^2)<0$, contradicting the lower bound.

Stationarity and continuity now give $U\ge b\rho$ everywhere almost surely, and $\mathbb E\int_Q(U-b\rho)d\lambda=0$ gives equality on the support. The contact argument yields the uniformly weighted triangular lattice with atom mass $b\rho$. Averaging translates over growing squares gives uniform phase conditional on the orientation. Unit separation gives equality for $W$, and both $W_p$ and $W_0$ dominate $W$ and agree with it on the crystal's pair distances. ∎

### Random microscopic views

Write $A=4\pi$ and $\rho=1/A$. Apply a Haar rotation of $S^2$ to a fixed north-pole frame to obtain the random observation point and frame. Denote the rescaled measure by $\lambda_\theta$. The local mass bounds in [7, Proposition 7.1] make these laws tight in the vague topology. For a continuous compactly supported test function $\phi$, rotation averaging gives

$$
\mathbb E\!\int\phi\,d\lambda_\theta
=\frac1A\int\phi(u)\frac{\sin(\theta|u|)}{\theta|u|}\,du,
$$

for sufficiently small $\theta$. The local mass bounds allow passage to the limit in expectation, so every limiting law has intensity $A^{-1}du$.

Right multiplication by rotations about the pole gives planar rotation invariance. For translations, let $N$ be the pole and $S_\theta$ the rotation carrying it to $\exp_N(\theta z)$ along their great circle. In ambient coordinates, $S_\theta^{-1}\exp_N(\theta u)=N+\theta(u-z)+O(\theta^2)$ uniformly on bounded sets of $u$. Right multiplication by $S_\theta$ translates the rescaled normal coordinates by $-z$ up to an error tending uniformly to zero on bounded sets. Haar invariance and the local mass bounds therefore give stationarity in the limit.

By Section 2 every deterministic microscopic cluster point has potential $b\rho$ on its support, since $c_2=b$. The views lie in a common compact set, so each subsequential limiting law is concentrated on such measures. Its stationary energy is $b\rho^2$. Proposition 3.1 gives the triangular lattice with uniform conditional phase. Isotropy makes the orientation uniform modulo $\pi/3$, giving the limit (9) for the whole family.

Vague convergence to a lattice of the form (9) also gives local convergence of the supports as closed sets. For a point $u$ in a unit equilateral triangle with circumcenter $c$ and vertices $v_j$, all three distances $|u-v_j|$ are at most one. Away from the vertices,
$\sum_{j=1}^3(1-|u-v_j|^2)=2-3|u-c|^2>1$.
Thus the lattice potential exceeds $b/A$ off the lattice. The rescaled potentials converge uniformly on compact sets by the kernel comparison and local mass bounds. By (2), any limit of rescaled support points lies on the lattice. Conversely, a lattice point is approached by support points because it has positive limiting mass.

## 4. Unavoidable defects on the sphere

The triangular law describes typical microscopic views. To detect a defect in a particular spherical mesh, we use the nonnegative kernel $D$ from (11). Write $w=b/(4\pi)$ and $D_0(r)=D(r,0)$. For a causal minimizer $\mu_\theta$ define

$$
\mathcal D_{\theta,L}(x)=\theta^{-4}
\iint_{B_{L\theta}(x)^2}D_0\bigl(d_S(y,z)/\theta\bigr)\,d\mu_\theta(y)d\mu_\theta(z).
\tag{13}
$$

Here $B_r(x)$ is the open spherical ball. The cap estimates in [7, Proposition 7.1] give an upper bound $K$ for the number of atoms in a $\theta$-cap and allow us to choose $\gamma\in(0,w/(2K))$ so that every open $\theta$-cap contains an atom of mass at least $\gamma\theta^2$. Take a maximal $\theta/4$-separated subset $X_\theta$ of these atoms. Triangulate its convex hull faces, choosing any triangulation of each polygonal face, and project radially to obtain a spherical Delaunay triangulation. Write $k(p)$ for the degree of $p$ and $Z_\theta=\{p\in X_\theta:k(p)\ne6\}$.

**Theorem 7.** Uniformly over the minimizers, choices of $X_\theta$, and face triangulations, for small $\theta$ one has

$$
\begin{aligned}
\sum_{p\in X_\theta}(6-k(p))&=12,
&\mathcal D_{\theta,4}(p)&\ge\eta\quad(p\in Z_\theta),\\
c\theta^{-2/3}&\le\# Z_\theta\le C\theta^{-4/3},
&\sup_{x\in S^2}d_S(x,Z_\theta)&\le C\theta^{1/6}.
\end{aligned}
\tag{14}
$$

The constants $c,C,\eta$ are positive. The same two count bounds hold for each sign, $k(p)<6$ and $k(p)>6$. In any sequence of minimizers one can choose base points at which all vague microscopic limits are noncrystalline. Given any sequence of points and frames, one can choose exact minimizers so that every vague microscopic limit there is noncrystalline. This includes a fixed point and frame.

### Charge detection in a bounded window

The covering radius of $X_\theta$ is at most $5\theta/4$. Its convex hull therefore contains the origin in its interior, with every point of $X_\theta$ an exposed vertex. Radial projection of the triangulated boundary gives a simplicial sphere. The vertices of a hull face are the sites nearest its outward unit normal and have angular distance at most $5\theta/4$ from it. Each edge thus has length at most $5\theta/2$, and separation bounds the degrees. Euler's formula together with $3F=2E$ gives the first identity in (14). Since $k(p)\ge3$, at least four vertices have positive charge.

Suppose $\mathcal D_{\theta,4}(p_\theta)\to0$ along a sequence of vertices $p_\theta\in X_\theta$. Take a vague microscopic limit $\lambda$ as in Section 2. The atom at the origin has mass at least $\gamma$. Test the discrepancy with nonnegative continuous cutoffs supported strictly inside the open Euclidean disk $B_4$. Uniform metric comparison in the scaled coordinates and continuity of $D$ give $D(u-v)=0$ on support pairs in $B_4$. The planar potential satisfies $W*\lambda\ge w$, with equality on the support.

Apply the contact argument following (11) inside $B_4$. The origin must have two independent unit contacts. Moving perpendicular to all contacts would lower the potential, since points outside $B_4$ lie out of interaction range. The two contacts place the support in $B_4$ on a centered unit triangular lattice. Every lattice site in $B_3$ has its unit interaction disk inside $B_4$. The potential bound forces the site to be occupied and the potential equality gives it mass $w$. A limit of selected vertices in $B_4$ belongs to $\operatorname{supp}\lambda$ because the scaled weights are at least $\gamma$. Each of the six unit neighbors of the origin is approached by atoms meeting the weight threshold. Arbitrarily small balls about the neighbor have limiting mass $w$, and at most $K$ atoms in their spherical preimages for small $\theta$. The maximal separated set has a selected vertex within $\theta/4$ of each such atom. Its limit must be that neighbor, by unit separation in $B_4$, and $\theta/4$-separation ensures uniqueness of the selected vertex near each neighbor.

For small $\theta$, the spherical diameter cap from $p_\theta$ to a vertex approaching a unit neighbor is empty of other selected vertices. In the limit the diameter disk contains only the two endpoints of the corresponding lattice edge, and separation keeps a third vertex from approaching either endpoint. The plane orthogonal to the spherical midpoint then exposes their segment as a hull edge. This gives six incident edges. If there were another, pass to limits of its second endpoint and the normal of a face containing it in the scaled chart at $p_\theta$. The endpoint limit is a nonzero lattice point $v$ within radius $5/2$. The normal limit $c_0$ is at least as close to zero as to each of the first six neighbors, and $|c_0-v|=|c_0|$ by the supporting-plane equality. Those six inequalities put $c_0$ in the regular hexagon of circumradius $1/\sqrt3$, so $|v|\le2/\sqrt3<\sqrt3$. Hence $v$ is one of the six unit neighbors already represented. The same supporting-plane equality excludes additional edges inserted as diagonals of polygonal faces.

Vanishing discrepancy therefore forces degree six eventually and convergence of all six scaled edge lengths to one. Compactness gives the positive threshold in (14), and a positive lower bound on $\mathcal D_{\theta,4}(p)$ whenever an incident edge departs from unit scaled length by a fixed amount. The terms in (13) are nonnegative, their number is bounded, and the scaled weights are bounded above. Some pair then has both masses at least $c'\theta^2$ and a scaled distance bounded away from the zero radii in (11).

At a charged vertex the positive discrepancy survives in every microscopic limit. Use a continuous cutoff equal to one on the radius-four disk and supported in the radius-five disk. Passing to the limit in the cutoff integral leaves discrepancy at least $\eta$. A rotation carries the charged vertex to the prescribed point, and the discrepancy is independent of the chosen frame.

### Averaged discrepancy at small range

For each fixed $L$ the quantity

$$
\mathcal R_\theta(L)=\theta^{-2}
\iint_{d_S(y,z)\le L\theta}D_0\bigl(d_S(y,z)/\theta\bigr)\,d\mu_\theta(y)d\mu_\theta(z)
\tag{15}
$$

is $O_L(\theta^{2/3})$. For an upper bound on $E_\theta=I_{\cos\theta}(\mu_\theta)$, use the spherical Voronoi cells of a maximal $\delta$-separated net. The net has $O(\delta^{-2})$ cells, each in a radius-$\delta$ cap. Only centers within $2\delta$ can share a side, so separation bounds the number of sides. The boundary has length $O(\delta)$ in the cell's normal chart. Covering the boundary arcs by $O(1+\delta/\theta)$ disks of radius $O(\theta)$ gives strip area $O(\delta\theta+\theta^2)$ at width $C\theta$. In each normal chart place a triangular grid of spacing $\theta/a_\delta$, with $a_\delta=\sin\delta/\delta$, and retain sites at coordinate distance greater than $2\theta$ from the boundary. Metric comparison gives separation $\theta$ inside each cell. A path from a retained site to another cell already spends at least $\theta$ reaching the boundary.

Each lattice tile has diameter $O(\theta)$, so the retained tiles cover the complement of a strip of width $C\theta$ in each chart. The chart areas sum to at least $A=4\pi$, giving at least $A(1-C\delta^2-C\theta/\delta)/(b\theta^2)$ retained sites for $\theta\ll\delta$. Divide $k_h(1)$ by their number to obtain the equal-weight trial energy. Taking $\delta=\theta^{1/3}$ and using $k_h(1)=\theta^2+O(\theta^4)$ gives $E_\theta/\theta^4\le w+C\theta^{2/3}$.

Now restrict a Haar microscopic view from Section 3 to the centered square $Q_T$ of side $T=\theta^{-2/3}$ and call the restricted measure $\nu$. Its mean is $\sigma= A^{-1}\operatorname{sinc}(\theta|u|)\mathbf 1_{Q_T}(u)\,du$. On this square, spherical distances divided by $\theta$ are at most the coordinate distances and at least $(1-O(\theta^2T^2))$ times them. Monotonicity of $W$, the multiplicative comparison from Section 2, and (2) give

$$
\mathbb E J_W(\nu)\le (1+C\theta^2)\frac{E_\theta}{\theta^4}\,\mathbb E\nu(Q_T),
\qquad
\mathbb E J_f(\nu)\ge J_f(\sigma)\ge \frac{b}{A^2}T^2-C(T+\theta^2T^4).
\tag{16}
$$

The covariance argument of Section 3 gives the lower estimate for $J_f$. On $Q_T$ the density of $\sigma$ differs from $1/A$ by $O(\theta^2 T^2)$. The finite absolute first moment of $f$ gives the boundary error $O(T)$ in the constant-density integral through $\big||Q_T\cap(Q_T-z)|-T^2\big|\le CT|z|$. Since $\mathbb E\nu(Q_T)\le T^2/A$, (16) gives $E_\theta/\theta^4\ge w-C\theta^{2/3}$ and $\mathbb E J_D(\nu)\le CT^2\theta^{2/3}$.

For a pair at spherical distance at most $L\theta$, the normal-coordinate area formula puts the first point in $Q_{T/2}$ with probability between $c\theta^2T^2$ and $C\theta^2T^2$. On this event the second lies in $Q_T$ for small $\theta$. The local Lipschitz bound for $D_0$ limits the coordinate-distance error to $O_L(\theta^2 T^2)$. The normalized pair mass $\theta^{-2}\iint_{d_S\le L\theta}d\mu_\theta^2$ is uniformly bounded by the cap mass estimates. Integrating over pairs and dividing by the probability lower bound gives $\mathcal R_\theta(L)\le C_L(T^{-2}\mathbb E J_D(\nu)+\theta^2T^2)=O_L(\theta^{2/3})$.

### Curvature forces a growing number of charges

Replace each face by a Euclidean equilateral triangle of side $\theta$ and keep the original edge identifications. The glued surface is oriented and flat away from charged vertices. Map the sphere to it by inverse radial projection followed on each chord triangle by the affine map to its equilateral counterpart. The integrated strain $\mathcal S_\theta$ is the integral of $|L^\top L-I|$ over the sphere, where $L$ is the differential in orthonormal frames and $|\cdot|$ is the Hilbert–Schmidt norm.

The supporting caps and separation give chord circumradii at most $5\theta/4$ and side lengths at least $c\theta$. By the sine rule the angles stay away from degeneracy. A supporting plane has distance $1-O(\theta^2)$ from the origin and its normal makes an angle $O(\theta)$ with the radial direction. Radial projection thus distorts singular values by $1+O(\theta^2)$. Compare the Gram matrix determined by the three squared side lengths with that of an equilateral triangle. Shape regularity and the chord-to-angle error $O(\theta^3)$ give the pointwise strain bound $C\sum_e|d_S(e)/\theta-1|+C\theta^2$ for the three edges of a triangle.

The radial derivative of $f$ at $r=1$ is $-1/3$ by the Poisson calculation in Section 3, so the one-sided slopes of $D_0$ are $-5/3$ and $1/3$ and $D_0(r)\ge c|r-1|$ near one. Each incident edge has both endpoints in the radius-four window at $p$ and both masses at least $\gamma\theta^2$. This bounds its length departure by $C\mathcal D_{\theta,4}(p)$ when its scaled length is close to one. Away from one, use the positive discrepancy threshold and bounded edge length to obtain the same estimate. Each face has area $O(\theta^2)$, the degrees are bounded, and the radius-$4\theta$ caps about $X_\theta$ have bounded overlap. Thus

$$
\mathcal S_\theta\le C\bigl(\theta^2+\mathcal R_\theta(8)\bigr)\le C\theta^{2/3},
\qquad
\theta^2\#Z_\theta\le C\mathcal R_\theta(8).
\tag{17}
$$

The count bound sums (13) over charged vertices, using bounded overlap and pair separation less than $8\theta$ inside each window.

A sufficiently small charge-free disk of radius $r$ costs at least $c r^4$ in strain. Its image in the equilateral surface is simply connected and flat because every degree-six vertex has angle $2\pi$. Continue Euclidean charts along paths to develop the image into the plane. Use centered stereographic coordinates, with metric $q(z)^2|dz|^2$ and $q(z)=(1+|z|^2/4)^{-1}$, and let $g$ be the triangle map followed by the development. Matching edge traces and bounded face derivatives give $g\in W^{1,\infty}$ on the coordinate disk of radius $a=2\tan(r/2)$. In two dimensions the area factor cancels the metric normalization, so its strain equals $a^2$ times

$$
e=\int_{B_1}|DG(y)^\top DG(y)-q(ay)^2 I|\,dy,\qquad G(y)=g(ay)/a .
$$

Here $e\ge c a^2$ for small $a$. For an orientation-preserving matrix with singular values $s_j\ge0$, $(s_j-q)^2\le |s_j^2-q^2|$. The geometric rigidity theorem on the unit disk thus gives a rotation $Q$ with $\|DG-Q\|_{L^2}^2\le C(e+a^4)$, using $q(ay)=1+O(a^2)$. Fix a smooth compactly supported function $\psi$ on $B_1$ of positive integral. The matrix $T=\operatorname{cof}D^2\psi$ is symmetric and divergence-free. Pairing
$DG^\top DG-I=2\operatorname{sym}(Q^\top DG-I)+(DG-Q)^\top(DG-Q)$
against $T$ eliminates the symmetric gradient. In the curvature term, $q(ay)^2-1=-a^2|y|^2/2+O(a^4)$, so integration by parts pairs $(q(ay)^2-1)I$ with $T$ to give $-2a^2\int\psi+O(a^4)$. The two matrix fields differ by $e$ in $L^1$, hence $c a^2\le C(e+a^4)$ [9, Theorem 3.1].

A single disk bounds the largest charge-free radius by $C\mathcal S_\theta^{1/4}$. To bound the count from below, set $N_\theta=\#Z_\theta$ and take $r=\alpha(N_\theta+1)^{-1/2}$ with a sufficiently small fixed $\alpha>0$. A maximal packing of radius-$r$ disks has at least $c r^{-2}$ disks by area comparison. At most $N_\theta$ contain any charged vertex, so at least a fixed fraction are charge-free. Summing the lower bound on these disks gives $\mathcal S_\theta\ge c (N_\theta+1)^{-1}$. Together with (17), this proves the count and covering estimates in (14). Bounded degrees and total charge twelve make the two sign counts comparable as $N_\theta$ grows. The disk estimate also gives $\mathcal R_\theta(8)\ge c\theta$ on combining $\mathcal R_\theta(8)\ge c\theta^2N_\theta$ with $\mathcal R_\theta(8)+O(\theta^2)\ge c(N_\theta+1)^{-1}$.

For any fixed $L$ and $\varepsilon>0$, the surface area of $\{x:\mathcal D_{\theta,L}(x)\ge\varepsilon\}$ is $O_{L,\varepsilon}(\theta^{2/3})$. A pair can enter such a window only at separation at most $2L\theta$, and the admissible centers have area at most $C_L\theta^2$. Fubini bounds the integral of (13) by $C_L\mathcal R_\theta(2L)$ and gives the superlevel estimate. At the threshold $\eta$ in (14), the radius-five superlevel set contains the disjoint radius-$\theta/16$ caps about charged vertices. Its area is at least $c\theta^2\#Z_\theta$ and therefore at least $c'\theta$ by Theorem 3, proved in Section 11.

## 5. Closed surfaces and a family of soft repulsions

For $0<p\le1$, the comparison $W_p\ge W_1$ and the unit triangular trial give the same planar coefficient $b$ for every $W_p$. On the surface, the cell estimate fixes the leading energy and Proposition 3.1 identifies the microscopic law.

**Theorem 8.** For every $p>0$, the functionals (1) $\Gamma$-converge in the weak topology of probabilities on $M$ to $c_2(p)\int_M \rho^2\,dA_g$ on measures $d\mu=\rho\,dA_g$ with $\rho\in L^2$, and to $+\infty$ otherwise. All minimizers converge weakly to $dA_g/A$. For $0<p\le1$, microscopic views at a uniform point and frame converge in law to the isometry-invariant unit triangular crystal of atom mass $w_M=b/A$. For each such minimizer,

$$
\left|F_{\theta,p}^M(\mu)-\frac bA\right|\le C\theta^{2/3},\qquad
\mathcal R_{\theta}^M(L):=\theta^{-2}\iint_{d_g(x,y)\le L\theta}
D_0(d_g(x,y)/\theta)\,d\mu(x)d\mu(y)\le C_L\theta^{2/3},
\tag{18}
$$

for each fixed $L$, with $D_0=W_1-f$ in the radial convention of Section 4.

**Proof.** The cell argument (4), (7) holds with $W_p$ for every $p>0$. On fixed small normal balls distances and areas differ from their Euclidean values by factors $1+O(\delta^2)$ uniformly in the center, where $\delta$ is the radius. Use the first-cap partition from Section 2, with boundaries of zero limit measure and Jordan coordinate images. Monotonicity compares each cell's energy with Euclidean energies at scales $\theta/(1+C\delta^2)$ and $\theta/(1-C\delta^2)$. The cell lower bound and recovery by finite unions of inner cubes give (5) with coefficient $c_2(p)$ and measure $dA_g$, taking the partition mesh to zero after $\theta$. This yields convergence of minima and weak equidistribution. For the microscopic limit and (18), fix $0<p\le1$.

For minimizers, the uniform-area trial gives the upper bound $I_{\theta,p}^M(\mu)\le C\theta^2$. Partition $M$ into $O(\theta^{-2})$ small cells with diameters at most $\theta/2$. On each cell the kernel is bounded below by a positive constant, so retaining within-cell interactions and applying Cauchy–Schwarz gives $I_{\theta,p}^M(\mu)\ge c\theta^2$. Since $W_p$ is continuous and positive at zero, the potential condition (2) applies. It gives $\mu(B_\theta(x))\ge c\theta^2$ at every $x$. Evaluating the potential at a support point of each nonempty small cap and covering $B_{L\theta}(x)$ gives $\mu(B_{L\theta}(x))\le C_L\theta^2$. These mass bounds give vague compactness in the rescaled charts. Every limit satisfies $W_p*\lambda\ge w_M$, with equality on its support.

Draw $x$ by normalized area and its frame by fiber Haar measure. To compute the intensity, fix a point of $\mu$ and integrate over the frames, which make its direction uniform. Normal polar volume about that point gives intensity density $A^{-1}(1+O(\theta^2|u|^2))$ on the normal window. By Liouville invariance, following a geodesic in a fixed frame direction for time $\theta|z|$ and parallel-transporting the frame preserves the sampling law. For a nonorientable surface, apply this on its oriented double cover. In rescaled coordinates this operation converges locally to translation by $-z$. The limiting laws are stationary and isotropic with intensity $A^{-1}du$. The potential equality gives their stationary $W_p$-energy $w_M/A=b/A^2$. Proposition 3.1 identifies the law, and isotropy makes its orientation uniform.

To bound the normalized minimum from above, subdivide a smooth triangulation into $O(\delta^{-2})$ cells of diameter and perimeter $O(\delta)$. The normal-coordinate trial of Section 4, with spacing $\theta(1+C\delta^2)$ and inner boundary strips, gives at least $A(1-C\delta^2-C\theta/\delta)/(b\theta^2)$ sites separated by $\theta$. Give them equal weights and take $\delta=\theta^{1/3}$. For the lower bound on the minimum and the discrepancy estimate, use the Haar square $Q_T$ of side $T=\theta^{-2/3}$. On this window, with $r_g=d_g(x,y)/\theta$ and $r_e=|u-v|$, one has

$$
W_1(r_e)\le W_p(r_g)+C\theta^2T^2\mathbf 1_{\{r_g\le2\}} .
$$

This follows from $W_1\le W_p$ and the Lipschitz bound for $W_1$ under the relative distance error $O(\theta^2T^2)$. The cap mass bound limits the extra term in the expected energy to $C\theta^2T^4$. The mean intensity density differs from $1/A$ by $O(\theta^2T^2)$ on this square, so the covariance lower bound for $f$ is unchanged from (16). We obtain the lower bound for the minimum and $\mathbb E J_D(\nu)\le C T^2\theta^{2/3}$, where $\nu$ is the restriction of the view to $Q_T$. A close pair has probability comparable to $\theta^2T^2$ of its first point lying in $Q_{T/2}$, in which case both lie in $Q_T$. Using the Lipschitz bound for $D_0$ on bounded radii, as after (16), gives the discrepancy bound (18). ∎

## 6. Curvature and sign-resolved defect screening

Throughout this section the soft kernel has exponent $0<p\le1$.

To transfer the mesh construction to (1), use the mass in small balls to select sites. Fix a small $a>0$ and call $x\in\operatorname{supp}\mu$ eligible if $\mu(B_{a\theta}(x))\ge\gamma\theta^2$ for a sufficiently small fixed $\gamma>0$. Cover a $\theta$-cap by boundedly many radius-$a\theta/4$ caps and use Section 5's mass bounds. This supplies an eligible point within $(1+a)\theta$ of any point. Choose a maximal $\theta/4$-separated set of eligible points. At each $x_i$, exponentiate the mean normal coordinate of $\mu|_{B_{a\theta}(x_i)}$ to obtain its representative $y_i$. Perturb these vertices by at most $\theta^3$ to local general position. The resulting mesh sites have separation $c\theta$, covering radius $3\theta/2$, and a cluster of mass at least $\gamma\theta^2$ within $2a\theta$ of each site for small $\theta$. On the causal sphere one may use the actual heavy atoms from Section 4 instead.

For small $\theta$ the intrinsic Delaunay triangles of the perturbed sites form a geodesically embedded triangulation of $M$. Local general position excludes triples on a short geodesic segment and quadruples on a small geodesic circle. These exceptional sets have measure zero in the product of vertex charts by smooth parametrization by segment or circle data. Each empty disk defining a face has radius at most the covering radius. Taking normal coordinates at its center puts the vertices of each face on a Euclidean circle of radius at most $3\theta/2$, with mutual separations $c\theta$. The Euclidean comparison triangles with the same three geodesic side lengths also have angles bounded away from zero, by the $1+O(\theta^2)$ normal-coordinate distance comparison. Barycentric maps from these comparison triangles into $M$ agree along edges and have metric error $O(\theta^2)$ by the estimate for shape-regular Karcher simplices. The images are the regions bounded by the corresponding geodesic edges. Identifying each comparison triangle affinely with an equilateral triangle of side $\theta$ gives a piecewise smooth map and a pullback metric uniformly comparable to $g$ [10, Theorem 1] [11, Theorem 2.8] [12, Theorem 2].

Write $k(v)$ for the degree of a mesh vertex. Its coordination charge is $6-k(v)$ and its angle defect in the equilateral metric is $(\pi/3)(6-k(v))$. Let $Z_\theta=\{v:k(v)\ne6\}$ and $N_\theta=\#Z_\theta$. The angle defects sum to $2\pi\chi(M)$, and separation bounds the degrees. Let $h_\theta$ be the pullback of the equilateral metric and define the integrated strain by

$$
\mathcal S_\theta^M=\int_M |h_\theta-g|_g\,dA_g.
\tag{19}
$$

We have $\mathcal S_\theta^M\le C\theta^{2/3}$, and the number of vertices of nonzero charge is $O(\theta^{-4/3})$.

Define $\mathcal D_{\theta,L}^M$ by (13) using $d_g$ and the surface balls. Suppose $\mathcal D_{\theta,7}^M(v)\to0$ along mesh sites and take a vague microscopic limit centered at $v$. The cluster mass gives a support point within $2a$ of the origin. The local argument after (11) places the limit support in $B_7$ on a triangular lattice. Its sites in $B_6$ are occupied with weight $w_M$. In $B_5$, the three vertices of a unit triangle give a strict lower potential bound above $w_M$ off the lattice, by $W_p\ge W_1$. Uniform local potential convergence therefore puts any limit of original support points in $B_5$ on the lattice. The cluster diameter is at most $2a$ in the scaled coordinates, so any centroid site there converges to the same lattice point as its cluster. Conversely each lattice point in $B_4$ supplies an eligible raw center nearby from its positive limiting mass, and hence a selected representative by maximality, unique by separation. The empty diameter-disk argument and the six-neighbor Voronoi bound used in Section 4 now give degree six and asymptotically unit incident edges at the root. The geodesic disks converge to Euclidean disks in the scaled coordinates. A nonzero charge, or an incident edge whose scaled length differs from one by a fixed amount, therefore forces $\mathcal D_{\theta,7}^M(v)\ge\eta>0$. Summing these windows with bounded overlap and using (18) gives the upper count.

For an edge near unit scaled length, take its two clusters and their normalized probability measures. In common normal coordinates of size $O(\theta)$, the means of these two probabilities differ from the coordinates of the centroid sites by $O(\theta^3)$. This follows by Taylor expansion of the normal coordinate transition, whose second derivative is $O(\theta)$ there by the Christoffel transformation formula. Squared distances in these coordinates have errors $O(\theta^4)$. The squared distance of the two means is the mean squared distance between the clusters minus the two within-cluster variances. Take $a$ small. For the scaled between-cluster distances use $D_0(r)\ge c|r-1|$ near one. For the within-cluster variances use $D_0(r)\ge c r^2$ near zero. The latter follows from the strict lower bound on $G_1''$ in Appendix A and the chord comparison. Since both clusters have scaled mass bounded below, the absolute departure of the scaled edge length is at most $C(\mathcal D_{\theta,7}^M(v)+\theta^2)$. For an edge away from unit scaled length the same inequality follows from the positive discrepancy and bounded edge length. Compare Gram matrices and sum with bounded overlap, as in (17), to obtain the strain bound from (18).

### Local curvature in conformal coordinates

Write $\kappa_\theta=(\pi/3)\sum_v (6-k(v))\delta_v$ for the signed curvature of the mesh. In an oriented isothermal disk put $g=q^2|dz|^2$, let $H$ be the matrix of $h_\theta$, and set $e=\int |H-q^2 I|\,dz$. The estimates also apply after rescaling a small isothermal disk to the unit disk. The matrices and $q$ have fixed positive upper and lower bounds. The Beltrami coefficient $\mu_B$ of $H$, extended by zero, satisfies $\|\mu_B\|_\infty\le k<1$ and $\|\mu_B\|_s^s\le C_s e$ for $1\le s<\infty$. Let $\Phi=z+v$ be its principal planar solution. The Beltrami equation gives $v=\mathcal C t$, $t=\mu_B+\mu_B\mathcal B t$, where $\mathcal C$ and $\mathcal B$ are the Cauchy and Beurling transforms. Choose $s>2$ close to $2$ so that $k\|\mathcal B\|_s<1$. Inverting the equation in $L^2$ and $L^s$ gives

$$
\|Dv\|_2\le C\sqrt e,\qquad \|Dv\|_s^s\le Ce,\qquad \|t\|_1\le Ce.
$$

The last inequality uses $\|\mu_B\mathcal B t\|_1\le\|\mu_B\|_2\|\mathcal B t\|_2$. On bounded disks convolution with the locally integrable Cauchy kernel gives $\|v\|_1\le Ce$ and $\|v\|_2\le C\sqrt e$. Splitting the Cauchy integral at distance $\sqrt e$ and using the $L^1$ and $L^s$ bounds for $t$ also gives $\|v\|_\infty\le C\sqrt e$ [13].

In the $\Phi$ coordinate, the metric has conformal factor $e^{2u}$ with $u\circ\Phi=(\log\sqrt{\det H}-\log J_\Phi)/2$. The equilateral metric is Euclidean in developed charts away from vertices. At a vertex of angle $2\pi\alpha$, its conformal radial coordinate has metric proportional to $|\zeta|^{2\alpha-2}|d\zeta|^2$. The logarithm contributes $2\pi(1-\alpha)\delta_0$. The transitions to the $\Phi$ chart are conformal, so $-\Delta u$ consists precisely of these angle defects.

For a test function $\psi$ supported strictly inside the disk and $e$ sufficiently small, one has the quantitative distributional comparison

$$
\left|\langle \Phi_\#\kappa_\theta-K_g\,dA_g,\psi\rangle\right|
\le Ce\|D^2\psi\|_\infty.
\tag{20}
$$

Here the curvature measure on the right uses the original $z$ coordinate, and the pushforward is local to the coordinate disk. Write $\Psi=\Phi^{-1}=\mathrm{id}+v_*$ and $J=J_\Phi=1+\operatorname{div}v+\det Dv$. The modulus of the inverse Beltrami coefficient at $\Phi(z)$ equals $|\mu_B(z)|$. Its $L^1$ norm is $O(e)$, since integrating $|\mu_B|J$ gives $O(e)$ by the $L^1$ bound on $\mu_B$, Cauchy–Schwarz for the term linear in $Dv$, and $\|Dv\|_2^2=O(e)$ for the quadratic term. This coefficient has bounded support and the same $L^\infty$ bound $k<1$. Applying the $L^2$ and $L^1$ estimates for the principal solution to the inverse gives $\|\overline\partial v_*\|_1=O(e)$ and $\|v_*\|_1=O(e)$ on bounded disks.

Put $\ell=\log q$ and $a=\log\sqrt{\det H}$. On the support of an interior test, $2u=a\circ\Psi+\log J_\Psi$. The function $a-2\ell$ is bounded with $L^1$ norm $O(e)$ and $L^2$ norm $O(\sqrt e)$. Its $L^1$ norm after composition with $\Psi$ remains $O(e)$ by changing variables and using the same bounds for the linear and quadratic terms of $J$. Also $\|\ell\circ\Psi-\ell\|_1\le C\|v_*\|_1$. For the logarithm, the two-dimensional identity $J\,\operatorname{tr}((D\Phi)^{-1})=\operatorname{tr}D\Phi$ gives

$$
J\bigl(\log J_\Psi-\operatorname{div}v_*\bigr)\circ\Phi
=-J\log J-\operatorname{tr}D\Phi+2J.
$$

The right side is $O(|Dv|^2+|Dv|^s)$ by expanding $J\log J$ about $J=1$ when $Dv$ is small and using polynomial domination otherwise. Changing variables proves $\|2(u-\ell)-\operatorname{div}v_*\|_1\le Ce$ on the interior. To test with $-\Delta\psi$, use the distributional identity $\Delta v_*=4\partial(\overline\partial v_*)$, with $\partial$ the complex derivative. The pairing of $\operatorname{div}v_*$ with $\Delta\psi$ is therefore bounded by $C\|\overline\partial v_*\|_1\|D^2\psi\|_\infty$. The curvature identities for $u$ and $\ell$ now give (20).

### Local counts and opposite-sign matching

**Theorem 9.** Use a mesh of a causal minimizer from Section 4 or the cluster mesh of a minimizer of (1) with $0<p\le1$. In any fixed open set containing a point of nonzero Gaussian curvature, at least $c\,\theta^{-2/3}$ vertices have each sign for sufficiently small $\theta$, with $c$ depending on the open set. As $\theta\downarrow0$, the signed angle-defect measure converges locally in distributions to smooth curvature in the conformal coordinates of (20). For sufficiently small $\theta$, every charged vertex has an opposite sign within distance $C\theta$. For any $\varepsilon>0$, for sufficiently small $\theta$ there is a matching of at least a $1-\varepsilon$ fraction of the units of the more numerous sign to distinct opposite units within distance $C_\varepsilon\theta$. If $K_g$ is nonzero somewhere, a matching up to the fixed excess $6|\chi(M)|$ can also be chosen with mean distance $O(\theta^{1/3})$.

Consider a small geodesic disk of radius $r$ centered in a patch with $|K_g|\ge \kappa_0>0$. Normalize its centered isothermal coordinate and remove the harmonic jets of $\log q$ of orders one and two by a holomorphic change. This gives $q(z)^2=1-K_g(0)|z|^2/2+O(|z|^3)$. The Taylor normalization follows from $\Delta\log q=-K_g q^2$ and the linear and quadratic terms in the logarithm of the derivative of a holomorphic map fixing the origin. Coordinate disks with radii comparable to $r$ fit inside the geodesic disk. Apply (20) on a coordinate disk rescaled to unit size, so $e$ is comparable to $r^{-2}$ times the physical strain in that disk. If either sign is absent, use a nonnegative smooth cutoff equal to one in an inner disk. The absolute curvature pairing there is bounded by $C(r^2+e)$. When $e$ and $r$ are small, quantization in units of $\pi/3$ forces the still smaller disk in the original coordinates to be charge-free, since $\Phi$ moves points by at most $C\sqrt e$. On that disk the flat developing map and the cofactor test of Section 4 give strain at least $c r^4$, now with the leading curvature term $-2K_g(0)\, r^2\int\psi$ up to fixed scale factors and higher-order errors. If $e$ is bounded below by a positive constant, the same strain lower bound holds directly. Thus a disk missing a prescribed sign costs at least $c r^4$ of strain.

Now pack disks in a fixed smaller patch and apply the argument of Section 4 to one sign at a time. The strain bound $\mathcal S_\theta^M=O(\theta^{2/3})$ gives the lower counts. The strain in a single disk gives the distance bound, while (20) on fixed charts gives distributional convergence. The diverging total variation on a nonflat surface rules out weak-* convergence as finite signed measures.

A sharper local strain bound will bring opposite signs within interaction range. Use exact minimality in a normal-coordinate square $P$ of side $s$, with $L_0\theta\le s\le s_0$, and put $m=\mu(P)$. Write $e_\theta$ for the original minimum energy divided by the diagonal kernel value and by $\theta^2$, so $e_\theta$ is uniformly comparable to one. A triangular trial inside $P$ with a margin of order $\theta$ has $N\ge s^2(1-Cs^2-C\theta/s)/(b\theta^2)$ sites at mutual distances at least $\theta$, by the packing argument above. It has no exterior interactions. Replacing the mass in $P$ by equal weights at these sites, and adding the original cross term to the Euler–Lagrange equality integrated over $P$, gives

$$
m\ge e_\theta\theta^2N \ge \frac{e_\theta s^2}{b}(1-Cs^2-C\theta/s).
$$

This holds for a closed square as well, since the competitors have a positive margin.

The potential identity and the coordinate comparison bound the rescaled $W_1$-energy of the restriction by $(e_\theta+Cs^2+C\theta^2)m$. The $C\theta^2$ term accounts for the causal normalization. Periodize the scaled kernel $f$ on the square of side $s+\theta$. Every nonzero image of a pair in $P$ has scaled length at least one, so its $f$ contribution is nonpositive. The original $f$-energy is therefore at least the periodized energy, which is bounded below by $b m^2/(s+\theta)^2$. Subtract this lower bound from the $W_1$ estimate and use the bounds for $m$. Returning to intrinsic distances costs $Cs^2m$ for the bounded-range discrepancy, as in (18). For fixed $L$, the rescaled integral of $D_0$ over pairs in $P$ at distance at most $L\theta$ is thus at most $C_L(s^4+s\theta)$.

Choose a square of side comparable to $r$ containing all the bounded-radius windows of the mesh vertices of faces that meet $B_r(x)$, for $r\ge L_0\theta$. The pointwise strain bound by departures of edge lengths, bounded overlap, and the square estimate give

$$
\int_{B_r(x)} |h_\theta-g|_g\,dA_g\le C(r^4+r\theta).
\tag{21}
$$

The local count satisfies $\#(Z_\theta\cap B_r(x))\le C\theta^{-2}(r^4+r\theta)$ by summing the positive window discrepancies in this square. In particular, at fixed rescaled radius $R\ge L_0$, the bound for the count in $B_{R\theta}$ is $C(R+\theta^2 R^4)$.

If $x$ is charged and no opposite sign occurs in $B_r(x)$, use (20) in the scaled disk with the same nonnegative cutoff as above. The center charge contributes at least $\pi/3$ in absolute value. The bound on the pairing is $C(r^2+\theta/r)$ by (21) and the curvature bound. For $r=L\theta$ with a sufficiently large fixed $L$, and then sufficiently small $\theta$, the bound is strictly less than $\pi/3$. This proves the claimed proximity. The same argument proves exact neutrality for an isolated cluster in $B_{r/5}(x)$ if $L\theta\le r\le r_0$ and the annulus up to $r$ contains no charges. Use a cutoff equal to one on the conformally moved inner ball and supported strictly inside the moved outer ball. The signed pairing is the net charge of that cluster, and the error and background curvature are below one quantum.

For a matching by charge units, take $L\theta\le r\le r_0$ and cover $M$ by a bounded-overlap smooth partition of unity $\{\chi_j\}$ with supports of diameter $O(r)$ strictly inside larger coordinate disks of radius comparable to $r$. In their rescaled coordinates the cutoffs have uniformly bounded $C^3$ norms. By (21), the local coordinate changes move the supports by at most $C\epsilon_r r$, where $\epsilon_r=(r^2+\theta/r)^{1/2}$, and each curvature comparison (20) has error at most $C\epsilon_r^2$. Take $L$ large and $r_0$ small so the changes stay inside the larger disks.

Choose any subset $\mathcal A$ of positive unit charges, including any multiplicities at one site. Retain the indices of the partition functions whose supports meet these sites. Let $G_{\mathcal A}$ be the sum of the retained cutoffs evaluated at the corresponding moved points, in their local coordinates. It is nonnegative, at least $1-C\epsilon_r$ on the sites of $\mathcal A$, at most $1+C\epsilon_r$ everywhere and supported in the $Cr$-neighborhood of those sites. These assertions follow by comparing with the unshifted partition using the displacement bound and bounded overlap. The sum of the local errors in (20) and of the smooth curvature pairings is at most $C\epsilon_r^2|\mathcal A|$, since each site meets only a bounded number of partition functions. Let $\mathcal B$ be the collection of negative units within $Cr$ of $\mathcal A$. Applying the estimate to $G_{\mathcal A}$ gives

$$
(1-C\epsilon_r)|\mathcal A|-(1+C\epsilon_r)|\mathcal B|
\le C\epsilon_r^2|\mathcal A|.
\tag{22}
$$

Equation (22) also holds with signs interchanged. Hall's theorem [14], applied with deficiency, matches a fraction at least $1-C\epsilon_r$ of the more numerous sign within distance $Cr$. Choose $r=L_\varepsilon\theta$ for the fixed-length bound. To obtain the mean bound, put $r=\theta^{1/3}$ and match as many remaining units as possible at distance at most $\operatorname{diam}(M)$.

In particular a curved torus has zero total charge and divergent counts of both signs in every curved patch. On the flat torus $\mathbb R^2/\Lambda_\triangle$ at $\theta=1/n$ with $n\ge3$, the grid $(n^{-1}\Lambda_\triangle)/\Lambda_\triangle$ with equal weights is an exact minimizer by periodization of $f$, attains $F_{\theta,p}^M=1$, and has a degree-six triangulation.

## 7. The positive energy excess and the largest sign-free regions

**Theorem 10.** Set $m_\theta=E_\theta/\theta^4$ for the causal sphere and $m_\theta=\min F_{\theta,p}^M$ for (1) with $0<p\le1$. Write $\Delta_\theta=m_\theta-b/A$. If $K_g$ is nonzero somewhere, then for sufficiently small $\theta$,

$$
\Delta_\theta\ge c\theta,\qquad
\frac{c}{\Delta_\theta}\le \#Z_\theta\le C\,\frac{\Delta_\theta}{\theta^2}.
\tag{23}
$$

The count bounds apply to each sign with adjusted constants. On compact patches of nonvanishing curvature the distance to each sign is at most $C\theta^{1/3}$. The same Fourier comparison converts the annular discrepancy into the energy and packing bounds in the proof of Theorem 1.

### Transferring the Fourier certificate to the surface

The folded measure representation and its Fourier transform express $f(r,0)$ as a superposition of complex Gaussians $\int e^{-a r^2}\,d\sigma(a)$ [8, eqs. (2.12)–(2.14), (2.19), (2.22)–(2.23)]. The measure $\sigma$ is finite because the folded measures are finite and the multiplier is bounded. Its support is compact in $\{\Re a>0\}$ by the rates in Appendix A. With $\mathcal L=-\Delta_g$ on $M$, define the operator with kernel $\theta^{-2}K_\theta(x,y)$ by

$$
\mathcal A_\theta=\int\frac{\pi}{a}\exp\bigl(-\theta^2\mathcal L/(4a)\bigr)\,d\sigma(a).
\tag{24}
$$

The complex Gaussian transform gives multiplier $\widehat f(\theta\sqrt{\lambda}/(2\pi),0)$ at eigenvalue $\lambda$. The multipliers are nonnegative, with value $b$ on the constant mode. The rapidly convergent spectral expansion defines a nonnegative quadratic form on finite signed measures.

For every fixed $N$ the kernel satisfies

$$
|K_\theta(x,y)-f(d_g(x,y)/\theta,0)|
\le C_N\theta^2(1+d_g(x,y)/\theta)^{-N}.
\tag{25}
$$

Use the heat parametrix on a closed sector strictly inside the right half-plane containing the times in (24). Take the usual transport coefficients $u_j$ near the diagonal, with $u_0=1+O(d_g^2)$, and form the cutoff sum

$$
H_z^{(J)}(x,y)=\frac{\chi(d_g(x,y))e^{-d_g(x,y)^2/(4z)}}{4\pi z}
\sum_{j=0}^J z^j u_j(x,y).
$$

The cutoff vanishes before the injectivity radius and is one near the diagonal. The transport equations cancel successively in $(\partial_z+\mathcal L_x)H_z^{(J)}$, leaving an $H^2_x$ residual at most $C_J|z|^{J-2}$, uniformly in $y$. The uncut residual has factor $|z|^{J-1}e^{-c d_g^2/|z|}$, each spatial derivative costs at most $C|z|^{-1/2}$ in supremum norm, and the cutoff terms are exponentially small. The parametrix has the delta initial value along each ray by the complex Gaussian integral. Duhamel's formula along that ray and spectral contraction on $H^2$ bound the error by $C_J|z|^{J-1}$ there, hence in the supremum norm by Sobolev embedding. The usual transport construction and this remainder bound are uniform in the chosen sector. At $z=\theta^2/(4a)$ the prefactor in (24) cancels the heat prefactor after multiplication by $\theta^2$. The errors from $u_0-1$ and the higher coefficients are bounded by $C\theta^2$ times a rapidly decaying function of $d_g/\theta$, and the residual bound can be made to have any power of $\theta$ by choosing $J$ large. This proves (25) [15, Chapter 2].

**Spectral estimate for trial measures.** For any probability $\mu$ let $\mathcal E_\theta(\mu)$ denote $F_{\theta,p}^{M}(\mu)$ with $0\le p\le1$, using the hard kernel $W_0$ when $p=0$. On the causal sphere use $I_{\cos\theta}(\mu)/\theta^4$. Let $(\lambda_j,\phi_j)$ be the eigenpairs of $\mathcal L$ in a real orthonormal basis of $L^2(dA_g)$, with $\lambda_0=0$ and $\phi_0=A^{-1/2}$. Then

$$
(1+C\theta^2)\mathcal E_\theta(\mu)-\frac bA
\ \ge\
\theta^{-2}\iint D_0(d_g(x,y)/\theta)\,d\mu(x)d\mu(y)
+\sum_{j\ge1}\widehat f\!\left(\frac{\theta\sqrt{\lambda_j}}{2\pi},0\right)
  \left|\int\phi_j\,d\mu\right|^2 .
\tag{26}
$$

Bound the integrated error in (25) by partitioning $M$ with a separated net into cells of diameter at most $\theta/2$. The kernel is bounded below on each cell, so the masses $m_i$ satisfy $\sum_i m_i^2\le C\theta^2\mathcal E_\theta(\mu)$. At most $C(1+R)^2$ cells are within $R\theta$ of a given cell for $R\ge1$. Summing $2m_i m_j\le m_i^2+m_j^2$ gives a pair mass bound $C(1+R)^2\theta^2\mathcal E_\theta(\mu)$ up to distance $R\theta$. Using dyadic annuli in (25), the error after dividing by $\theta^2$ is at most $C\theta^2\mathcal E_\theta(\mu)$. Now use the spectral expansion of the operator in (24) and $W_p\ge W_1=f+D_0$. For the causal sphere use the multiplicative $1+O(\theta^2)$ comparison from Section 2.

For exact minimizers $\mathcal E_\theta(\mu)=m_\theta$ is uniformly bounded. Dropping the spectral sum and restricting the nonnegative discrepancy in (26) gives, for all $L$ with a constant independent of the truncation radius,

$$
\Delta_\theta\ge \mathcal R_\theta^M(L)-C\theta^2,
\tag{27}
$$

where the causal case uses $\mathcal R_\theta(L)$ from (15). The estimate also holds at $L=\infty$ by monotone convergence. The proofs of (17) and the strain bound following (19) give $\theta^2\#Z_\theta\le C\mathcal R_\theta^M(L)$ and $\mathcal S_\theta^M\le C(\mathcal R_\theta^M(L)+\theta^2)$ for a fixed sufficiently large $L$. Packing charge-free disks in a patch of nonvanishing curvature gives $\mathcal S_\theta^M\ge c/(\#Z_\theta+1)$. Together these bounds give $\mathcal R_\theta^M(L)\ge c\theta$ and then (23). Bounded degrees and fixed total charge make the positive and negative counts comparable.

### Local comparison at a mesoscopic scale

To prove the strengthened covering bound, let $P$ be a normal-coordinate square of side $s\asymp r$, with $r\ge L_0\theta^{1/3}$ and $r$ small. Set $A_P=\operatorname{area}(P)$ and $m=\mu(P)$. A spectral comparison of $\mu|_P$ with $(m/A_P)\mathbf 1_P\,dA_g$ gives

$$
\theta^{-2}\iint_{P^2}f(d_g(x,y)/\theta,0)\,d\mu(x)d\mu(y)
\ge \frac{b m^2}{A_P}-C r\theta .
\tag{28}
$$

To verify it, expand the nonnegative $K_\theta$-energy of the difference from the reference measure. The full area integral of the kernel is $b\theta^2$. The integral over the exterior, as a function of a point in $P$, is bounded in absolute value by $C_N\theta^2(1+d_g(x,P^c)/\theta)^{-N}$ using (25) and the decay of $f$. For either $\mu|_P$ or area, the mass of a width-$t$ inner boundary strip is at most $C(r(t+\theta)+(t+\theta)^2)$ by a cap cover and the cap mass bound. The ratio $m/A_P$ is bounded, so integration and division by $\theta^2$ give error $O(r\theta)$. Replacing $K_\theta$ by $f(d_g/\theta)$ costs $O(\theta^2m)$, which is absorbed.

Subdivide $P$ into coordinate squares of side comparable to $\delta=\theta^{1/3}$, recenter normal coordinates in each small cell, and use the trimmed triangular trial separately in those coordinates. The normal distortion is $O(\delta^2)$ and total boundary strip area is $O(r^2\theta/\delta)$. Thus at least $A_P(1-C\theta^{2/3})/(b\theta^2)$ trial sites fit in $P$, with vanishing exterior interactions. The local replacement argument for (21) gives $m\ge e_\theta A_P(1-C\theta^{2/3})/b$. Subtract (28) from the within-square $W_1$ bound $(e_\theta+C\theta^2)m$ in intrinsic distances. The rescaled discrepancy in $P$ is at most $C(r^2\theta^{2/3}+r\theta)$. By the same bounded-overlap strain estimate as in (21) this upper bounds the strain on $B_r(x)$, up to a constant. In a patch with $|K_g|$ bounded below, a disk missing either sign has strain at least $cr^4$. Compare this cost with the upper bound at $r\ge L_0\theta^{1/3}$ to get $r\le C\theta^{1/3}$.

Write $S_\theta(U)=\int_U|h_\theta-g|_g\,dA_g$ for the strain on a region $U$. Then $S_\theta(M)\le CF_\theta$ by (27).

### Transport of signed charge in the physical metric

**Proposition 7.1.** Suppose $K_g$ is nonzero somewhere. For any partial matching of positive to negative charge units, write $U$ for the total number of unmatched units of both signs and $T$ for the sum of the matched geodesic distances. Then

$$
1\le C\bigl(F_\theta(U+1)+T\sqrt{U+1}\bigr).
$$

Any matching leaving a bounded number of units unmatched must have total distance bounded below. If its individual distances are at most $L\theta$ for fixed $L$, then $N_\theta\ge c_L/\theta$.

**Proof.** Fix an interior disk of the isothermal chart in (20). The pointwise bound $|\mu_B|\le C|H-q^2I|$ and (21) control the distortion down to interaction scale. For an inner center $x$, fixed small $R$ and $L_0\theta\le r<R$, dyadic annuli give

$$
\int_{r<|z-x|<R}\frac{|\mu_B(z)|}{|z-x|^2}\,dz
\le C\sum_{2^j r\le R}
\left((2^j r)^2+\frac{\theta}{2^j r}\right)\le C .
$$

Transport the radial logarithmic test to the image annulus under $\Phi$. The singular-value ratio of $D\Phi$ bounds the transformed Dirichlet integrand at $z$ by $(1+C|\mu_B(z)|)$ times the original one. The integral estimate therefore bounds the image capacity above by $2\pi/\ell+C/\ell^2$, with $\ell=\log(R/r)$. Write $m_r=\min_{|z-x|=r}|\Phi(z)-\Phi(x)|$ and bound the image outer radius above by a fixed $M_0$ using $\|\Phi-\mathrm{id}\|_\infty\le C\sqrt e$. Monotonicity against the round condenser of radii $m_r,M_0$ bounds the same capacity below by $2\pi/\log(M_0/m_r)$. For small $r$ these bounds give $\log(M_0/m_r)\ge\ell-C$, hence $m_r\le Cr$. Global quasisymmetry of $\Phi$ bounds the maximum of $|\Phi(z)-\Phi(x)|$ on the inner circle by a constant times its minimum. Monotonicity of the image disks gives $\operatorname{diam}\Phi(B_r(x))\le C\max(r,\theta)$ also for $r<L_0\theta$. For distinct mesh sites, separation at least $c\theta$ absorbs the $\theta$ term [16, §2].

Choose an interior disk of nonvanishing curvature in the chart and put $r=c_0/\sqrt{U+1}$. For small $c_0$, pack at least $2(U+1)$ disjoint closed balls of radius $r$ in this disk and discard those meeting the image of an unmatched site. In each remaining ball take a nonnegative smooth bump equal to one on the concentric half-ball and supported strictly inside. Their sum $\psi$ has derivative bounds $\|D^j\psi\|_\infty\le C_jr^{-j}$ for $j=1,2$. The fixed sign of curvature gives $|\int K_g\psi\,dA_g|\ge c>0$.

The discrete pairing against $\Phi_\#\kappa_\theta$ receives contributions only from matched pairs. For nearby sites, the image distance bound makes the contribution at most $C d_g(p,q)/r$. The same estimate holds for contributing pairs with an endpoint outside the chart, because the support of the test has a fixed margin to the chart boundary. Equation (20) gives $c\le C(e/r^2+T/r)$. Using $e\le CF_\theta$ proves the claim.

When $U$ stays bounded the inequality gives $T\ge c>0$. A matching at lengths at most $L\theta$ has $T\le C L\theta N_\theta$, proving the count bound. ∎

### Consequences for best packing

**Corollary 7.2.** Let $P_M(\theta)$ be the largest cardinality of a geodesically $\theta$-separated subset of a fixed smooth connected closed surface. If its Gaussian curvature is nonzero somewhere, then for sufficiently small $\theta$,

$$
\frac{A}{b\theta^2}-C\theta^{-4/3}
\ \le\ P_M(\theta)\ \le\
\frac{A}{b\theta^2}-c\theta^{-1}.
\tag{29}
$$

Consequently, for sufficiently large $N$,

$$
cN^{-1}\le \sqrt{\frac{A}{bN}}-d_N(M)\le C N^{-5/6}.
$$

**Proof.** Theorem 10 and the trial inequality $m_\theta\le1/(\theta^2P_M(\theta))$ give the upper count by expanding the reciprocal. The normal-chart construction in Theorem 8 gives the lower count. Substituting $N\le P_M(d_N)$ in the upper bound gives the lower estimate for the separation deficit. For the upper estimate, take $\theta=\sqrt{A/(bN)}-C' N^{-5/6}$ with $C'$ large enough that the lower count gives $P_M(\theta)\ge N$. ∎

The spherical constructions of Habicht and van der Waerden and of van der Waerden provide the classical background for this estimate [17, 18]. Böröczky gives the $O(N^{-5/6})$ upper estimate for the spherical deficit [3, eq. (4)]. Corollary 9.2 supplies an explicit coefficient, and Theorem 1 strengthens the lower estimate for the deficit.

### Quantitative local crystal stability at a prescribed observer

**Proposition 7.3.** Take an exact minimizer of (1) with fixed $0<p\le1$, or a causal minimizer with exponent $p=1$ in the estimates. At any prescribed point and frame, let $\lambda_\theta$ be the rescaled measure and $S_\theta^{\rm obs}$ its support. Write $m_\theta$ for the normalized minimum from Theorem 10 and fix $L\ge1$. There are $R>L$, $\epsilon_0>0$ and $C_L<\infty$ such that if

$$
\epsilon=\mathcal D_{\theta,R}^M(x)+\theta^2\le\epsilon_0,
$$

then some unit triangular lattice $\Lambda$ satisfies

$$
\max\left\{\sup_{u\in S_\theta^{\rm obs}\cap B_L}d(u,\Lambda),
\sup_{v\in\Lambda\cap B_L}d(v,S_\theta^{\rm obs})\right\}\le C_L\epsilon.
$$

With the same lattice, the bounded Lipschitz distance tested by functions supported in $B_L$ satisfies

$$
d_{{\rm BL},L}\left(\lambda_\theta,m_\theta\sum_{v\in\Lambda}\delta_v\right)
\le C_L\epsilon^p .
$$

The same statements hold for deterministic planar limits with $\theta^2$ omitted, $m_\theta=b/A$ and the planar window integral of $D$ as discrepancy. The support bound applies to all support points, including points carrying arbitrarily small mass.

**Proof.** Fix a small absolute $\eta>0$. Small discrepancy in $B_R$ places the support of a slightly smaller disk in clusters within $\eta$ of unit triangular sites and bounds the interior cluster masses above and below. To prove this by compactness, pass to a zero-discrepancy limit in $B_R$. The potential lower bound supplies a support point within one of the origin. Its unit contacts and the integrality argument put all support in $B_R$ on one lattice. Every lattice site more than one from the window boundary is occupied since a missing site there would have potential zero. Each such site has weight $b/A$. In the still smaller disk the lattice potential is strictly greater than $b/A$ away from its sites by the three-vertex comparison in Section 3 and $W_p\ge W_1$. Uniform potential convergence and equality on the supports therefore exclude even support points with vanishing mass away from these clusters. Taking $R$ sufficiently larger than $L$ supplies all the interior margins below.

For each relevant cluster $C_i$ let $c_i$ be its coordinate centroid and $v_i$ its variance under its normalized mass. Since $D_0(r)\ge cr^2$ near zero, $v_i\le C\epsilon$. For adjacent lattice clusters, the inequality $D_0(r)\ge c|r-1|$ near one and normal metric comparison bound the mean departure from unit squared pair distance by $C_L\epsilon$. The identity for two independent cluster samples then gives $||c_i-c_j|^2-1|\le C_L\epsilon$, subtracting the two variances. Fit the first elementary triangle of centroids to one equilateral triangle by a rigid motion. Propagate this fit across finitely many adjacent elementary triangles covering the desired disk. In each step the third centroid is determined within $O(\epsilon)$ by its two distances from the already fitted vertices, because the two distance gradients are uniformly independent at the unit triangle. The coarse $\eta$-localization fixes which side of the edge it lies on. This gives fitted sites $q_i$ of one lattice $\Lambda$ with $|c_i-q_i|\le C_L\epsilon$ on an enlarged interior disk.

To estimate displacement of the full clusters, take $y\in C_i$ and use the centroids of two neighbors in independent unit directions. Uniform invertibility of their two squared-distance coordinates near $q_i$ bounds $|y-q_i|$ by $C_L\epsilon$ plus a constant times the sum of the departures $||y-c_j|^2-1|$ in those directions. For a normalized sample $z$ in the neighboring cluster,

$$
\big||y-c_j|^2-1\big|
\le \mathbb E_z\big||y-z|^2-1\big|+v_j .
$$

Integrating in $y$ and using the near-unit lower bound of $D_0$ again proves $\int_{C_i}|y-q_i|\,d\lambda_\theta(y)\le C_L\epsilon$.

Average the potential equality on $C_i$. The within-cluster kernel differs from its diagonal value by at most a constant times squared distance, giving an error $O(\epsilon)$. Cross terms occur only for neighboring clusters. For them $W_p\le C D_0^p$ on the range of distances below one near the first shell, so their mean contribution is $O(\epsilon^p)$ by Jensen's inequality and the discrepancy bound. The causal kernel differs from $W_1$ by a uniform $O(\theta^2)$ in the rescaled coordinate kernel, and the soft kernel is exactly $W_p$ in intrinsic distance. Thus each interior cluster mass differs from $m_\theta$ by $O(\epsilon^p)$. The weighted first moments then give the bounded Lipschitz estimate. The same moments, Hölder continuity of $W_p$ and distance comparison control the difference of the two potentials uniformly in $B_L$ by $O(\epsilon^p)$. In this estimate $\int_{C_i}|y-q_i|^p\,d\lambda_\theta(y)\le C_L\epsilon^p$ and only local clusters contribute.

For a crystal point $q$ and $u$ close to it, one unit neighbor of $q$ has direction whose scalar product with $u-q$ is at least $\sqrt3|u-q|/2$. Its contribution is at least $c|u-q|^p$ times the site weight, while the decrease of the contribution from $q$ itself is at most $C|u-q|^2$ times that weight. Hence the crystal potential exceeds its site value $m_\theta$ by at least $c\,d(u,\Lambda)^p$ near its sites. At every actual support point the potential equals $m_\theta$. Comparing the two potentials gives the linear bound $d(u,\Lambda)\le C_L\epsilon$ for all support points in the observation disk. Every fitted site there has a nonempty cluster whose first displacement moment is $O(\epsilon)$ and whose mass is bounded below, giving the other direction. The proof for planar limits is identical with exact Euclidean distances. ∎

## 8. Equilateral developments and annular replacement

Views centered at the charged vertices from Section 4 have noncrystalline limits. The discrepancy in a large window grows at most as fast as its perimeter. An annular replacement by a triangular lattice gives a lower bound on that discrepancy, which becomes the finite-range annular estimate used in Theorem 1.

**Theorem 11.** Let $\lambda$ be a microscopic limit of causal minimizers on $S^2$ at arbitrary viewpoints. Uniformly over these limits and the location of a square $Q_R$ of side $R$, as $R\to\infty$,

$$
\lambda(Q_R)=\frac{R^2}{4\pi}+O(R),\qquad
J_D(\lambda|_{Q_R})=O(R).
\tag{30}
$$

If $\lambda$ is periodic under a rank-two lattice, it is a triangular crystal with atom mass $w$. Every noncrystalline $\lambda$ has infinite total-variation difference from any such crystal.

Section 2 gives minimality under compact mass-preserving replacements and the potential bound $W*\lambda\ge w$, with equality on the support. Write $M=\lambda(Q_R)$ and $C_\times=\iint_{Q_R\times Q_R^c} W(|u-v|)\,d\lambda(u)d\lambda(v)$. The potential equality reads $J_W(\lambda|_{Q_R})+C_\times=wM$. Replace the mass in the closed square by $N$ equal masses on the unit triangular lattice in the concentric square of side $R-2$. The count is $N=R^2/b+O(R)$, and the margin separates the replacement from exterior interactions. This is a compact replacement inside a larger ball, including any boundary mass. The comparison gives $wM+C_\times\le M^2/N$. For $R>2$, $M>0$ by the lower bound on the potential at the square center, so $M\ge wN$.

For the other bound, periodize $f$ on a square of side $R+1$. All nonzero shifts of differences from $Q_R$ have radius at least one, so the periodization lies below $f$ on these differences. The Fourier coefficients are nonnegative, so the constant term alone gives $J_f(\lambda|_{Q_R})\ge bM^2/(R+1)^2$. Since $J_W(\lambda|_{Q_R})\le wM$ and $D\ge0$, we have

$$
M\le \frac{w}{b}(R+1)^2,\qquad
0\le J_D(\lambda|_{Q_R})\le wM-\frac{bM^2}{(R+1)^2}.
$$

Combining these estimates with $M\ge wN$ gives (30). For fixed $L$ and $\varepsilon>0$, the set of centers $x\in Q_R$ with $J_D(\lambda|_{B_L(x)})\ge\varepsilon$ has area $O_{L,\varepsilon}(R)$. A given pair permits a set of centers of area at most $\pi L^2$, and every contributing pair lies in a square of side $R+2L$. If $\lambda$ is periodic, a window with positive discrepancy would give order $R^2$ disjoint copies under a sufficiently sparse period sublattice. Equation (30) then forces $D=0$ on all support pairs, and Section 3 identifies the crystal.

Fix a triangular crystal $\nu=w\sum_{p\in\Lambda}\delta_p$ of arbitrary orientation and phase. Suppose $\sigma=\lambda-\nu$ has finite total variation and put $m=\sigma(\mathbb R^2)$. Poisson summation gives $f*\nu\equiv w$. The periodization of $f$ equals one at a lattice point by (10). Its constant coefficient is also one because $\widehat f(0)=b=\operatorname{covol}(\Lambda)$, and nonnegativity forces every other coefficient to vanish. For $K=W,f,D$ define the relative energy

$$
\Delta_K=J_K(\sigma)+2\int (K*\nu)\,d\sigma .
$$

These integrals converge absolutely. The defect integral on $\nu\times\nu$ vanishes. Rapid decay outside the unit disk makes $D*\nu$ bounded and the mixed integral on $\nu\times|\sigma|$ finite. Expanding $\lambda=\nu+\sigma$ gives $\Delta_D=J_D(\lambda)\ge0$, and positive definiteness gives $\Delta_f=2wm+J_f(\sigma)\ge2wm$.

To bound $\Delta_W$ from above, restore $\nu$ inside $Q_R$ by removing $\sigma_R=\sigma|_{Q_R}$. Spread its mass $m_R=\sigma_R(Q_R)$ evenly over $n$ lattice sites at distance greater than one from the square. Finite variation means all but finitely many sites carry at least $w/2$ in $\lambda$, so large $n$ allows either sign of $m_R$. The compensating sites are mutually at distance at least one and have original potential $w$. Compact minimality and the absence of cross interactions with the square give

$$
0\le J_W(\sigma_R)-2\int (W*\lambda)\,d\sigma_R+2wm_R+\frac{m_R^2}{n}.
$$

Send $n\to\infty$ and then $R\to\infty$. Boundedness of the potential and finite variation give $\Delta_W\le 2wm$. The identity $\Delta_W=\Delta_f+\Delta_D$ now forces $J_D(\lambda)=0$. Continuity of $D$ and the potential conditions give a triangular crystal by Section 3.

For a noncrystalline limit, radius-six windows with positive discrepancy occur arbitrarily far from the origin. If $J_D(\lambda|_{B_6(x)})=0$ for all sufficiently exterior centers, each such window centered at a support point contains a triangular patch. The local contact and arithmetic argument forces the support there onto one lattice, with its sites within radius five occupied at mass $w$. Exterior support points within distance three have the same lattice, since one center and its two generating unit neighbors belong to the other window. The lower potential bound gives an atom within distance one of every point. Following paths in the exterior at unit steps and choosing these nearby atoms joins all sufficiently exterior atoms by chains with gaps at most three. All such atoms then lie on one lattice. The lower potential bound and unit separation force every sufficiently exterior site to be occupied with mass $w$. This gives a finite-variation difference from the corresponding crystal, a contradiction.

### Far-field orientation and the cost of a Burgers period

**Proposition 8.1.** For a deterministic planar limit of the spherical causal model, use the heavy-atom Delaunay mesh below at unit interaction radius. Its triangle orientation field has variation at most $CR$ in every square of side $R\ge1$. Dilations have subsequences converging strongly in $L^1_{\mathrm{loc}}$ to a field in $BV_{\mathrm{loc}}(\mathbb R^2;S^1)$. When the mesh has finitely many charged vertices, their total charge is zero and the field has a unique mean orientation at infinity. The exterior equilateral development then has a translation period $B$ in a unit triangular lattice, its Burgers vector. If $B\ne0$, then

$$
c|B|R\ \le\ J_D(\lambda|_{Q_R})\ \le\ CR,
$$

for all sufficiently large squares centered at the origin.

**Proof.** The uniform local atom count and $W*\lambda\ge w$ give a constant $\gamma>0$ such that every unit disk contains an atom of mass at least $\gamma$. Fix $\gamma<w/(2K)$, where $K$ is the bound on unit-disk counts. Take a maximal $1/4$-separated subset of these atoms. It is $5/4$-dense. Empty circumdisks and separation bound the edges and angles of its Euclidean Delaunay mesh, under any triangulation of polygonal faces. The radius-four test from Section 4 again forces incident edges to approach length one when the discrepancy vanishes. In a sequence of translated planar limits, local mass and count bounds give a further vague limit with the same potential conditions and a root of mass at least $\gamma$. This is the compactness needed for that test. For edges close to unit length the linear behavior of $D_0$ controls their length departures by the discrepancy, because both selected endpoints are heavy. For edges away from unit length the positive window bound gives the same estimate. Bounded overlap yields

$$
\sum_{e:\,e\cap Q_R\ne\varnothing}\big||e|-1\big|
\le C J_D(\lambda|_{Q_{R+C}}).
$$

Identify the plane with $\mathbb C$. On each open triangle let $z$ be the sixth power of the unit direction of one of its edges. The value is independent of the direction chosen along the edge. If two triangles share an edge, the cosine law bounds their phase difference by $C\sum_e||e|-1|$ over their edges. For triangles close to equilateral this follows by comparing each phase with the direction of the common edge. Away from this regime the absolute phase difference is bounded by two and some length departure is bounded below. Sum each jump times its bounded edge length and use (30) to obtain the variation bound. The same estimate bounds the effect of choosing a different edge in each triangle by $O(R^{-1})$ in the $L^1$ norm of $z(R\,\cdot)$ on fixed compact sets. Compactness in $BV$ gives the subsequences. Strong convergence preserves unit modulus.

Replace the faces by unit equilateral triangles. The edge-length estimate bounds the strain of the piecewise affine map by $CR$ on $Q_R$. Suppose the charged vertices form a finite set. On rescaling a radius-$R$ disk to unit size, its strain is $O(R^{-1})$. Apply (20) with $q=1$ and a smooth cutoff equal to one near the origin. For large $R$ this cutoff is one on the conformal images of the full set. Its total charge is $O(R^{-1})$, hence zero by quantization. On the exterior the equilateral metric is flat. Continuing its Euclidean coordinates along paths gives isometries preserving the unit triangular lattice. The rotational part of the holonomy is the sum of the core's angle defects modulo $2\pi$, hence zero. The remaining translation $B$ is a lattice vector, equal to the integral of the single-valued developing differential $F$ around the core.

Cover a large annulus $\{R<|x|<4R\}$ by a fixed number of overlapping simply connected Lipschitz sectors of size $R$, and apply geometric rigidity to the local developing maps. Each derivative is $F$. The strain bounds $\operatorname{dist}^2(F,\mathrm{SO}(2))\le C|F^\top F-I|$, and the overlaps of area comparable to $R^2$ give a common rotation $Q_R$ with $\int |F-Q_R|^2\le CR$ on the annulus. Adjacent dyadic annuli give $|Q_{2R}-Q_R|\le CR^{-1/2}$ by their overlap. The rotations converge along dyadic scales. The overlap comparison identifies the limit at intervening scales as well. All developed triangles have the same sixth-power phase, hence $z$ converges in mean on large annuli to the phase associated with the limiting rotation.

To estimate the cost of the period, rescale to $U=\{1<|y|<2\}$, where $\Omega(y)=F(Ry)$ has period $\beta=B/R$. Subtract $\beta\otimes\eta$ with $\eta=\nabla\arg(y)/(2\pi)$, the smooth closed form of period one, and integrate the resulting form. This gives $\Omega=Du+\beta\otimes\eta$ for a single-valued $u$. With $e=\int_U|\Omega^\top\Omega-I|$, geometric rigidity on $U$ applied to $u$ gives a rotation $Q$ with $\|\Omega-Q\|_2^2\le C(e+|\beta|^2)$. Take a smooth function $\psi=\chi(|y|)a\cdot y$, where $\chi=1$ near the inner boundary, $\chi=0$ near the outer boundary, and $|a|=1$. The tensor $T=\operatorname{cof}D^2\psi$ is symmetric, divergence-free and supported away from the boundary. The term $\operatorname{sym}(Q^\top Du-I)$ pairs to zero with $T$. On cutting along the positive ray, integration by parts gives $\int_U T\eta=\pm \mathrm{J} a$, with $\mathrm{J}$ the rotation by $\pi/2$. The flux along the cut is the rotated difference of the endpoint gradients of $\psi$, since $\eta$ has period one. Choose $a$ so that the flux has absolute pairing $|\beta|$ with $Q^\top\beta$. Expand the strain as

$$
\Omega^\top\Omega-I
=2\operatorname{sym}(Q^\top\Omega-I)+(\Omega-Q)^\top(\Omega-Q).
$$

Testing against $T$ gives $|\beta|\le C(e+|\beta|^2)$. For large $R$, absorb the quadratic term to obtain physical strain at least $cR|B|$ on the annulus. The edge-length estimate bounds this strain by $C J_D$ on a slightly larger square. Rescale the square by a fixed factor and use (30) for the upper bound. ∎

### Discrepancy in large annuli

**Proposition 8.2.** Let $\lambda$ be a deterministic planar limit of the spherical causal model. If $J_D(\lambda|_{Q_{R_0}})\ge\eta>0$ for a fixed centered square, then

$$
J_D(\lambda|_{\{R/2<\|x\|_\infty<5R\}})\ \ge\ c_\eta>0,
$$

for every sufficiently large $R$, uniformly over the stated limits. Consequently every noncrystalline limit has $J_D(\lambda|_{Q_R})\ge c_\lambda\log R-C_\lambda$. Equation (14) makes the constants uniform for limits centered at charged vertices.

**Proof.** Write $\epsilon$ for the discrepancy on the stated annulus and take it below a fixed threshold. On the smaller annulus $A_R=\{R<\|x\|_\infty<4R\}$, the fixed-window test and edge-length bound of Proposition 8.1 exclude charges and give strain at most $C\epsilon$. The margin between annuli contains the test windows. To compute the rotational holonomy, apply (20) with $q=1$ on a radius-$10R$ disk scaled to unit size. Equations (30) and the strain estimate of Proposition 8.1 give $O(R^{-1})$ normalized strain. The conformal coordinate moves points by $O(R^{-1/2})$ in scaled units. A cutoff equal to one for $\|x\|_\infty\le 1.8R$ and zero for $\|x\|_\infty\ge2.2R$ therefore records the entire signed charge inside the annulus, since its transition region is charge-free. Equation (20) and charge quantization give zero net charge for large $R$, so the linear holonomy is trivial.

The developing differential $F$ is now single-valued on $A_R$. Geometric rigidity on overlapping sectors gives a rotation $Q$ with $\int_{A_R}|F-Q|^2\le C\epsilon$, as in Proposition 8.1. The remaining period $B$ is a unit triangular lattice vector and equals the integral of $(F-Q)\tau$ along any square circuit, where $\tau$ is its oriented tangent. Average over an interval of radii of length $R$ and use Cauchy–Schwarz to get $|B|\le C\|F-Q\|_2\le C\sqrt\epsilon$. At a sufficiently small threshold, $B=0$ and the development is a single-valued orientation-preserving local homeomorphism $G$ on $A_R$. The mesh shape bounds control its derivative.

Set $u=Q^\top G-\mathrm{id}$. The metric identity of Proposition 8.1 gives $\|\operatorname{sym}Du\|_1\le C\epsilon$. The displacement Korn–Poincaré inequality in bounded deformation, rescaled to $A_R$, gives a skew matrix $H$ and a constant vector $d$ with $\int_{A_R}|u-Hx-d|\le CR\epsilon$ [19] [20, Theorem A.1]. The $L^2$ Poincaré inequality gives $\|u-\overline u\|_2\le CR\sqrt\epsilon$. Comparing the two affine approximations modulo constants gives $R^3|H|\le C(R\epsilon+R^2\sqrt\epsilon)$. Replacing $I+H$ by $\exp H$ therefore costs at most $CR\epsilon$ in integrated displacement. We obtain a rigid motion $L_R$ with

$$
\int_{A_R}|G-L_R|\le CR\epsilon .
$$

On each interior belt of $A_R$, the displacement satisfies $\sup|G-L_R|=o(R)$ for bounded $\epsilon$. By the local Lipschitz bound, a displacement of order $R$ would persist on a ball of comparable radius and exceed the integral bound.

Pull the target lattice of $G$ back by $L_R$ and assign mass $w$ per site to obtain the crystal $\nu_R$. On a belt containing $\{2R\le\|x\|_\infty\le3R\}$ with fixed proportional margins, match the vertices $p$ to sites $y_p=L_R^{-1}G(p)$. Every crystal site in the belt is matched once, allowing a slightly larger belt for the preimage. Use square circuits of radii $1.5R$ and $3.5R$. The uniform displacement bound makes their image winding numbers agree with those for $L_R$, so their difference is one at the target site. Each preimage contributes positive local degree. Its unique preimage is a vertex because the elementary target triangles contain no other lattice points. On a uniformly shape-regular physical triangle an affine function's value at a vertex is bounded by a constant times its $L^1$ norm there. Summing on incident triangles gives $\sum_p|p-y_p|\le CR\epsilon$ on the belt, with vertices counted once.

For sufficiently small $\epsilon$, all support atoms in the belt lie in disjoint clusters of radius less than $1/16$ about the mesh vertices. In a fixed-size interior window the zero-discrepancy limit is a triangular patch. The potential is strict off its sites and the separated selection converges to one representative per site. Compactness makes these facts uniform along the belt. Write $C_p$ for the cluster about $p$ and $m_p=\lambda(C_p)$. The Euler–Lagrange equality at $p$ gives

$$
|m_p-w|\le
\int_{C_p}|x-p|^2\,d\lambda(x)+\int_{C_p^c}W(|x-p|)\,d\lambda(x).
$$

Discrepancy with one endpoint at $p$ bounds the first integral by $D_0(r)\ge cr^2$ near zero and the heavy mass at $p$. It bounds the second by $W\le CD_0$ on $[1/8,1]$, the range of interacting distances to other clusters. Thus $\sum_p |m_p-w|\le C\epsilon$ and the sum of the weighted squared displacements from the cluster centers is at most $C\epsilon$. By Cauchy–Schwarz and the uniform mass bound on the belt,

$$
\sum_p\int_{C_p}|x-y_p|\,d\lambda(x)\le CR(\epsilon+\sqrt\epsilon).
$$

Choose a square $P=\{\|x\|_\infty\le s\}$ with $s\in[2R,3R]$, and write $\sigma_{\rm in}=(\lambda-\nu_R)|_P$, $\sigma_{\rm out}=(\lambda-\nu_R)|_{P^c}$. By the local mass bound, $V_s=W*\sigma_{\rm in}$ is bounded and Lipschitz uniformly in $s$. Its exterior support lies in the unit strip. Pair each cluster with its lattice site to estimate $\int V_s\,d\sigma_{\rm out}$. When both atom and site are outside, their evaluations differ by at most $C|x-y_p|$ and contribute only if one lies in the strip, on a set of $s$ of length at most two. When they straddle the boundary, the contribution per unit mass is bounded and the possible $s$ range over an interval of length at most $|x-y_p|$. The error from changing cluster masses to $w$ is at most $C\sum_p|m_p-w|$. The $o(R)$ displacement bound and the matches on both sides of the strip place every contributing pair in the belt. Averaging over $s$ gives a square with absolute cross term at most $C(\epsilon+\sqrt\epsilon)$.

Restore $\nu_R$ in $P$ by removing $\sigma_{\rm in}$ from $\lambda$. Spread the removed mass over arbitrarily many heavy sites with mutual separation at least one, all far from $P$. Their original potential is $w$, and sufficiently small equal increments of either sign are admissible. Their self-energy tends to zero and there is no cross interaction with $P$. Compact minimality gives

$$
J_W(\sigma_{\rm in})+2\int(W*\nu_R-w)\,d\sigma_{\rm in}
\le -2\int V_s\,d\sigma_{\rm out}.
$$

Use $f*\nu_R=w$ and $J_f(\sigma_{\rm in})\ge0$ to bound the left side below by the relative $D$-energy. Because $D$ vanishes on lattice pairs, this is the full $D$-energy of $\nu_R+\sigma_{\rm in}$, at least $J_D(\lambda|_P)$. For $R$ large enough that $Q_{R_0}\subset P$, this proves $\eta\le C(\epsilon+\sqrt\epsilon)$. Larger $\epsilon$ contribute at least the threshold chosen at the start. Annuli with radii in geometric progression of ratio $16$ are disjoint and give the logarithmic estimate. Every noncrystalline $\lambda$ has positive discrepancy in some centered square by the classification after (11). ∎

### A finite-range annular cost for the Lipschitz kernels

The planar comparison extends to finite interaction range once the metric error is included. On a charge-free annulus, Proposition 8.4 strengthens the estimate to a fixed fraction of the interior discrepancy. Iterating that estimate gives the power in the packing bound.

**Proposition 8.3.** For the spherical causal model and for the model $W_1$ of (1) on any fixed smooth connected closed surface, there are constants $c,C,c_0>0$ such that every charged vertex $p$ in the corresponding mesh satisfies

$$
\mathcal D_{\theta,L}^M(p)\ge c\log L-C,\qquad 1\le L\le c_0\theta^{-1/2},
$$

for sufficiently small $\theta$, uniformly in the minimizer and the mesh.

**Proof.** Divide normal coordinates about $p$ by $\theta$ and multiply the pushforward mass by $\theta^{-2}$ to obtain $\lambda_\theta$. On a disk of radius $CR$ the rescaled metric differs from Euclidean by $O(\theta^2R^2)$. Shortest geodesics stay in a slightly larger disk, giving relative distance error at most $C\theta^2R^2$. Write $\epsilon_\theta(R)$ for the discrepancy with both endpoints in $\{R/2<\|x\|_\infty<5R\}$, using $D_0$ of scaled intrinsic distance, and put $\varepsilon=\epsilon_\theta(R)+\theta^2R^4$. We show that $\epsilon_\theta(R)$ has a fixed positive lower bound when $R_0\le R\le c_1\theta^{-1/2}$ with $R_0$ large and $c_1$ small.

For small $\varepsilon$ the charge tests of Sections 4 and 6 make the inner annulus $A_R=\{R<\|x\|_\infty<4R\}$ charge-free. Bounded overlap lets the edge estimates bound the sum of scaled length departures by $C(\epsilon_\theta(R)+\theta^2R^2)$. The chart comparison contributes at most $C\theta^2R^4$ to the integrated strain, which is therefore at most $C\varepsilon$. For the rotational holonomy use (20) in a centered isothermal disk of radius comparable to $R\theta$ and rescaled to unit size. Its normalized strain is $O(1/R+\theta^2R^2)$ by (21). The change from centered normal to centered isothermal coordinates can be normalized to have isometric derivative at the root, so it is a small perturbation of a rigid map in this scaled disk. A cutoff transitioning strictly inside the charge-free annulus therefore records exactly the net charge inside it after the conformal change. Both the error and the smooth curvature contribution $O(\theta^2R^2)$ lie below one charge quantum for large $R$ and small $\theta$. This makes the linear holonomy trivial.

Apply sector rigidity and circuit averaging from Proposition 8.2 with strain bound $C\varepsilon$. The translation period is a lattice vector of length at most $C\sqrt{\varepsilon}$, so small $\varepsilon$ forces it to vanish. The developing map is single-valued on $A_R$ and its derivative is bounded by shape regularity. The displacement Korn–Poincaré estimate gives integrated displacement from a rigid motion at most $CR\varepsilon$. The winding of the two comparison circuits and positive local degree match the mesh sites to the sites of a unit triangular lattice along the seam, with the same fixed proportional margins. The elementary target triangles contain only their vertices as lattice sites.

To sum site displacements, pull each developing face back to its comparison triangle. The Karcher parametrization of Section 6 makes the pullback affine. On the sphere one can also use straight gnomonic triangles. Let $\ell_T$ be the affine interpolation of the scaled normal coordinates of the three vertices on a comparison triangle. The comparison-simplex map differs from $\ell_T$ by at most $C\theta^2R$ in scaled coordinates. Its barycentric equation sets the weighted sum of the logarithms to the vertices equal to zero. In a physical chart of radius $O(\theta R)$ a logarithm differs from the coordinate difference by $O(\theta^3R)$, using Christoffel symbols $O(\theta R)$ along geodesics of length $O(\theta)$. Divide by $\theta$ to obtain the scaled error. Apply affine norm equivalence to the difference of the precomposed development and the rigid map composed with $\ell_T$. Uniform face Jacobians and $O(R^2)$ faces bound the sum of vertex displacements on the belt by $CR\varepsilon+C\theta^2R^3\le C'R\varepsilon$.

Let $\nu_R$ be that lattice with atom mass $m_\theta$, the corresponding normalized minimum. By the compactness and potential argument of Proposition 7.3 in fixed microscopic windows, the support along the seam lies in disjoint clusters. Maximality and separation give one representative per cluster. In the causal model it is a heavy atom. In the soft model take the cluster tolerance smaller than the cap factor $a$ of Section 6. Each cluster supplies an eligible point because its mass is bounded below, and the point's radius-$a\theta$ cap contains exactly that cluster. Its representative is therefore the centroid up to the mesh perturbation. Average the Euler–Lagrange potential over the cluster, or evaluate it at the heavy atom. The self-interaction differs from the cluster mass by at most its pair-distance-squared moment times a constant and by the $O(\theta^2)$ causal diagonal error. Intrinsic interactions with other clusters occur only at scaled distances bounded away from zero, where the kernel is bounded by $CD_0$. Since $D_0$ also controls squared distances near zero, the summed cluster mass errors and within-cluster second displacement moments are bounded by $C(\epsilon_\theta(R)+\theta^2R^2)$. For the soft centroids take the second moment in the cap coordinates and use uniform coordinate comparison. The total weighted displacement to the matched lattice sites is then at most $CR(\varepsilon+\sqrt{\varepsilon})$.

For $P=\{\|x\|_\infty\le s\}$ with $s\in[2R,3R]$ define $\sigma_{\rm in}=(\lambda_\theta-\nu_R)|_P$ and $\sigma_{\rm out}=(\lambda_\theta-\nu_R)|_{P^c}$. The exterior test $W*\sigma_{\rm in}$ is bounded, Lipschitz and supported in the unit strip. Average its pairing with $\sigma_{\rm out}$ as in Proposition 8.2. The summed displacement and mass errors give a radius $s$ for which the absolute cross term is at most $C(\varepsilon+\sqrt{\varepsilon})$.

Pull the replacement by $\nu_R$ inside $P$ back to the original surface. Restore probability by spreading the scaled mass $m=\sigma_{\rm in}(P)$ over at least $c\theta^{-2}$ disjoint restrictions outside the modified disk and its interaction neighborhood. Use heavy atoms at mutual distance at least $\theta$ for the causal sphere and eligibility caps with centers separated by $3\theta$ for the soft model. The covering bound gives the cardinality for a maximal selection outside the larger disk. The scaled masses of all restrictions are at least a fixed positive constant, so the correction $m/n$ times their normalized restrictions is admissible even for $m<0$, since $|m|/n\le C\theta^2R^2$. The normalized potential of the original measure equals $m_\theta$ on the correcting restrictions. Their self-energy is $O(\theta^2R^4)$, and they have no interaction with the change in $P$. In the pairs involving $P$, replace the scaled kernel by $W$. The pointwise error is at most $C\theta^2R^2$ on coordinate distances up to two, and both kernels vanish beyond two. With interacting pair mass at most $CR^2$, this costs $C\theta^2R^4$. Minimality gives

$$
J_W(\sigma_{\rm in})+2\int (W*\nu_R-m_\theta)\,d\sigma_{\rm in}
\le -2\int (W*\sigma_{\rm in})\,d\sigma_{\rm out}+C\theta^2R^4.
$$

The left side bounds below $J_D(\lambda_\theta|_P)$ by the planar calibration in Proposition 8.2, which works for every common site mass, and by positive definiteness of $f$. Since $p$ is charged, (14) or the charge detection in Section 6 gives discrepancy at least $\eta$ in a fixed window about it. Passing to Euclidean coordinate distances on that fixed window costs $O(\theta^2)$ by Lipschitz continuity of $D_0$ and the cap mass bounds. Thus $J_D(\lambda_\theta|_P)\ge\eta/2$ for small $\theta$ and large $R_0$. For sufficiently small $\epsilon_\theta(R)$ and $c_1$, the bound $C(\varepsilon+\sqrt{\varepsilon})$ contradicts $\eta/2$. Sum the resulting positive annular cost over disjoint annuli of radii in a progression of ratio 16 inside the scaled intrinsic radius-$L$ ball. ∎

**Proposition 8.4.** In the setting of Proposition 8.3, fix a charged vertex $p$ and let $\lambda_\theta$ be the rescaled measure in normal coordinates at $p$. For a set $B$ in the rescaled chart define

$$
D_\theta(B)=\iint_{B\times B}D_0\!\left(\frac{d_g(\exp_p(\theta u),\exp_p(\theta v))}{\theta}\right)
\,d\lambda_\theta(u)d\lambda_\theta(v).
$$

Put $H_R=\{\|x\|_\infty\le R\}$ and $A_R=\{R<\|x\|_\infty<4R\}$. There exist $R_0,c,c_0>0$ such that for all sufficiently small $\theta$ and $R_0\le R\le c_0\theta^{-1/2}$, if $A_R$ contains no charged vertex, then

$$
D_\theta(H_{5R}\setminus H_{R/2})\ge c D_\theta(H_{R/2}).
$$

**Proof.** The boundary-strip proof of (28) applies in normal squares of physical side $r\ge L_0\theta$. The triangular replacement from (21) gives mass at least $(e_\theta/b)A_P(1-Cr^2-C\theta/r)$ in such a square, where $e_\theta$ is the minimum divided by the diagonal value and by $\theta^2$. Subtract (28) from the potential bound for the square's self-energy to obtain $\theta^{-2}\iint_{P^2}D_0(d_g(x,y)/\theta)\,d\mu(x)d\mu(y)\le C(r^4+r\theta)$ with all pair distances included. Consequently $D_\theta(H_{CR})\le C'(R+\theta^2R^4)$. Put $\epsilon=D_\theta(H_{5R}\setminus H_{R/2})$ and $\varepsilon=\epsilon+\theta^2R^4$. Thus $\varepsilon\le C R$ on the stated range. Proposition 8.3's edge estimate bounds the strain on $A_R$ by $C\varepsilon$. In a window above the discrepancy threshold the uniform edge-length bound suffices, as in Sections 4 and 6. Since $A_R$ is charge-free, the curvature test of Proposition 8.3 again gives trivial rotational holonomy.

If the remaining Burgers vector is nonzero, then $|B|\ge1$ in scaled coordinates. On the scaled annulus of unit size the normalized strain is at most $C\varepsilon/R^2=O(1/R)$. Sector rigidity and averaged circuits give $|B|/R\le C\sqrt{\varepsilon}/R$. The cofactor test of Proposition 8.1 can be used on a round subannulus of $A_R$ of fixed radius ratio. Its quadratic period error is absorbed for large $R$, giving $R|B|\le C\varepsilon$. The upper bound $D_\theta(H_{R/2})\le C R$ then gives $D_\theta(H_{R/2})\le C_B\varepsilon$ with a constant independent of $c_0\le1$.

If $B=0$, the developing map is single-valued on $A_R$. The displacement Korn–Poincaré argument gives $\int |G-J|\le CR\varepsilon$ on the annulus for a rigid motion $J$. The unit-rescaled strain is small because $\varepsilon/R^2=O(1/R)$. The Lipschitz bound gives supremum displacement $O((R\varepsilon)^{1/3})=o(R)$ along the seam. The degree argument of Proposition 8.3 again matches sites across the belt, with summed displacements at most $CR\varepsilon$.

Call a mesh site in a slightly enlarged seam belt good if its discrepancy in a fixed microscopic window about it is smaller than the threshold for local crystal stability. The choice of window includes the local covering radius and the interaction region of any point within that radius. Bounded overlap leaves at most $C\epsilon$ sites above the threshold. Good sites have disjoint clusters with the mass and displacement estimates of Proposition 8.3. To locate an unassigned support point, first choose a nearby mesh site using the covering radius. A good window about it puts the point near a unique site. If that site is good, the point belongs to its cluster. Every unassigned point is therefore within a fixed distance of a site above the threshold. The cap bound gives unassigned mass at most $C\epsilon$. The matched lattice has at most $C\epsilon$ unassigned sites as well. The enlarged belt allows for the $o(R)$ displacement.

Seam averaging bounds the good pairs' contribution by $C(\varepsilon+\sqrt{\varepsilon})$. The exterior test $W*\sigma_{\rm in}$ is supported in the unit strip, which contains any fixed unassigned point over an interval of square radii of length at most one. The unassigned mass therefore contributes at most $C\epsilon/R$ to the averaged absolute error. The replacement and mass correction of Proposition 8.3 then bound the Euclidean $D$-energy in the inner square by $C(\varepsilon+\sqrt{\varepsilon})$. Compare it with $D_\theta(H_{R/2})$ using the chart distance error and the Schwartz decay of $D_0$ and its derivatives beyond the interaction range. The pointwise comparison error is bounded by $C_n\theta^2R^2(1+|u-v|)^{-n}$ for any fixed $n$, and integrates to $O(\theta^2R^4)$ by the cap bound. Thus $D_\theta(H_{R/2})\le C_1(\varepsilon+\sqrt{\varepsilon})$ with $C_1$ independent of $c_0\le1$.

The charged root gives $D_\theta(H_{R/2})\ge\eta>0$ by (14) or the charge detection in Section 6, with $R_0$ large enough to contain the detection window. In the zero-period case this forces $\varepsilon\ge \varepsilon_0(C_1,\eta)>0$. Both cases then give $D_\theta(H_{R/2})\le C_2(\epsilon+\theta^2 R^4)$ with $C_2=\max\{C_B,C_1(1+\varepsilon_0^{-1/2})\}$. Choose $c_0$ so that $C_2c_0^4\le\eta/2$. Absorbing this term gives $\epsilon\ge (2C_2)^{-1}D_\theta(H_{R/2})$. ∎

## 9. Recovery by curvature-adapted strips

For the construction, put $K_+=\max(K_g,0)$, $K_-=\max(-K_g,0)$ and

$$
H(K_g)=\frac{K_+}{12}+\frac{K_-}{24},\qquad
\mathcal K_M=\int_M H(K_g)^{1/3}\,dA_g.
$$

Use the unit triangular lattice with rows parallel to the second coordinate axis, $\Lambda_\parallel=\mathbb Z(0,1)+\mathbb Z(b,1/2)$. For $0\le p\le1$ let

$$
\gamma_p=\int_0^1\int_{\mathbb R^2/\Lambda_\parallel}
 \min\!\left(1,2\sum_{v\in(\Lambda_\parallel+\zeta)\cap C_a}W_p(|v|)\right)\,d\zeta\,da,
\qquad C_a=\{v: |v|<1,\ v_1\ge a\}.
$$

Lebesgue measure $d\zeta$ on the lattice torus has mass $b$. The integrand compares the cross-strip cost of keeping a site with the cost of deleting it.

**Proposition 9.1.** On any smooth connected closed surface,

$$
\begin{aligned}
\limsup_{\theta\downarrow0}\frac{\Delta_\theta}{\theta^{2/3}}
&\le \frac{3b^{1/3}\gamma_p^{2/3}}{2^{2/3}A^2}\,\mathcal K_M
&& (0<p\le1),\\
\limsup_{\theta\downarrow0}
\frac{A-b\theta^2P_M(\theta)}{\theta^{2/3}}
&\le \frac{3}{2^{2/3}}\left(\frac{\pi}{6}\right)^{2/3}\mathcal K_M .
\end{aligned}
$$

The $p=1$ energy bound also holds for the spherical causal action. The seam integrals are $\gamma_0=b\pi/6$ and $\gamma_1=b\pi/6-53/480$. On the unit sphere the $p=1$ bound is approximately $0.0306831$. The scaled packing area deficit has upper bound $\pi^{5/3}\approx6.7388086$.

**Proof.** Subdivide a fixed smooth triangulation into cells $P_i$ of diameter and perimeter $O(\rho)$ with $\rho\asymp\theta^{1/6}$. Choose $p_i\in P_i$. In a larger strongly convex disk about $p_i$, take Fermi coordinates $(\ell,z)$ along a geodesic through $p_i$. The metric is $dz^2+(1+O(\rho^2))\,d\ell^2$, and the leaves $\ell=\text{constant}$ are geodesics. Cut strips of width $w_i=\theta^{1/3}s(p_i)$ in $\ell$, with an independent uniform offset modulo $w_i$ in each cell and a fixed positive continuous function $s$ on $M$. For each strip use Fermi coordinates $(u,v)$ about its central geodesic $\ell=\ell_j$. Here $u$ is signed distance and $v$ is arclength. The metric is $du^2+A_j(u,v)^2dv^2$. The initial conditions $A_j(0,v)=1$, $\partial_u A_j(0,v)=0$ and the Jacobi equation $\partial_u^2 A_j=-K_g A_j$ give

$$
A_j(u,v)=1-\tfrac12 K_g(p_i)u^2+O(\rho u^2),
\qquad
\lvert u\rvert=(1+O(\rho^2))\lvert\ell-\ell_j\rvert .
$$

For the distance comparison, integrate the coordinate curve at fixed $z$ for the upper bound and use $\lvert\nabla\ell\rvert=1+O(\rho^2)$ for the lower bound. All coordinate comparisons use enlarged disks. A minimizing segment between two strip points in the convex disk stays within the two bounding geodesic leaves, since two crossings of one leaf would violate uniqueness of the segment between the crossings. Thus $\lvert u\rvert\le U_i=(1+C\rho^2)w_i/2$ along these segments. Let

$$
m_i=1-\tfrac12\bigl(K_+(p_i)+C'\rho\bigr)U_i^2.
$$

By the Jacobi estimate, the map $(u,v)\mapsto(u,m_i v)$ is nonexpanding for large enough fixed $C'$. Its area ratio is $J=m_i/A_j(u,v)$. The random offset makes $\ell-\ell_j$ uniform on $[-w_i/2,w_i/2]$ at each point, so

$$
\mathbb E[1-J]=\left(\frac{K_+(p_i)}8-\frac{K_g(p_i)}{24}\right)w_i^2+O(\rho w_i^2)
=H(K_g(p_i))w_i^2+O(\rho w_i^2).
$$

For the Fermi metric and Jacobi equation, see [21, §2].

Trim a distance $\theta/2$ at cell boundaries. In each mapped strip place an independent uniform translate of $\theta\Lambda_\parallel$ and lift the sites to the trimmed cell. Only neighboring strips in a cell can interact. For $x$ in the higher-$\ell$ strip let $L_p(x)$ be the sum of $W_p(d_g(x,y)/\theta)$ over sites in the preceding strip. Delete $x$ when $2L_p(x)>1$. A site contributing to $L_p(x)$ lies near the upper boundary of its strip and the two boundaries are much farther apart than $\theta$, so the site survives the test at its lower boundary. Each interacting pair is counted at its higher-$\ell$ endpoint.

Let $n$ be the initial number of sites. To bound the lattice counting error, cover the original cell edges and the full strip cuts in the enclosing charts. In a chart of diameter $O(\rho)$ there are $O(1+\rho/w_i)$ cut segments, each of length $O(\rho)$. A tile meeting a trimmed boundary is within $C\theta$ of an original edge or a cut. Covering the segments at spacing $\theta$ bounds the area of these neighborhoods by $O(\theta/w_{\min}+\theta/\rho+\theta^2/(\rho w_{\min})+\theta^2/\rho^2)$, where $w_{\min}=\min_i w_i$. This bounds the scaled counting error and, by separation within each strip, $\theta^2$ times the number of sites involved in cross-strip interactions. Uniformly over phases, the counts before and after deletion are both $A/(b\theta^2)(1+O(\theta^{2/3}))$. Averaging over translations and offsets gives

$$
A-b\theta^2\mathbb E n
=\sum_i |P_i|H(K_g(p_i)) w_i^2+o(\theta^{2/3}),
$$

since trimming the cell boundaries costs $O(\theta/\rho)=o(\theta^{2/3})$. For $0<p\le1$, expand the normalized equal-weight trial energy about $n=A/(b\theta^2)$. Its excess is

$$
\frac{b}{A^2}\bigl(A-b\theta^2 n\bigr)
+\frac{b^2\theta^2}{A^2}\sum_x\min(1,2L_p(x))
+o(\theta^{2/3}).
$$

The first term is the initial diagonal contribution. Each deletion adds one to the count loss and each retained higher site contributes $2L_p(x)$ to the ordered off-diagonal sum. All such corrections are $O(\theta^{2/3})$ after scaling, so the error from linearizing the normalization is $O(\theta^{4/3})$. For $p=0$ the deletion removes the higher endpoint of every edge of length less than $\theta$. The resulting packing has area deficit $A-b\theta^2 n+b\theta^2\sum_x\min(1,2L_0(x))$.

For the seam contribution, condition on the offset and a higher-side point $x$. If the preceding seam is $\ell=\ell_0$, put $a=(\ell(x)-\ell_0)/\theta$. The map $T_-$ of the lower strip extends across this seam. For a lower site $y$ within distance $\theta$, the scaled displacement $v=(T_-(x)-T_-(y))/\theta$ lies in $\{|v|<1+O(\rho),\ v_1\ge a-O(\rho)\}$. Indeed, the chart metric differs from the Euclidean metric by $O(\rho^2)$ on the disk, and $d\ell=du+O(\rho)$ in its coordinates, with $u$ increasing with $\ell$. The latter estimate follows from smoothness of both Fermi coordinates and agreement of their transverse frames on the base transverse geodesic. Under the uniform lower phase the mean of $\min(1,2L_p(x))$ is at most the torus average of the cap integrand defining $\gamma_p$, at height $a$, plus $O(\rho)$ for $0\le a\le1+O(\rho)$. For this comparison the error in the cap area is $O(\rho)$. The error in the weight integral is also $O(\rho)$ because each superlevel set of $W_p$ is a disk of radius at most one, and changing that radius by $O(\rho)$ changes area by $O(\rho)$. The bound follows by integrating the levels, including for $W_0$. Translation averaging converts the sum of these error weights to their area integral divided by $b$, and $\min(1,2z)$ is Lipschitz in $z$. Removing the intermediate-cell trim from this upper estimate only enlarges the set of potential neighbors.

Now average the higher lattice with site density $J/(b\theta^2)$ and average the offset, which gives density $\theta/w_i$ for $a$ near the seam. This bounds $b^2\theta^2\mathbb E\sum_x\min(1,2L_p(x))$ above by $\sum_i|P_i|\gamma_p\theta/w_i+o(\theta^{2/3})$. The Riemann sum in the soft bound gives

$$
\limsup_{\theta\downarrow0}\theta^{-2/3}\Delta_\theta
\le \frac1{A^2}\int_M\left(bH(K_g)s^2+\frac{\gamma_p}{s}\right)dA_g.
$$

For the hard area deficit the integrand is $H(K_g)s^2+(\gamma_0/b)/s$ and the prefactor is one. Minimize pointwise, first replacing $H$ by $H+\epsilon$ to obtain an admissible bounded positive width factor, then send $\epsilon$ to zero. This gives the two curvature integrals in the proposition. On the sphere the causal kernel comparison changes the normalized trial energy by $O(\theta^2)$.

It remains to evaluate the two seam integrals. For $p=0$ the torus integrand is the indicator of the projection of $C_a$. Modulo $\Lambda_\parallel$, the first coordinate has period $b$, and each column has tangential period one. At first coordinate $x\in[a,\min(1,a+b)]$, the projected column has length $h(x)=\min(1,2\sqrt{1-x^2})$. Whenever a second column at $x+b\le1$ occurs, the first has $x\le1-b$ and already fills the tangential period. Thus the projected area is $\int_a^{\min(1,a+b)}h(x)\,dx$. Integrating in $a$ gives $\gamma_0=\int_0^1\min(x,b)h(x)\,dx=b\pi/6$.

For $p=1$ use phases $(x,y)\in[0,b)\times[0,1)$. The column at $x$ has weight $S_0(x,y)=\sum_{k\in\mathbb Z}(1-x^2-(y+k)^2)_+$. The column at $x+b$, when present, has weight $S_1$ with the tangential shift $1/2$. Whenever $S_1>0$, one has $2S_0>1$ and $2S_1\le1$. Thus integrating in $a$ gives $x\min(1,2S_0)+2bS_1$. Average this expression. In the first term put $d=1-x^2$ and reflect $y$ to $[0,1/2]$ to obtain

$$
\int_0^{1/2}\int_{1/4}^1
\min\bigl(1,\,2(d-y^2)+2(d-(1-y)^2)_+\bigr)\,dd\,dy
=\frac{157}{480}.
$$

The saturation threshold in $d$ is $y^2+1/2$ for $y\le1/4$ and $3/4-y+y^2$ for $y\ge1/4$. The second term integrates to $(8b/3)\int_b^1(1-x^2)^{3/2}dx=b\pi/6-7/16$. Their sum gives $\gamma_1$. For the unit sphere $H=1/12$, which gives the stated constants. ∎

**Corollary 9.2.** Write $B_M=3\,2^{-2/3}(\pi/6)^{2/3}\mathcal K_M$. The constructive side of the separation deficit satisfies

$$
\limsup_{N\to\infty}N^{5/6}\left(\sqrt{\frac{A}{bN}}-d_N(M)\right)
\le\frac{B_M}{2A}\left(\frac Ab\right)^{5/6}.
$$

On the unit sphere the right side is approximately $2.491204$. For $\theta>d_N(M)$, one has $P_M(\theta)<N$. Apply Proposition 9.1 to $A-b\theta^2N\le A-b\theta^2P_M(\theta)$ and let $\theta\downarrow d_N(M)$. Divide by $bN(\sqrt{A/(bN)}+d_N(M))$ and use $d_N(M)\sim\sqrt{A/(bN)}$.

## 10. Coordination defects in optimal surface packings

**Proof of Theorem 2.** A maximum-cardinality $\theta$-packing has covering radius at most $\theta$, since a point farther than $\theta$ from the packing could be added. The geometric estimates below apply to any $\theta$-separated set $X$ of covering radius at most $C_0\theta$, with $C_0$ fixed. This includes the sets obtained by deleting sites at the end of the proof.

### Intrinsic Delaunay faces

For fixed $\theta$, approximate the sites by sets in local general position of covering radius at most $(C_0+1)\theta$. For sufficiently small $\theta$, the dense-surface Delaunay theorem gives geodesically embedded triangulations for the approximating sets [10, Theorem 1] [11, Theorem 2.8]. Take a subsequence with a fixed labelled triangulation and with the centers of the empty face disks converging. Each limiting triangle has an empty circumdisk of radius at most $C_0\theta$. In normal coordinates at its center its three vertices lie on a Euclidean circle of that radius, with pairwise distances bounded below by $c\theta$. Consequently its comparison angles are bounded away from zero. The shape-regular barycentric triangles of Section 6 converge to the corresponding nondegenerate geodesic triangles. The limiting triangles cover $M$ and have disjoint interiors. Distinct edges cannot cross transversely, since the crossing would persist in the approximating meshes. Tangent geodesic edges could only overlap along the same geodesic. The interior of a chord of a small empty disk lies in the open disk by strict convexity, so it contains no other site. This also excludes partial edge overlaps and intersections between an edge interior and another vertex. The limiting triangles therefore form a triangulation.

Let $V_p$ be the Voronoi cell of site $p$. Call two sites Voronoi neighbors if they are the only nearest sites on an open arc of their bisector. A tie of this type persists under small perturbations by the nonzero gradient of the difference of squared distances and the strict inequalities to the other sites. Its geodesic edge therefore occurs in the limiting triangulation. At a center $z$ with three or more tied nearest sites, the vectors $\exp_z^{-1}(p)$ of the tied sites lie on the same Euclidean circle. For two consecutive sites, the outward normal to the chord of their vectors is tangent to their bisector at $z$. Along the bisector in this direction, the first variation of squared distance is strictly smaller for that pair than for each other tied site, since the gradients are $-2\exp_z^{-1}(p)$. Each consecutive pair is thus a Voronoi neighbor. In particular, at any boundary point of $V_p$ there is a tied site that is a Voronoi neighbor of $p$.

The consecutive geodesic chords at $z$ bound a polygon inside its empty disk. Chords with nonalternating endpoints cannot cross, since any such transverse crossing would require a second intersection and violate uniqueness of short geodesics. Chords sharing a vertex are disjoint away from it by the same uniqueness. Each polygon side cuts off a disk region whose circular arc contains no other site. Diagonals stay in the polygon by the noncrossing property. Since the polygon boundary consists of edges of the limiting triangulation and the disk has no interior sites, the polygon is a union of limiting triangles. Distinct small circles cannot contain three common sites [10, Proposition 2 in Section 3.1.2], so polygons from distinct centers have disjoint interiors. Each limiting triangle belongs to the polygon of its circumdisk. These polygons give the intrinsic Delaunay tessellation, and any triangulation of each polygon gives an embedded refinement. The polygon boundary edges are precisely the Voronoi neighbor edges. A diagonal joins nonconsecutive sites of its circle. Any distinct small disk through the two endpoints contains one of the open arcs of that circle between them, by the small-circle intersection property [10, Lemma 16]. Both arcs contain sites, so such a diagonal cannot come from a strict two-site tie.

All refinement edges have lengths between $\theta$ and $2C_0\theta$. Every triangle is inscribed in one of the small empty disks, so the same comparison angle bound holds for every choice of diagonals. The degrees are bounded by separation and the edge-length bound. The barycentric maps of Section 6 give a piecewise equilateral comparison metric $h_\theta$ on $M$, uniformly comparable to $g$. Its strain on each triangle is bounded by $C\theta^2$ times the sum of the three scaled edge departures plus $C\theta^4$. This follows from the comparison of the Gram matrices and the $O(\theta^2)$ metric error in those maps.

### A Voronoi area surplus that controls strain

Write $k_p$ for the number of Voronoi neighbors and let $u_{pq}=\exp_p^{-1}(q)/d_g(p,q)$ for such a neighbor $q$. In normal coordinates at $p$, for $\exp_p y\in V_p$ and these $q$, the distance comparison gives

$$
d_g(\exp_p y,q)^2=|y-\exp_p^{-1}(q)|^2+O(\theta^4).
$$

Indeed, the metric matrices are $I+O(\theta^2)$ on a strongly convex chart of radius $O(\theta)$ containing the points. The squared distance error is therefore $O(\theta^4)$, and the area Jacobian is $1+O(\theta^2)$.

The cell $V_p$ is star-shaped about $p$. If $x\in V_p$ and $y$ is on its minimizing segment from $p$, then $d_g(y,q)\ge d_g(x,q)-d_g(x,y)\ge d_g(y,p)$ for every site $q$. Thus the intersection with a normal ray in direction $v$ is an interval ending at some $R(v)\le C_0\theta$. At its endpoint there is a tied Voronoi neighbor $q$, by the bisector argument above. The distance expansion at the endpoint gives

$$
R(v)\,v\cdot u_{pq}\ge \frac{d_g(p,q)}{2}-C_1\theta^3 .
$$

Choose a uniform $C_1$ and set $s_{pq}=d_g(p,q)/2-C_1\theta^3$, which is positive for small $\theta$. Define

$$
P_p=\{y\in T_pM:y\cdot u_{pq}\le s_{pq}\text{ for every Voronoi neighbor }q\}.
$$

In direction $v$, the intersection of this polygon with the ray from $0$ ends at or before $R(v)$. Hence $P_p\subseteq\exp_p^{-1}(V_p)$. The polygon is bounded and contains the Euclidean disk of radius $a=\theta/2-C_1\theta^3$.

Let $m_p\le k_p$ be the number of actual sides of $P_p$. Keeping just their supporting half-planes defines the same polygon. Moving those sides to support number $a$ gives a polygon of area $a^2\sum_j\tan(\alpha_j/2)$, where the consecutive normal-angle gaps $\alpha_j\in(0,\pi)$ sum to $2\pi$. This area is at least $a^2 f(m_p)$ by Jensen's inequality, where $f(k)=k\tan(\pi/k)$ is strictly decreasing and strictly convex for $k>2$. Thus $f(m_p)\ge f(k_p)$. For $k_p\ne6$, the difference between $f(k_p)$ and its tangent at six is uniformly positive over the possible side counts. Since the degrees and the scaled neighbor distances are bounded, this difference controls $1+\sum_q(d_g(p,q)/\theta-1)$ up to a fixed factor. If $k_p=6$ and $m_p<6$, the gap $f(5)-f(6)$ controls the edge sum.

For $k_p=m_p=6$, an angle gap a fixed distance from $\pi/3$ gives a positive Jensen gap. Otherwise the polygon with all support numbers equal to $a$ is close, after dilation, to a regular hexagon. Increase the support numbers to $a+\min(s_{pq}-a,\varepsilon a)$ for a small fixed $\varepsilon>0$. Along the interpolation every side has length at least $ca$. The area derivative with respect to its support number is its side length. Since $s_{pq}/a$ is bounded, the increase is at least $c a\sum_q(s_{pq}-a)$, which controls the required edge sum. Using $a^2=\theta^2/4+O(\theta^4)$ and the area Jacobian, these cases give, with $\ell=f'(6)/4<0$,

$$
|V_p|_g\ge b\theta^2+\ell\theta^2(k_p-6)
+c\theta^2\left(\mathbf 1_{\{k_p\ne6\}}+\sum_{q\ \mathrm{Voronoi\ neighbor}}(d_g(p,q)/\theta-1)\right)-C\theta^4.
$$

Write $\widetilde k_p=k_p+j_p$ for the triangulated degree, where $j_p$ counts incident diagonals. Euler's formula gives $\sum_p(\widetilde k_p-6)=-6\chi(M)$. Since $\ell<0$, the term from $-j_p$ in $k_p-6$ contributes positively to the area bound. It controls the length departures on the diagonals and the additional defects, using bounded edge lengths and $\mathbf 1_{\{\widetilde k_p\ne6\}}\le\mathbf 1_{\{k_p\ne6\}}+j_p$. Separation gives $\#X=O(\theta^{-2})$, so the sum of the cell errors is $O(\theta^2)$. With $G_\theta=A-b\theta^2\#X$ and $F_\theta^{\rm pack}=G_\theta+\theta^2$ we obtain

$$
\theta^2\sum_e |d_g(e)/\theta-1|+\theta^2\#Z_\theta
\le C F_\theta^{\rm pack}.
$$

The edge sum bounds the integrated strain $S_\theta(M)$ up to an error $C\theta^2$. The equilateral metric has area $b\theta^2(\#X-\chi(M))$. Uniform ellipticity bounds the absolute area difference by $C S_\theta(M)$. By (29), $G_\theta\ge c\theta$ even for a $\theta$-separated subset of smaller cardinality, so $S_\theta(M)$ and $G_\theta$ are comparable for small $\theta$.

### Local estimates and the passage to every cardinality

For $L_0\theta\le R\le r_0$, take $r_0$ below the convexity radius and let $B_R$ be a geodesic disk. The cells of its sites have total area at most $|B_R|+CR\theta$. The geodesic edges with both endpoints in the disk form a planar simple graph, so their number is at most three times the number of sites. Edges leaving the disk have inner endpoints in a boundary strip of width $2C_0\theta$. Separation and bounded degrees give at most $CR/\theta$ such edges. Thus $\sum_{p\in X\cap B_R}(k_p-6)\le CR/\theta-\sum_{p\in X\cap B_R}j_p$. Summing the cell bound now gives

$$
\begin{aligned}
&\theta^2\sum_{p\in X\cap B_R}
\left(\mathbf 1_{\{\widetilde k_p\ne6\}}+\sum_{e\ni p}|d_g(e)/\theta-1|\right)\\
&\qquad\le C\left(|B_R|-b\theta^2\#(X\cap B_R)+R\theta+\theta^4\#(X\cap B_R)\right).
\end{aligned}
$$

All faces meeting $B_r$ have vertices in $B_{r+2C_0\theta}$. The estimate therefore bounds the integrated strain on $B_r$ upon enlarging the radius by $O(\theta)$ and, if necessary, reducing the fixed upper radius.

For a maximum-cardinality packing, remove the sites in $B_R$ and try triangular sites at least $2\theta$ from its boundary. The margin separates the new sites from the packing outside the disk. In centered normal coordinates, a lattice of spacing $\theta(1+CR^2)$ gives separation $\theta$. Translation averaging places at least $[|B_R|-C(R^4+R\theta)]/(b\theta^2)$ sites in the disk, and maximum cardinality gives the same lower bound for its original local count. When $R\ge L_0\theta^{1/3}$, subdivide the normal-coordinate disk into squares of side $\delta=\theta^{1/3}$ clipped by the boundary. In each cell, use centered normal coordinates with metric error $O(\delta^2)$ and leave a margin of width $2\theta$. There are $O((R/\delta)^2)$ cells, with boundary length $O(\delta)$ per cell. Their total margin cost is $O(R^2\theta/\delta+R\theta)$, and their total metric error in the area estimate is $O(R^2\delta^2)$. Thus the local deficit is at most $C(R^2\theta^{2/3}+R\theta)$ on these larger disks.

Equation (29) gives $F_\theta^{\rm pack}=O(\theta^{2/3})$ for maximum-cardinality packings. The local area estimates give the local strain bound $C(r^4+r\theta)$ and the mesoscopic bound just derived. The curvature comparison (20), the opposite-sign proximity argument using (21), and the transport lower bound of Proposition 7.1 use only these geometric estimates and apply to the packing meshes. Their application in Section 11 gives the two local sign counts and the mean matching distance.

At $\theta=d_N(M)$ put $E=P_M(\theta)-N\ge0$. By (29) and the constructive separation estimate of Corollary 7.2, $E\le A/(b\theta^2)-N=O(N^{2/3})=O(\theta^{-4/3})$. If $E>0$, choose $E$ sites in a maximum-cardinality packing mutually separated by at least $a_0 E^{-1/2}$ for a small fixed $a_0>0$. Indeed, a maximal subset at this separation has balls of radius $a_0 E^{-1/2}+\theta$ covering $M$. Area comparison gives at least $E$ sites, since $\theta\sqrt E=O(\theta^{1/3})$ and $a_0$ is sufficiently small. Delete the chosen sites. For each deleted site, take a point at distance $2\theta$ from it. The original covering property supplies a site within $\theta$ of that point, hence within $3\theta$ of the deleted site. This site is retained, because the deleted sites are separated by much more than $\theta$. The remaining set therefore has covering radius at most $4\theta$.

The local deficit of the remaining set in a disk $B_R$ increases by at most $C\theta^2(ER^2+1)$, by separation of the deleted sites and area comparison. This costs $O(R\theta)$ for $L_0\theta\le R\le\theta^{1/3}$ and $O(R^2\theta^{2/3}+R\theta)$ at larger scales. The global deficit increases by $b\theta^2 E=O(\theta^{2/3})$. The same geometric bounds and the Section 11 argument therefore apply to every Delaunay refinement of the thinned set. When $d_{N+1}(M)<d_N(M)$, every $N$-point optimizer already has maximum cardinality at this separation. In both cases $d_N(M)\asymp N^{-1/2}$ converts the estimates to the stated counts. ∎

## 11. Charge matching by Voronoi flux

**Proof of Theorem 3 and the charge estimates used in Theorem 2.** The flux argument uses separation, shape regularity and the local and global strain bounds. For energy minimizers these come from Sections 6 and 7. For packings they follow from Section 10, and Proposition 7.1 then applies with $F_\theta^{\rm pack}$ in place of $F_\theta$. Put $\delta=\theta^{1/3}$ and extend $Z_\theta$ to a set $Y_\theta$ of covering radius at most $\delta$ by adding at most $C\delta^{-2}$ sites, each at distance at least $\delta$ from the other sites. Give the added sites zero charge. Away from the charged vertices, the equilateral metric has Euclidean developing charts with transitions given by translations and rotations through multiples of $\pi/3$. We measure the developing angle relative to $g$ at a scale set by the physical distance $d(x)=d_g(x,Y_\theta)$.

### A rotation field off the charged sites

A branch $G$ of the development on a charge-free disk $B_\rho(x)$ is uniformly bi-Lipschitz on $B_{c\rho}(x)$ for small fixed $c$. For the inverse bound, lift radial segments in the target disk of radius $c'\rho$ about $G(x)$. Metric comparability bounds the lifted length by a constant times the target length, so the inverse branches extend without reaching the boundary of $B_\rho(x)$. The lifts vary continuously with the endpoint by local inversion. They give an inverse section on the target disk. Uniqueness of path lifts along images of physical radial paths makes this section inverse to $G$ on a smaller concentric disk. Lifting straight segments between image points bounds the inverse Lipschitz constant. Integrating along short physical paths gives the forward bound.

Smooth the distance to $Y_\theta$ by averaging the radii of a Whitney cover with an atlas partition of unity. Multiplying by a small constant gives a smooth $r(x)\asymp d(x)$ with $|D^j r|\le Cr^{1-j}$ for $j=1,2$. This leaves a charge-free disk whose radius is a fixed large multiple of $r(x)$ for each development.

In a smooth locally oriented orthonormal frame $e_1,e_2$ of $g$, let $\varphi_x(t)$ be a continuous lift as $t$ goes from $0$ to $2\pi$ of the direction of

$$
G\bigl(\exp_x(r(x)(\cos t\,e_1+\sin t\,e_2))\bigr)-G(x).
$$

The bi-Lipschitz map preserves orientation, so the lift increases by $2\pi$ over a circuit. The mean secant angle is

$$
\beta_0(x)=\frac{1}{2\pi}\int_0^{2\pi}(\varphi_x(t)-t)\,dt.
$$

Changes of developing chart define $\beta_0$ modulo $\pi/3$. Rotating the physical frame by $b(x)$ adds $b(x)$ to $\beta_0(x)$ by changing variables in the angular integral. Each chord has length at least $cr(x)$, and its endpoints are uniformly Lipschitz functions of $x$. The angle therefore has local Lipschitz bound $C/r(x)$ in a smooth frame.

Around a small positive circuit enclosing a vertex of charge $q=6-k$, the winding of $\beta_0$ is $-\pi q/3$. Use a physical frame smooth on the enclosed disk. The average of $\varphi_x(t)-t-\varphi_x(0)$ is a continuous real difference, so the mean angle is homotopic to the direction at $t=0$. Shrink the chord lengths to a common small positive length on the circuit. Local injectivity keeps the chords nonzero. In a conformal coordinate $\Phi$ for the equilateral metric, the $G$ chord divided by the $\Phi$ chord converges uniformly along the circuit to the holomorphic developing derivative. The $\Phi$ chord has zero winding because injectivity keeps it nonzero throughout the disk. In the local cone coordinate the developing map is a constant times $\zeta^{k/6}$ up to translation. The sixth power of its derivative has order $k-6=-q$, so the winding in angle units is $-\pi q/3$.

For $d(x)$ larger than a fixed multiple of $\theta$, average $G$ in a local chart against a smooth radial kernel of $d_g(x,y)^2/r(x)^2$, supported within distance $r(x)$ and normalized with respect to area. Its integral is one, so the average $\widetilde G$ and its derivatives respect the developing transitions. At $x_0$ take normal coordinates, write $r=r(x_0)$, and put $e=r^{-2}S_\theta(B_{Cr}(x_0))+r^2$ for fixed large $C$. The strain relative to the Euclidean metric is at most $Cr^2e$. Apply the rigidity theorem [9] and the displacement Korn–Poincaré argument used in the proof of Proposition 8.2, now on a disk. They give a rigid motion $J(y)=Qy+b$ with

$$
\int_{B_{Cr}(x_0)} |G-J|\,dy\le Cr^3 e.
$$

The averaging kernel has derivatives of size $O(r^{-2-j})$ near $x_0$ for $j\le2$. On the affine function $J$, its derivative errors relative to Euclidean averaging are $O(r^{3-j})$ for $j=1,2$. In fact $g=I+O(r^2)$ makes the squared distances differ by $O(r^4)$ on the averaging support. The Taylor coefficients of this smooth error through total degree three at $(x_0,x_0)$ vanish. After $j$ center derivatives the error is $O(r^{4-j})$. The volume factor and normalization differ relatively by $O(r^2)$, with a factor $r^{-1}$ per derivative. Euclidean radial averaging of an affine function is exact, even at a variable radius. Subtracting $J(x_0)$ leaves an $O(r)$ term for the comparison. Apply the differentiated kernels to $G-J$ and add these affine errors to get, at $x_0$,

$$
|D\widetilde G-Q|\le Ce,\qquad |D^2\widetilde G|\le Ce/r .
$$

By (21), $e\le C(r^2+\theta/r)$ is uniformly small for $d(x)\ge L\theta$ with $L$ large and $\theta$ small. The polar rotation angle $\beta_1$ of $D\widetilde G$ transforms under frame and chart changes as $\beta_0$ does. A frame with vanishing connection at $x_0$ gives $|d\beta_1|\le Ce/r$ by the second derivative bound. On a smaller disk containing the secants, the $L^1$ bound for $G-J$ and the uniform Lipschitz bound give $\sup|G-J|\le Cr e^{1/3}$. A pointwise error persists on a disk whose radius is proportional to that error, which gives the exponent $1/3$. Both angles are therefore close to the rotation $Q$, modulo $\pi/3$. Interpolate along the short angle difference using a smooth cutoff at fixed large multiples of $\theta$ in $r(x)$. The derivative of the cutoff is $O(1/\theta)$, with $d(x)\asymp\theta$ on the transition. The resulting angle $\beta$ has the required transformation rule and the winding of $\beta_0$ at the charges.

Write $\omega$ for the connection of $g$ in the frame, with $\nabla e_1=\omega e_2$. Then $\alpha=d\beta-\omega$ is independent of the oriented frame, since a frame rotation by $b$ changes both terms by $db$. When the orientation is reversed, take the reflected development as well, so both terms change sign. The estimate for $\beta_1$ in normal frames, the Lipschitz estimate for $\beta_0$ and the cutoff bound give

$$
|\alpha(x)|\le C\left(\frac{\theta}{d(x)^2}+d(x)\right),\qquad d(x)\ge c\theta.
$$

Along a curve we take $d\beta$ using local angle lifts with the same Lipschitz bounds. With $d\omega=-K_g\,dA_g$, winding and Stokes' theorem give the circulation $\int K_g\,dA_g-\pi q(p)/3$ around a cell of $p$.

### Transport across Voronoi sides

The Voronoi cells of $Y_\theta$ lie in radius-$\delta$ disks about their sites. Their boundaries stay at distance at least $c\theta$ from $Y_\theta$. For adjacent sites $p,q$ at distance $l$, use midpoint normal coordinates with $p,q$ at $\pm(l/2)e_1$. The bisector is the zero set of $d_g(x,p)^2-d_g(x,q)^2$. Integrating the mixed derivatives of squared distance from $p$ to $q$ gives derivatives of magnitude $2l+O(l\delta)$ along $e_1$ and $O(l\delta)$ along $e_2$. The bisector is a graph of bounded slope over the transverse coordinate $t$, and the common side $\Gamma_{pq}$ lies on that graph. On the side, $d(x)^2\ge c(l^2+t^2)$ since $d_g(x,p)\ge l/2$ and the transverse displacement is $|t|$. Integration gives

$$
l\int_{\Gamma_{pq}}\frac{\theta}{d(x)^2}\,ds\le C\theta,
$$

over the entire side, including disconnected parts. At a tie the derivative of $d_g(x,p)^2-d_g(x,q)^2$ along the outward radial direction from $p$ is positive. The two radial vectors have equal length and different directions. Each boundary is therefore a continuous radial graph, with open spokes in the cell interior. At a triple junction the three distinct gradients have equal lengths, so two differences of those gradients are linearly independent. Transversality and compactness give finitely many junctions and a piecewise smooth boundary, allowing junctions of higher multiplicity. For each adjacent pair choose a point in the interior of a common side and join it to both sites by geodesic spokes. Unique radial exit makes the spokes from a site disjoint in their interiors. This embeds a simple graph with one edge per adjacent pair. Euler's bound gives at most $C\#Y_\theta$ edges.

For the other term in the flux, set $X_p=\nabla(d_g(x,p)^2/2)$. On a side shared with $V_q$, the outward normal to $V_p$ points along $X_p-X_q$. The two vectors have equal lengths, so $X_p\cdot\nu=|X_p-X_q|/2\asymp l$ by metric comparison at $x$. Integrating $\operatorname{div}X_p$ on each cell and summing gives $\sum_{pq}l|\Gamma_{pq}|\le CA$. With $d(x)\le\delta$, the sum of absolute side fluxes weighted by $l$ is at most $C(\theta N_\theta+\theta\delta^{-2}+\delta)=C(\theta N_\theta+\theta^{1/3})$.

Reverse the signs of the oriented fluxes and multiply by $3/\pi$. Reversing a cell's local orientation reverses both $\alpha$ and the boundary orientation, so the integral stays the same. Along a shared side the two fluxes are opposite in a common frame. This defines a flow even on a nonorientable surface. At $p$ its divergence is $q(p)-b_p$, where $b_p=(3/\pi)\int_{V_p}K_g\,dA_g$ and $q(p)=0$ at added sites.

To give this flow integer balances, send $|b_p|$ from cells with $b_p>0$ to an auxiliary sink and from an auxiliary source to cells with $b_p<0$, using uncapacitated zero-cost arcs. The auxiliary demand $B^+=\sum_p(b_p)_+$ and supply $B^-=\sum_p(-b_p)_+$ differ by $6\chi(M)$. Round both up and send the common fractional increment directly from the auxiliary source to the sink along another uncapacitated zero-cost arc. Integrality of the network incidence matrix gives an integer minimum-cost flow of no greater cost. Remove cycles and decompose the flow into unit paths. At most $\lceil B^+\rceil+\lceil B^-\rceil=O(1+\int_M|K_g|\,dA_g)$ paths have an auxiliary endpoint. The others pair opposite charge units, and their endpoint distance is at most their path cost. Proposition 7.1 bounds the total distance below by a fixed positive constant. Thus $N_\theta\ge c/\theta$.

For the local count choose $V\Subset U_0\Subset U$ with curvature bounded away from zero on $V$. Give each edge the distance in the quotient that collapses $M\setminus U_0$ to a point. For $p,q$ this distance is $\min(d_g(p,q),d_g(p,M\setminus U_0)+d_g(q,M\setminus U_0))$. An edge of positive cost has at least one endpoint in $U_0$ and both endpoints in $U$ for small $\theta$. The induced graph has at most a constant times its number of sites in edges. The fractional Voronoi flow thus has quotient cost at most $C(\theta\#(Z_\theta\cap U)+\theta^{1/3})$. Run the integer minimum-cost construction with these costs. Paths without an auxiliary endpoint give a partial matching of at most that quotient cost and leave a bounded number of units unmatched.

In the proof of Proposition 7.1, take a cutoff supported in $V$ that avoids the unmatched units of this new matching. Its pullback to the sites is Lipschitz for the quotient distance by the physical Lipschitz bound and the margin inside $U_0$. The same dual calculation bounds the quotient cost below by a positive constant, so $\#(Z_\theta\cap U)\ge c_U/\theta$. Apply this count in a smaller patch, and use opposite-sign proximity from Section 6. Separation bounds how many vertices can use the same nearby opposite-sign site. This gives the count for both signs in $U$.

Pair the remaining opposite units at bounded additional cost. This leaves the Euler excess and costs $O(\theta N_\theta)$ in total by the lower count. Bounded degrees and fixed total charge make the number of matched units comparable to $N_\theta$, so the mean is $O(\theta)$. ∎

## 12. Discussion

The leading term is set by the classical triangular density on the sphere [22] and agrees with the best-packing limit for rectifiable sets [23]. Böröczky used Delaunay triangulations and quasiconformal compactness to show that the spherical deficit exceeds a term of order $N^{-3/2}$ by a diverging factor [3, §4]. In the proof of Theorem 1, annular replacement measures the growth of the discrepancy around a charged component. The geodesic-strip construction gives a complementary estimate in which positive and negative curvature contribute different amounts to the coefficient.

Spherical colloidal experiments find that the number of excess dislocations in grain-boundary scars grows linearly in the ratio of sphere radius to lattice spacing [4]. Elastic models describe how the dislocations screen curvature on spheres and tori [24, 25, 26]. In Theorems 2 and 3 the charge counts come from the geometry of the minimizing mesh. The comparison (20) uses integrated strain and allows order-one distortions near individual defects, a feature shared with curvature approximation for Regge metrics [27].

Short-range interaction limits of this kind are studied in [28, 29]. Theil proved triangular crystallization for Lennard–Jones-type particle interactions [30], and Bétermin treated completely monotone interactions on Bravais lattices [31]. For the cutoff studied here the weights are free. The Cohn–Elkies method and the planar certificate provide a sharp lower bound in that setting [8, 32]. The equality cases then follow from the potential at individual lattice sites.

Theorem 1 and the strip construction in Section 9 leave the sharp order of the deficit open. For the spherical energy excess, Proposition B.5 reduces an improved construction to controlling the sum of Delaunay edge departures. The matching in Section 11 gives a length scale for screening. The arrangement of the charged vertices into chains and junctions, and the multiplicity of causal atoms within a microscopic cluster, remain open.

## Appendix A. Interval verification of the planar Fourier minorant

The interval bound $G_1''(s)>1$ for $0\le s\le1$ uses the tabulated coefficients and fixed terms in the planar packing preprint [8, Table 2 and eq. (2.22)]. The enclosure there bounds each sum of absolute coefficient errors by $3\cdot10^{-5}$ with the constant and zero-node coefficients fixed [8, Proposition 3.4]. We use the folded measure representation for both cardinal functions [8, eq. (2.14)]. Run `python -B check_planar_minorant.py` in the manuscript directory to reproduce the calculation with the Python standard library. [Verification program](check_planar_minorant.py)

Put $\eta=2/5$ and $\kappa=b^{-2}=4/3$. The folded integrals for $G_1(s)$ use the two exponential rates and Fourier multiplier

$$
\alpha(t)=-\pi\eta+i\pi t,\qquad
\beta(t)=-\frac{i\pi\kappa}{t+i\eta},\qquad
\ell(t)=\frac{i}{b(t+i\eta)},\qquad 0\le t\le1.
$$

Differentiating twice in $s$ gives the factors $\alpha^2e^{s\alpha}$ and $\ell\beta^2e^{s\beta}$. By (2.13) of the preprint, each error measure on the folded interval has variation less than $36\cdot3\cdot10^{-5}$. On the real interval $|\alpha|^2<12$, $|\beta|<11$, $|\ell|<3$, and both rates have negative real part. The coefficient replacement therefore costs less than $36\cdot3\cdot10^{-5}(12+3\cdot11^2)<1/2$ uniformly in $s\in[0,1]$.

Subdivide each of the six folded pieces into eight equal intervals and integrate the Lagrange basis at sixteen equally spaced nodes in each. The normalized rule is exact through degree fifteen, and its absolute weights sum to less than nine. For the error estimate, extend the integrands analytically in $t$ to the disk of radius $1/24$ about each interval midpoint. The disks avoid the pole at $-i\eta$. There $|\alpha|<5$, $|\beta|<12$ and $|\ell|<4$, with both rates still of negative real part. Rational arithmetic bounds the weighted coefficient sum $\sum_{n\ge0}(|\widetilde c_n|+|\widetilde d_n|)(8/7)^n$ by three for each tabulated folded density. The weight majorizes $e^{-i\pi nt}$ in modulus on the disks. With the sine-product coefficients, this gives a density bound of $1000$ and a bound of $7\cdot10^5$ for the sum of the two second-derivative integrands. Cauchy's estimate, with interval half-length equal to $1/4$ of the disk radius, gives a total quadrature error less than

$$
10(7\cdot10^5)\frac{4^{-16}}{1-1/4}<0.003 .
$$

Include the spectral atoms exactly. Before applying the rates and multiplier, each of the two input measures in the quadrature has total absolute mass less than $9001$. Expand the sum to degree thirty at $s=1/2$. The exponentials along the real Taylor remainder segment have modulus at most one, so the remainder is less than $9001(25+4\cdot144)6^{31}/31!<0.01$.

The implementation uses outward-rounded integer endpoints on a grid of mesh $2^{-112}$, enclosing $\pi$ by Machin's formula with the alternating series and $\sqrt3$ by integer square roots. The exponential arguments have modulus at most six, and the remainder after term sixty-four fits within one grid unit. With $a_j$ the monomial coefficients in $s$, the degree-thirty Bernstein coefficients are $\sum_{j=0}^k a_j\binom{k}{j}/\binom{30}{j}$. The interval calculation bounds each of the thirty-one coefficients strictly above two. The Bernstein basis is nonnegative and sums to one on $[0,1]$, so subtracting the coefficient, quadrature and Taylor errors proves $G_1''>1$ throughout that interval.

## Appendix B. Further estimates on defects and trial energies

### Net charge and the cost of isolated dislocations

Use the local strain $S_\theta(U)$ and the excess $F_\theta$ of Section 7.

**Proposition B.1.** Join charged vertices at geodesic distance at most $s$. For $s=C\sqrt{F_\theta}$ with $C$ sufficiently large, every connected component of diameter less than a fixed $d_0>0$ has zero total charge. If $\chi(M)\ne0$, at least one component of nonzero total charge has diameter at least $d_0$. In particular on the sphere this holds with a joining distance at most $C'\theta^{1/3}$.

More locally, for $L_0\theta\le s\le s_0$ every component of diameter at most $c\min(\sqrt{s},s^2/\theta)$ is neutral, for sufficiently large $L_0$ and small $c,s_0$. Consequently, for each fixed $k$ there exists $L_k$ such that every component with at most $k$ charged vertices at joining distance $L_k\theta$ is exactly neutral. For $s=\theta^{2/3}$ and $\chi(M)\ne0$, a component of nonzero total charge has diameter at least $c\theta^{1/3}$ and contains at least $c\theta^{-1/3}$ vertices.

Place the component of diameter $d<d_0$ in an isothermal chart with fixed margins. Its distance to every other charge exceeds $s$. Convolve the indicator of an $s$-scale neighborhood of the component with a mollifier of radius a small fixed fraction of $s$. Chart distance comparison gives a cutoff equal to one on an inner neighborhood of width comparable to $s$ and supported in an outer neighborhood of width less than $s$. Its Hessian is bounded by $C_0s^{-2}$. For the fixed chart, point motion by $\Phi$ is at most $C_1\sqrt{F_\theta}$. For $s=C\sqrt{F_\theta}$ with $C$ large, the conformal images of the vertices stay in the regions where the cutoff is constant. Equation (20) compares the component charge to smooth curvature of absolute value at most $C_2(d_0+s)^2$ with error at most $C_3 F_\theta/s^2$. Take $d_0$ small and $C$ large so that their sum is below $\pi/3$.

For the local assertion use a chart disk of radius $R$ comparable to $d+s$ rescaled to unit size. In its original units the point motion is at most $CR\sqrt e$ and the comparison error for the cutoff is at most $C eR^2/s^2$. By (21), $eR^2\le C(R^4+R\theta)$. Under the claimed bounds on $d$ and $s$, this gives $C eR^2/s^2$ as small as necessary, while the smooth curvature integral is $O(R^2)$. Quantization proves neutrality in both cases. A component with at most $k$ vertices has diameter at most $(k-1)s$, which satisfies the local criterion for $s=L_k\theta$ with $L_k$ large. The total charge is $2\pi\chi(M)$, so at nonzero Euler characteristic there is a nonneutral component. At $s=\theta^{2/3}$ the local neutrality threshold is $c\theta^{1/3}$. A graph component of that diameter needs at least $1+c\theta^{1/3}/s$ vertices by its connecting paths.

**Proposition B.2.** Suppose that all charged vertices in $B_r(x)$ lie in $B_{r/5}(x)$, for $L_1\theta\le r\le r_0$ with $L_1$ large and $r_0$ small. The cluster has zero total charge, and its equilateral development around the intervening annulus has translation period $B$ in the triangular lattice of side $\theta$. For some coordinate annulus $A_r$ in that collar, with width comparable to $r$,

$$
r|B|\le C\bigl(S_\theta(A_r)+r^4\bigr),
\qquad |B|\le C(\theta+r^3).
$$

In a patch with $|K_g|\ge\kappa_0>0$ the first bound improves to $r|B|\le C S_\theta(A_r)$. If the cluster is a pair with charges $+q$ and $-q$ in units of $\pi/3$ at mutual distance at most $C_0\theta$, and $L_1$ is sufficiently large depending on $C_0$, then $|B|\ge c\theta$.

**Proof.** Neutrality is the isolated-cluster conclusion from (21) and (20). Center isothermal coordinates at $x$, normalize the conformal factor to one at zero, and remove its first-order jet as in the proof of Theorem 9. The annulus with coordinate radii $r/3$ and $2r/3$ then lies in the collar for small $r$. In the coordinate disk $\|g-I\|_\infty\le Cr^2$. The equilateral metric has trivial rotational holonomy on the annulus by neutrality, so the derivative of a developing map is single-valued there. Its period is a translation preserving the triangular lattice. On the rescaled annulus the metric strain relative to $I$ is at most $e'=C(r^{-2}S_\theta(A_r)+r^2)$. Apply geometric rigidity on overlapping sectors and integrate the difference of the developing derivative from its fitted rotation around circuits. This gives $|B|/r\le C\sqrt{e'}$, as in Proposition 8.2. By (21), $e'\le C(r^2+\theta/r)$, which is small under the restrictions on $r$. The cofactor period test in Proposition 8.1 now gives $|B|/r\le C(e'+|B|^2/r^2)\le C'e'$, absorbing the quadratic term. This proves both bounds. In the curved patch the annulus contains a charge-free geodesic disk of radius $c r$. The charge-free strain lower bound used in Theorem 9 gives $S_\theta(A_r)\ge c r^4$ there, which absorbs the coordinate error.

For an isolated pair, a shortest path in the equilateral metric has length $O(\theta)$ by metric comparison, and stays in the isolating disk. Its interior is flat. It develops to a straight segment between distinct points $a,b$, of length equal to the equilateral distance. Their meridians based along this path develop as rotations about $a$ and $b$ with opposite angles of magnitude $\pi q/3$. Their product gives the outer translation, up to the choice of frame and loop orientation, with

$$
|B|=2\sin(\pi q/6)|a-b| .
$$

Since $1\le q\le3$ and $|a-b|\ge\theta$, the minimum possible length $|B|=\theta$ requires $q=1$ and $|a-b|=\theta$. A developed segment of this length joins adjacent lattice points. At departure its ray must be one of the incident mesh edges, since these edges delimit the elementary triangular sectors, so the two vertices are adjacent. Conversely an adjacent degree-five and degree-seven pair has equilateral distance at most $\theta$ along their edge, hence exactly $\theta$ by the bound on the nonzero developed displacement. For a larger cluster split into neutral subclusters in disjoint disks, multiply their based meridians to express the outer Burgers vector as the sum of their periods in one developing frame. In particular at radii $r\le C_1\theta^{1/3}$ the net vector is restricted to a bounded set of multiples in the lattice of side $\theta$. In compact patches of nonvanishing curvature the collar itself forces $r\le C_1\theta^{1/3}$ by the covering bound in Theorem 10, since it contains a charge-free disk of radius $cr$. ∎

**Corollary B.3.** In a patch with $|K_g|\ge\kappa_0>0$, disjoint isolating balls of radii $r_i$ containing exactly one microscopic neutral pair each, as in Proposition B.2, satisfy

$$
\theta\sum_i r_i\le C F_\theta .
$$

Hence at most $C F_\theta/(\theta r)$ pairs are isolated up to radius $r$, for $r/\theta$ large relative to their microscopic separation. When isolation is specified at radius $r$ about one member of each pair, these centers have separation at least $r$, and the radius-$r/3$ balls are disjoint.

Write $N_\theta=\#Z_\theta$. At radii comparable to the mean spacing $N_\theta^{-1/2}$, the fraction in such pairs is at most $CF_\theta/(\theta\sqrt{N_\theta})$. Theorem 3 gives $N_\theta\ge c/\theta$, and $F_\theta\le C\theta^{2/3}$, so the fraction is $O(\theta^{1/6})$. On the sphere this applies globally.

### Area distribution of the two signs

**Proposition B.4.** In any compact patch of nonvanishing curvature, each sign has at least $cR^2\theta^{-2/3}$ vertices in every geodesic disk of radius $C_0\theta^{1/3}\le R\le r_0$ contained in the patch, for sufficiently large $C_0$. If $N_\theta^\pm(B_R)$ is the count for one sign, then the local strain and that count also satisfy

$$
S_\theta(B_R)\bigl(N_\theta^\pm(B_R)+1\bigr)\ge cR^4.
$$

If along a sequence $\theta N_\theta$ is bounded, every weak limit of $\theta\sum_{v\in Z_\theta^\pm}\delta_v$ has support containing the nonzero-curvature region.

In a radius-$R$ disk with $n$ vertices of a specified sign, pack at least $2(n+1)$ disjoint subdisks of radius $c R/\sqrt{n+1}$. At least $n+2$ contain none of that sign. By the proof of Theorem 9, each costs at least a constant times the fourth power of its radius in strain. Summing gives $S_\theta(B_R)(n+1)\ge c R^4$. For $R\ge C_0\theta^{1/3}$ the local comparison after (28) gives $S_\theta(B_R)\le C R^2\theta^{2/3}$. Choosing $C_0$ sufficiently large lets us absorb the additive one in $n+1$ and proves the first bound.

For the support assertion, every nonempty open disk around a nonzero-curvature point contains a closed smaller patch $K$ on which the lower count from Theorem 3 applies in its interior. Weak convergence gives limiting mass at least $\limsup_{\theta\to0}\theta N_\theta^\pm(K)>0$ on the closed patch. Consequently, when $\theta N_\theta$ stays bounded, no fixed finite set of compact rectifiable curves can carry all but a vanishing fraction of the defects of either sign in shrinking neighborhoods. The open curved region contains a disk disjoint from those curves, on which any limiting measure has positive mass.

### A geometric criterion for an improved trial

**Proposition B.5.** On the sphere, let $X$ be any $c_0\theta$-separated point set of covering radius at most $C_0\theta$, with fixed positive constants, and let $E_X$ denote the edges of one of its spherical Delaunay triangulations. For the causal model and the soft model with $p=1$, the equal-weight trial on $X$ gives

$$
\Delta_\theta\le C\left(\theta^2
\sum_{e\in E_X}\big|d_S(e)/\theta-1\big|+\theta^2\right).
$$

The heavy-atom meshes of exact causal minimizers and the comparison meshes of exact $W_1$ minimizers satisfy $\theta^2\sum_{e\in E_X}|d_S(e)/\theta-1|\le C(\Delta_\theta+\theta^2)$. Thus, for fixed separation and covering constants admitting these meshes, the least integrated length departure is comparable to $\Delta_\theta$ for either model, since $\Delta_\theta\ge c\theta$.

**Proof.** The Delaunay circumradii are at most $C_0\theta$ so the triangles have uniform angle bounds by separation, as in Sections 4 and 6. Write $n=\#X\asymp\theta^{-2}$. Comparing the area of each spherical triangle with that of its Euclidean comparison triangle, and the latter with the equilateral triangle of side $\theta$, gives

$$
\big|A-b\theta^2 n\big|
\le C\theta^2\sum_{e\in E_X}|d_S(e)/\theta-1|+C\theta^2 .
$$

Here the area error per face due to curvature is $O(\theta^4)$, and the number of faces is $2n-4$ by Euler's formula. This controls the excess of the normalized diagonal energy of the equal-weight trial.

The off-diagonal contributions of edges of length less than $\theta$ are bounded by twice their normalized length departures for $W_1$. To handle a contributing nonedge of length $d$, take the closed cap with the segment as its diameter. A cap containing only the two endpoints would expose that edge in the spherical convex hull. Hence the cap contains a third site. In normal coordinates at the midpoint, the endpoints are opposite points of the Euclidean radius-$d/2$ disk and the third site lies inside it. Its coordinate distance to at least one endpoint is at most $d/\sqrt{2}$. The spherical exponential map is nonexpanding on this disk, so those sites form a pair of spherical distance at most $d/\sqrt{2}$. Repeat until the pair is an edge. Separation ensures termination in a bounded number of steps, and the final edge has length at most $\theta/\sqrt{2}$ and stays within $O(\theta)$ of the original nonedge pair. The number of pairs assigned to each such edge is uniformly bounded by separation. Thus the sum of all off-diagonal contributions is bounded by $C\sum_e |d_S(e)/\theta-1|$. The causal kernel divided by $\theta^2$ differs multiplicatively from $W_1$ by $1+O(\theta^2)$, and the normalization for equal weights divides the sum of interactions by $\theta^2n^2$. This proves the upper bound. The reverse estimate is the sum of edge-length estimates in Sections 4 and 6, using (27) for the integrated discrepancy. ∎

### Other radial kernels

The leading-order energy and crystallization results, together with the mesh, strain and curvature comparisons based on $W_1\le W_p$, extend to a continuous radial kernel $V$ supported in $[0,1]$ with $V(0)=1$, $V\ge W_1$, and $V(r)<1$ for all sufficiently small $r>0$. The $\Gamma$-liminf follows by comparison with $W_1$. Recovery uses unit-separated triangular sites in the inner coordinate cells with equal masses within each cell and total masses approximating the prescribed density. These separated trials and the local mass replacements use the diagonal and the interaction range. The Fourier bounds use $W_1\le V$, and the rigidity argument on support pairs with zero discrepancy uses the strict local decrease of the self term.

### Flat tori at the linear scale

On a flat torus $\mathbb R^2/\Gamma$ of area $A$, for (1) one has

$$
0\le \min F_{\theta,p}^M-\frac bA=o(\theta)
\quad\text{as }\theta\downarrow0,
$$

uniformly in $0<p\le1$. For $\theta$ below the injectivity radius the lower bound follows by periodizing $f(\cdot/\theta)$, since the periodized cutoff kernel agrees with its torus-distance version. There is equality with $b/A$ exactly when $\Gamma\subset\theta R\Lambda_\triangle$ for some rotation $R$, and all attaining measures are uniform probabilities on translates of $(\theta R\Lambda_\triangle)/\Gamma$. Indeed, the rescaled periodic lift with uniform random phase has intensity $1/A$ and stationary energy $F_{\theta,p}^M/A$, so Proposition 3.1 classifies equality. In complex coordinates with $\omega=e^{i\pi/3}$ and generators $u,v$ of $\Gamma$, such ranges exist exactly when $v/u\in\mathbb Q(\omega)$. In one direction use $u=\theta R a$, $v=\theta R b'$ for $a,b'\in\mathbb Z[\omega]$. Conversely choose $a\ne0$ with $a(v/u)\in\mathbb Z[\omega]$, and use an orientation and scale taking $a$ to $u$. Multiplying $a$ by integers gives arbitrarily small equality scales.

For the upper bound write $(u,v)$ for a basis of $\Gamma$, $\Lambda_\triangle$ for the unit triangular lattice, and $\mathrm{J}$ for rotation by $\pi/2$. Average the pairs $(R^{-1}u/s,R^{-1}v/s)$ modulo $\Lambda_\triangle^2$ over rotations $R$. As $s\downarrow0$ the averages converge to Haar probability on the closure of the image of the real span of $(u,v)$ and $(\mathrm{J}u,\mathrm{J}v)$ in this torus. For each Fourier character annihilating that span the mean is one. Every other character has mean $(2\pi)^{-1}\int e^{i(c\cos t+d\sin t)/s}\,dt$ with $(c,d)\ne(0,0)$, tending to zero by the Riemann–Lebesgue lemma. Thus for each $\varepsilon>0$ and every sufficiently small $s$ there are a rotation $R$ and lattice vectors $a_1,a_2$ with $|sRa_1-u|+|sRa_2-v|\le\varepsilon s$. The linear map $T$ taking $sRa_1,sRa_2$ to $u,v$ satisfies $|T-I|\le C_\Gamma\varepsilon s$. Take $s=\theta(1+C_0\varepsilon\theta)$ with $C_0$ sufficiently large. The shortest vector of $T(sR\Lambda_\triangle)$ is then at least $\theta$, and the lattice contains $\Gamma$. Its quotient by $\Gamma$ gives an equally weighted packing trial with normalized energy $b/A+O_\Gamma(\varepsilon\theta)$ by the covolume formula. Since $\varepsilon$ was arbitrary, this proves the bound for all small $\theta$.

## Data and code availability

The [interval verification program](check_planar_minorant.py) reproduces Appendix A. The [supplement](PAPER_TAMMES_SUPPLEMENT.md) gives the numerical trials, figures, and links to the data and code.

## Use of generative AI

OpenAI Codex assisted with the literature search, proof development and review, manuscript drafting and editing, and computational checks. The author takes full responsibility for the accuracy and integrity of the final manuscript, including the mathematical statements, proofs, numerical results and references.

## References

1. Tammes, P. M. L. On the origin of number and arrangement of the places of exit on the surface of pollen-grains. *Recueil des travaux botaniques néerlandais* **27**(1), 1–84 (1930). [Source](https://natuurtijdschriften.nl/pub/552640/)

2. Fejes, L. Über eine Abschätzung des kürzesten Abstandes zweier Punkte eines auf einer Kugelfläche liegenden Punktsystems. *Jahresbericht der Deutschen Mathematiker-Vereinigung* **53**, 66–68 (1943). [Source](https://geodesic.mathdoc.fr/item/JDM_1943__53_146329/)

3. Böröczky, K. About the error term for best approximation with respect to the Hausdorff related metrics. *Discrete & Computational Geometry* **25**(2), 293–309 (2001). [DOI: 10.1007/s004540010088](https://doi.org/10.1007/s004540010088)

4. Bausch, A. R., Bowick, M. J., Cacciuto, A., Dinsmore, A. D., Hsu, M. F., Nelson, D. R., Nikolaides, M. G., Travesset, A., Weitz, D. A. Grain boundary scars and spherical crystallography. *Science* **299**(5613), 1716–1718 (2003). [DOI: 10.1126/science.1081160](https://doi.org/10.1126/science.1081160)

5. Motzkin, T. S., Straus, E. G. Maxima for graphs and a new proof of a theorem of Turán. *Canadian Journal of Mathematics* **17**, 533–540 (1965). [DOI: 10.4153/CJM-1965-053-6](https://doi.org/10.4153/CJM-1965-053-6)

6. Finster, F., Schiefeneder, D. On the support of minimizers of causal variational principles. *Archive for Rational Mechanics and Analysis* **210**, 321–364 (2013). [DOI: 10.1007/s00205-013-0649-1](https://doi.org/10.1007/s00205-013-0649-1) [Revised preprint](https://arxiv.org/abs/1012.1589v4)

7. Zhang, Q. Finite support for the spherical causal action and the sharp threshold on $S^2$. *Zenodo preprint*, v1.0.0 (2026). [DOI: 10.5281/zenodo.24827691](https://doi.org/10.5281/zenodo.24827691)

8. OpenAI. A sharp Fourier certificate for planar circle packing. *Preprint, OpenAI Math repository* (23 September 2026). [Versioned source](https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/A-sharp-Fourier-certificate-for-planar-circle-packing-September-23-2026/paper.pdf)

9. Friesecke, G., James, R. D., Müller, S. A theorem on geometric rigidity and the derivation of nonlinear plate theory from three-dimensional elasticity. *Communications on Pure and Applied Mathematics* **55**(11), 1461–1506 (2002). [DOI: 10.1002/cpa.10048](https://doi.org/10.1002/cpa.10048)

10. Leibon, G. Random Delaunay triangulations, the Thurston-Andreev theorem, and metric uniformization. *Ph.D. thesis, University of California, San Diego* (1999). [arXiv:math/0011016](https://arxiv.org/abs/math/0011016)

11. Bulavka, D., Nevo, E., Peled, Y. The typical algebraic shifting of graphs and surfaces. *42nd International Symposium on Computational Geometry (SoCG 2026), Leibniz International Proceedings in Informatics* **367**, 25:1–25:15 (2026). [DOI: 10.4230/LIPIcs.SoCG.2026.25](https://doi.org/10.4230/LIPIcs.SoCG.2026.25)

12. von Deylen, S. W., Glickenstein, D., Wardetzky, M. Distortion estimates for barycentric coordinates on Riemannian simplices. *Preprint* (2016). [arXiv:1610.01168](https://arxiv.org/abs/1610.01168)

13. Iwaniec, T., Martin, G. The Beltrami equation. *Memoirs of the American Mathematical Society* **191**(893) (2008). [DOI: 10.1090/memo/0893](https://doi.org/10.1090/memo/0893)

14. Hall, P. On representatives of subsets. *Journal of the London Mathematical Society* **s1-10**(1), 26–30 (1935). [DOI: 10.1112/jlms/s1-10.37.26](https://doi.org/10.1112/jlms/s1-10.37.26)

15. Berline, N., Getzler, E., Vergne, M. Heat kernels and Dirac operators. *Classics in Mathematics, Springer, Berlin and Heidelberg* (2004). [DOI: 10.1007/978-3-642-58088-8](https://doi.org/10.1007/978-3-642-58088-8)

16. Astala, K., Iwaniec, T., Prause, I., Saksman, E. Bilipschitz and quasiconformal rotation, stretching and multifractal spectra. *Publications Mathématiques de l’IHÉS* **121**, 113–154 (2015). [DOI: 10.1007/s10240-014-0065-6](https://doi.org/10.1007/s10240-014-0065-6)

17. Habicht, W., van der Waerden, B. L. Lagerung von Punkten auf der Kugel. *Mathematische Annalen* **123**, 223–234 (1951). [DOI: 10.1007/BF02054950](https://doi.org/10.1007/BF02054950)

18. van der Waerden, B. L. Punkte auf der Kugel. Drei Zusätze. *Mathematische Annalen* **125**, 213–222 (1952). [DOI: 10.1007/BF01343118](https://doi.org/10.1007/BF01343118)

19. Temam, R., Strang, G. Functions of bounded deformation. *Archive for Rational Mechanics and Analysis* **75**(1), 7–21 (1980). [DOI: 10.1007/BF00284617](https://doi.org/10.1007/BF00284617)

20. Friedrich, M. A Korn-Poincaré-type inequality for special functions of bounded deformation. *Preprint* (2015). [arXiv:1503.06755v3](https://arxiv.org/abs/1503.06755v3)

21. Krejčiřík, D. Quantum strips on surfaces. *Journal of Geometry and Physics* **45**(1–2), 203–217 (2003). [DOI: 10.1016/S0393-0440(02)00146-8](https://doi.org/10.1016/S0393-0440(02)00146-8)

22. Fejes Tóth, L. On the densest packing of spherical caps. *American Mathematical Monthly* **56**(5), 330–331 (1949). [DOI: 10.2307/2306047](https://doi.org/10.2307/2306047)

23. Borodachov, S. V., Hardin, D. P., Saff, E. B. Asymptotics of best-packing on rectifiable sets. *Proceedings of the American Mathematical Society* **135**(8), 2369–2380 (2007). [DOI: 10.1090/S0002-9939-07-08975-7](https://doi.org/10.1090/S0002-9939-07-08975-7)

24. Bowick, M. J., Nelson, D. R., Travesset, A. Interacting topological defects on frozen topographies. *Physical Review B* **62**(13), 8738–8751 (2000). [DOI: 10.1103/PhysRevB.62.8738](https://doi.org/10.1103/PhysRevB.62.8738)

25. Travesset, A. Structure of curved crystals in the thermodynamic limit and the perfect screening condition. *Physical Review E* **94**(6), 063001 (2016). [DOI: 10.1103/PhysRevE.94.063001](https://doi.org/10.1103/PhysRevE.94.063001)

26. García-Aguilar, I., Fonda, P., Giomi, L. Dislocation screening in crystals with spherical topology. *Physical Review E* **101**(6), 063005 (2020). [DOI: 10.1103/PhysRevE.101.063005](https://doi.org/10.1103/PhysRevE.101.063005)

27. Gopalakrishnan, J., Neunteufel, M., Schöberl, J., Wardetzky, M. Analysis of curvature approximations via covariant curl and incompatibility for Regge metrics. *SMAI Journal of Computational Mathematics* **9**, 151–195 (2023). [DOI: 10.5802/smai-jcm.98](https://doi.org/10.5802/smai-jcm.98)

28. Hardin, D. P., Saff, E. B., Vlasiuk, O. Asymptotic properties of short-range interaction functionals. *Preprint* (2021). [arXiv:2010.11937v2](https://arxiv.org/abs/2010.11937v2)

29. Bouchitté, G., Mahadevan, R. Asymptotic theory for a general class of short-range interaction functionals. *SIAM Journal on Mathematical Analysis* **56**(6), 7170–7193 (2024). [DOI: 10.1137/23M1623306](https://doi.org/10.1137/23M1623306)

30. Theil, F. A proof of crystallization in two dimensions. *Communications in Mathematical Physics* **262**(1), 209–236 (2006). [DOI: 10.1007/s00220-005-1458-7](https://doi.org/10.1007/s00220-005-1458-7)

31. Bétermin, L. Two-dimensional theta functions and crystallization among Bravais lattices. *SIAM Journal on Mathematical Analysis* **48**(5), 3236–3269 (2016). [DOI: 10.1137/15M101614X](https://doi.org/10.1137/15M101614X)

32. Cohn, H., Elkies, N. New upper bounds on sphere packings I. *Annals of Mathematics* **157**(2), 689–714 (2003). [DOI: 10.4007/annals.2003.157.689](https://doi.org/10.4007/annals.2003.157.689)
