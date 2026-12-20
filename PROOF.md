# Screening for the defining representation of lattice SO(3)

## 1. Statement and attribution

On the nearest-neighbour lattice $\mathbb Z^d$, $d\ge3$, give each unoriented link a variable $U_e\in SO(3)$ with $U_{-e}=U_e^\mathsf T$. Use normalized Haar reference measures and exponent $b\sum_p\operatorname{tr} U_p$, counting each elementary square once. Products follow the path order. Write $w_{r,s}$ for the expectation of one third the trace around a coordinate rectangle of side lengths $r,s$.

**Theorem.** For every $b>0$ there exists a translation-invariant, hypercubic-symmetric, gauge-invariant Gibbs measure with coordinate reflection positivity for which all these rectangles satisfy
$$
  w_{r,s}\ \ge\ \exp[-K_d(b)(r+s)],\qquad
  K_d(b)=C_d
  \begin{cases}
    1+|\log b|,&0<b\le1,\\
    b^{-1/d},& b>1,\ d\ge5,\\
    b^{-1/3},& b>1,\ d=3,4.
  \end{cases}                                                     \tag{1}
$$
Under the common-limit hypothesis in Nissim's Assumption 1.6, (1) holds for **that limit**. In particular it holds for the unique Gibbs measure for all sufficiently small positive $b$. Each measure asserted here satisfies
$$
  0\le V_b(r)=\lim_{s\to\infty}-s^{-1}\log w_{r,s}\le K_d(b).
$$
No interchange of the two large-side limits is required. The theorem does not assert Gibbs uniqueness for general $b$, convergence of arbitrary box sequences, a bound in all Gibbs states, or a continuum limit.

Ron Nissim's manuscript [1], Theorem 1.9, gives a perimeter lower bound for a broader class of representations under Assumption 1.6. Its normalization is $b=2\beta$. We use his line-to-square argument and give a direct single-plaquette endpoint calculation in this representation. The additional results here are the unconditional existence statement via a choice of thermodynamic limit and the decay of the perimeter coefficient at weak coupling. For the latter we adapt the lattice Hodge and two-time argument of the companion work [2]. This is a mathematical argument independent of any Lean files.

**Reading guide.** Sections 2–4 give the state and the endpoint comparison. Sections 5–6 prove a first estimate with the large-$b$ coefficient $C_d b^{-1/(d+4)}$. The five supplements below successively strengthen that estimate with the same hypotheses. The final bounds in (1) are (C1) for $d\ge5$ and (E1) in dimensions three and four. Appendix E uses the earlier local estimates in C, independently of D.

## 2. Choosing a state with the required reflections

Fix the target plane $(1,2)$. For the moment take the last $d-2$ directions periodic of fixed even length $L\ge4$. In each of the first two axes use free intervals $[-M,M+1]$ of $2M+1$ edges. All finite-volume measures use the unmodified Wilson weights on the available squares. We show that every subsequential central limit as $M\to\infty$ is translation invariant, including in these two free directions.

### Transfer and surface estimate

Use the first axis as time. For free lengths $n,m$ in the first two axes write $Z(n,m)$ for the partition function. At fixed $b,d,L$ there is a real $p$ with
$$
 |\log Z(n,m)-(n+1)(m+1)p|\le C(n+m+2).                         \tag{2}
$$
Indeed tile a large square of vertices by disjoint $(n+1)$ by $(m+1)$ vertex sets, with incomplete strips at the outside. Leaving all omitted edge variables under independent Haar measure, the cost in log partition function is at most $3b$ times the number of omitted squares. Dividing by the large square's number of base vertices bounds both upper and lower limiting pressures within $C[(n+1)^{-1}+(m+1)^{-1}]$ of the small box density. Taking both small lengths to infinity first shows equality of the two limiting pressures, then gives (2).

Let $W$ be the square root of the spatial weight on a slice and $T$ the one-step transfer on slice Haar $L^2$, including a factor $W$ on each end. Thus $Z(n,m)=\langle W,T^n W\rangle$. Integration over temporal links gives
$$
 T=W P\Big(\bigotimes_e K_b\Big)W,\qquad
 K_b(U,V)=\exp(b\,\operatorname{tr}UV^\mathsf T),
$$
where $P$ averages slice gauge transformations. The product kernel commutes with $P$ by simultaneous gauge invariance. Its exponential tensor series is positive semidefinite, so $T\ge0$. It has a continuous strictly positive kernel and is compact. A top eigenvector may be taken nonnegative by the Rayleigh principle and has nonzero overlap with $W$. Thus (2) with $n\to\infty$ gives
$$
 \log\|T\|=(m+1)p+O(1).
$$
Write $S=T/\|T\|$. With $m=2M+1$, the function $a(t)=\log\langle W,S^tW\rangle$ for real $t>0$ is convex and nonincreasing by the spectral representation. It is $O(M)$ in absolute value for $M/2\le t\le4M$ by (2) and integer bracketing. Its slopes on $[M,3M]$ are therefore in $[-C,0]$, uniformly in $M$. None of these constants need be uniform in $L$.

### A rigidity lemma

If an entire $D$ satisfies $|D(z)|\le C e^{A|\operatorname{Re}z|}$ and its values at all integers are bounded, it is constant. To see this, the inverse Fourier transform of the bounded function $u\mapsto D(iu)$ is a compactly supported distribution $h$ with $D(z)=\langle h,e^{zx}\rangle$, choosing the Fourier sign accordingly. Indeed for a smooth test supported in $x>A+\delta$ the inverse integral pairs $D(iu)$ against $\int e^{-iux}\varphi(x)\,dx$. Shift the line to $z=R+iu$. Repeated integration by parts bounds the latter factor there by $C_j(1+R)^j(1+|u|)^{-j}e^{-(A+\delta)R}$. Letting $R\to\infty$ gives zero. Similarly $x<-A$ is excluded. Fourier inversion and analytic continuation now give the representation.

Push $h$ forward by $y=e^x$ to a distribution $q$ on a compact subinterval of $(0,\infty)$. For sufficiently large $|w|$ its Cauchy transform is
$$
 \left\langle q,(w-y)^{-1}\right\rangle
   =\sum_{n\ge0}D(n)w^{-n-1}.
$$
The series is analytic for $|w|>1$ and agrees with both the upper and lower transforms there by continuation. Hence the jump across $(1,\infty)$ vanishes. The difference of lower and upper boundary values at heights $\mp\epsilon$, divided by $2\pi i$, is convolution with $\epsilon/[\pi(x^2+\epsilon^2)]$ and tends to $q$ distributionally, by approximation in each derivative on compact tests. Thus $\operatorname{supp}q\subset(0,1]$. Applying the same argument to $D(-z)$ gives $y\ge1$. A distribution supported at a point is a finite sum of derivatives of a delta, so $D$ is a polynomial, necessarily constant.

### Translation invariance and the missing site reflection

For any bounded continuous local observable $F$ in the slab $[-k,k+1]$, denote the insertion in $S^{2k+1}$ by $A_F$. This integrates the full slab with the two end weights halved in the exponent and the same normalization $\|T\|^{-(2k+1)}$. Pointwise kernel domination by $\|F\|_\infty S^{2k+1}$ gives $\|A_F\|\le\|F\|_\infty$. Set $v=S^{M-k}W/\|S^{M-k}W\|$. With the first argument conjugate linear consider
$$
 D_M(z)=\frac{\langle S^{\bar z}v,A_F S^{-z}v\rangle}
                  {\langle v,S^{2k+1}v\rangle}.                   \tag{3}
$$
All powers on $v$ mean combined powers on $W$, with zero on the kernel. This is holomorphic on $|\operatorname{Re}z|<M/5$ for large $M$. The bound on the slopes of $a$ gives $|D_M(z)|\le C_F e^{C|\operatorname{Re}z|}$ there by bounding both vector norms and the denominator. At every fixed integer $j$ it is eventually the expectation of $F$ shifted by $j$. Along any centrally convergent subsequence, compactness of locally bounded holomorphic families yields an entire sublimit obeying the rigidity lemma. Its integer values include all the translated limiting expectations, so these agree. Repeat for the other free axis. The periodic axes have exact translation invariance.

For the coordinate site reflection through time zero consider $F=\bar f\,\theta f$ supported in $[-k,k]$ with $f$ on one side, using the reflected link orientation and taking complex conjugation separately. Now $A_F$ inserts into $S^{2k}$ and is positive semidefinite by splitting at time zero and integrating the shared slice as a Gram form. In (3) replace $S^{-z}$ by $S^{1-z}$, retaining the same denominator. This accounts for the extra step on the right. Exactly the same bounds and integer interpretation hold. The value at $1/2$ is nonnegative, so the constant limit gives site reflection positivity. Finite sums of components give vector or matrix inner products as well.

### The other reflections and the limits

Coordinate bond reflection through $x_i=1/2$ in either free direction is exact. For open paths ending on the cut, we always glue by inserting the links crossing the cut, producing gauge-invariant contractions. They can be evaluated by setting the crossing links to the identity by gauge transformations on this forest, using Haar invariance for the remaining links. Each crossing square then gives the positive kernel $K_b$ on corresponding slice links, and the other weights split into identical reflected halves. This proves positivity and Cauchy–Schwarz for such gluings. Transverse periodic directions have the same property with two opposite seams and also exact site positivity with two fixed slices. We use local tests away from the opposite seam as $L$ grows.

The two diagonals $x_1=x_2$ and $x_1+x_2=1$ are exact symmetries of the free square. Links in the plane are shared. Each square meeting both strict half-spaces consists of a two-edge path and the reverse of its reflected counterpart between the same two fixed vertices. Its weight is $K_b$ applied to the two path products in like orientation. Positive tensor expansion and conditioning on the shared links give reflection positivity. Other squares lie in one closed half-space or in the plane. This argument uses the free pair of axes so the diagonals separate the box.

Local subsequential limits exist by compactness. First take $M\to\infty$ and then an even subsequence $L\to\infty$. Translation invariance translates the available planes. All asserted positivity inequalities pass to limits as local inequalities. The Gibbs specification passes by continuity of each finite-link conditional integral and gauge invariance passes by local changes of variables. Denote such a state by $\mu_{12}$. It has all coordinate reflections and the two kinds of diagonal reflection in the target plane. Under Assumption 1.6 use the actual common limit instead. Every coordinate bond is obtained from the elongated direction of one sequence, every site from another, and each pair of diagonals through the origin from a box elongated in a third direction. Translation invariance supplies all remaining offsets. In that setting all target planes work in the same state.

## 3. A one-square endpoint field and gluing

For $a\in\mathbb R^3$ put $[a]_\times v=a\times v$ and define $\phi(Q)$ by
$$
 [\phi(Q)]_\times=(Q-Q^\mathsf T)/2.
$$
Then $\phi(AQA^\mathsf T)=A\phi(Q)$, $|\phi|\le1$ and $\int |\phi|^2\,dQ=1/2$ by Haar entry orthogonality. Let $\Phi_x^{ij}$ be $\phi$ of the elementary loop based at $x$ with successive steps $i,j,-i,-j$, for positive distinct axes in the indicated order. Put
$$
  g_n=E\,(\Phi_0^{32})^\mathsf T U_{0\to n e_1}\Phi_{ne_1}^{32}
$$
with a straight transporter. We work in $\mu_{12}$ or in the common limit, always using the original symmetric boxes when estimating $g_1$.

**One edge.** Fix the crossing links at the central time bond to the identity as in §2. Write $h$ for the unnormalized density within one half, $J$ for the four links of the endpoint plaquette on the cut slice, and $K_{\rm out}$ for the product of crossing kernels other than those on $J$. It is both positive semidefinite and pointwise positive. The numerator of $g_1$ is the sum over three components of the quadratic forms with half-function $h\Phi^a$ and crossing kernel $K_{\rm out}\prod_{\ell\in J}K_b$. In each of the last four kernels keep the degree-one term. The discarded terms give a nonnegative total by the tensor series.

Write $m_\alpha$ for the product of one entry from each link in $J$ and $\Phi=\sum_\alpha v_\alpha m_\alpha$. Each of the six off-diagonal entries of the plaquette product contributes $3^3$ distinct monomials, each with one coefficient $\pm1/2$. They are distinct even across different endpoint entries because the four directed matrix indices recover the whole chain. Thus $\sum_\alpha |v_\alpha|^2=81/2$. The retained sum is $b^4$ times the sum over $a,\alpha$ of the squared $K_{\rm out}$ seminorms of $\int_J h\Phi^a m_\alpha$. Cauchy–Schwarz with coefficients $v_\alpha^a$ bounds it below by
$$
 \frac{2b^4}{81}\Big\|\int_J h |\Phi|^2\Big\|_{K_{\rm out}}^2.
$$
The denominator is at most $e^{12b}\|\int_J h\|_{K_{\rm out}}^2$. For fixed remaining half-links each link of $J$ meets at most $2d-3$ half-squares, and $\operatorname{tr}Q\in[-1,3]$. Hence $\inf_J h\ge e^{-16b(2d-3)}\sup_J h$. The Haar product around the plaquette is Haar. Using pointwise positivity in the last comparison gives
$$
  g_1\ge c_b=\frac{b^4}{162}e^{-(64d-84)b}.                       \tag{4}
$$
This estimate survives both limits.

**Straight paths and rectangles.** For straight half paths of lengths $i,j\ge0$ with the transverse endpoint field, reflection in $x_1=0$ gives the Gram matrix $(g_{i+j})$ and reflection in $x_1=-1/2$ gives $(g_{i+j+1})$, inserting the crossing connector in the latter. Both are positive semidefinite. Their diagonal and neighbouring minors give $g_n\ge0$ and $g_n^2\le g_{n-1}g_{n+1}$. Since $g_0\le1$ and $g_1>0$, all are positive and $g_n\ge c_b^n$ for $n\ge1$.

For rectangles of fixed height $s$, take the matrix products on paths
$$
 0\to i e_1\to i e_1+s e_2\to s e_2 .
$$
Using normalized Hilbert–Schmidt pairings and the two crossing connectors for bond gluing gives the same two Gram statements for $w_{n,s}$. This works in **every coordinate plane** by coordinate positivity alone. Thus $0\le w_{n,s}\le1$ and $w_{n,s}$ is log convex in $n$ and likewise in $s$. It is nonincreasing in each variable since any strict increase would force positive entries and continued geometric growth, contradicting boundedness. This also covers zeros by the adjacent-minor inequalities.

**Bending and closing.** Here we use the target diagonals following [1, proof of Theorem 1.9]. Put $x=ne_1$, $y=ne_2$, $\lambda=(x\to0\to y)$, $n\ge1$. In the half $x_1\ge x_2$ use $f=U_{0\to x}\Phi_x^{32}$ and $h=\Phi_0^{31}$. Both whole plaquettes lie there because $n\ge1$. Reflection across $x_1=x_2$ exchanges $1,2$ preserving the order of the directed loops. The cross pairing is $g_n$, the self-pairing of $h$ is at most one and that of $f$ is $A=E(\Phi_x^{32})^\mathsf T U_\lambda\Phi_y^{31}$. Hence $A\ge g_n^2$.

Next reflect across $x_1+x_2=n$. The path $\lambda$ lies on the lower side and both endpoint plaquettes lie on the upper side. Pair the matrix $U_\lambda$ with the reflection of $\Phi_x^{32}(\Phi_y^{31})^\mathsf T$ in the unnormalized Hilbert–Schmidt product. The cross pairing is $A$, and the self-pairings are $3w_{n,n}$ and a number at most one, respectively. Therefore
$$
  w_{r,s}\ge w_{n,n}\ge \tfrac13 g_n^4,\qquad n=\max(r,s).         \tag{5}
$$
For the unconditional construction average $\mu_{12}$ over all signed coordinate permutations. Such a mixture is still a translation-invariant gauge-invariant Gibbs measure with coordinate positivity. At least a proportion $\binom d2^{-1}$ of its summands obey (5) for any fixed rectangle, and the rest are nonnegative by the coordinate argument. This proves the theorem with $K_d(b)=C_d(1+b+|\log b|)$ by (4), including the desired small-$b$ range. To prove (1) for large $b$ we will use a different estimate for $g_n$ and treat short rectangles in all summands directly.

## 4. Uniform small-plaquette moments

In any of the states used above put $D_p=3-\operatorname{tr}U_p$. For $b\ge1$ we claim
$$
 E e^{bD_p/2}\le C_d,\qquad
 \|U_p-I\|_{L^q}\le C_{d,q}/\sqrt b                                  \tag{6}
$$
for any fixed finite $q\ge1$, using the Frobenius norm for matrices. The second assertion follows from $\|U_p-I\|_{\rm F}^2=2D_p$.

For $N$ a power of two, start with a single factor $e^{bD_p/2}$ and repeatedly apply coordinate site positivity to a product $f$ and the constant one. This gives $(E f)^2\le E[f\,\theta f]$. In each of the two plane directions extend by reflecting about the terminal site coordinate, doubling the covered length. In each transverse direction reflect the positions initially at zero about $1,3,7,\ldots$, giving positions $0,2,\ldots,2N-2$. A reflected trace is unchanged by a change of base vertex or orientation. The result is
$$
 (E e^{bD_p/2})^{N^d}\le E\!\prod_{p'\in\mathcal A}e^{bD_{p'}/2}
$$
for $N^d$ distinct plaquettes in a box of side lengths at most $2N$. Enlarge to a cube of $2N$ edges per side. Condition on all links other than those with both endpoints in the cube. Boundary interactions affect a conditional ratio by at most $e^{C_dbN^{d-1}}$. Since $D\ge0$, the right side is bounded by this factor times $Z^{\rm free}_{b/2}/Z^{\rm free}_b$, using the exponent $-b\sum D_p$ for these partition functions.

For a cube of $V$ vertices the free partition function in the denominator is at least
$$
 e^{-C_d V}(c b^{-3/2})^{(d-1)V+O_d(N^{d-1})}.
$$
Fix a spanning tree to the identity and restrict every remaining independent Haar link to a ball of radius $b^{-1/2}$ at the identity. The local Haar volume has the asserted lower bound by smooth coordinates in dimension three. Each square then has $bD_p=O(1)$. For the numerator discard all squares except those containing the first direction. Fix all links in that direction to the identity, a forest. The other links form independent open chains of paired consecutive links with weight $\exp[-(b/2)(3-\operatorname{tr}UV^\mathsf T)]$. Integrating from an end gives at most $C b^{-3/2}$ per step by the same coordinates and compactness away from identity. The number of steps is again $(d-1)V+O_d(N^{d-1})$. Taking $N^d$-th roots and letting $N\to\infty$ first for fixed $b$ proves (6) uniformly.

For any rectangle with $r,s\le n$ the boundary product is a product of $rs$ conjugated elementary loops or their inverses. This follows by moving one edge path to the opposite edge path one face at a time. Telescoping with orthogonal multipliers and using (6) gives in every summand
$$
  1-w_{r,s}\le C_d n^4/b.                                           \tag{7}
$$

## 5. An estimate at two times

We give the details for a vector endpoint, with no subtraction of a scalar covariance. Write $\delta=(2b)^{-1/2}$. Use the lattice coboundary $\mathrm d$ on cochains indexed by increasing coordinate lists at a base vertex, with $\mathrm d^*$ its counting-measure adjoint. Reversing the orientation changes the sign. Color is an extra three-dimensional real vector index.

### Ordered frames and the two linear identities

From the origin to $v$ follow axes $1,\ldots,d$ in order, allowing negative steps. Let $H_v$ be this path product. On a directed edge and a square based at $v$ write
$$
 V_{vw}=H_v U_{vw} H_w^\mathsf T,\qquad
 Q_p=H_v U_p H_v^\mathsf T,\qquad F_p=\delta^{-1}\phi(Q_p).
$$
The path tree has $V=I$ on its edges. By (6), for $r_v=1+|v|_1$,
$$
 \|F_p\|_q\le C_q,\qquad \|V_{vw}-I\|_q\le C_q\delta r_v .          \tag{8}
$$
Indeed the extra step $v\to w$ can be commuted back through all later coordinate segments, introducing at most $|v|_1$ conjugated faces, and steps on the same line concatenate or cancel. All norms below are in the Gibbs measure and constants can depend on $d$.

The two chains of adjacent interchanges of a three-step word $123$ to $321$ through $213,231$ and $132,312$, respectively, give the same ratio of initial and final transporters. In their products of three faces each face is conjugated by a prefix of at most two $V$ edges. To first order the difference of the two sums is the oriented boundary of the cube, up to an overall sign. Indeed the first chain interchanges $12$ at the base, $13$ at displacement $e_2$, $23$ at the base and the other interchanges $23$ at the base after displacement $e_1$, $13$ at the base, $12$ at displacement $e_3$. Expanding the two products in increments from identity, all cross terms are $O_q(\delta^2)$ by (6). Dropping prefix conjugations costs $O_q(\delta^2 r_v)$ by (8). Taking the skew part and dividing by $\delta$ shows for each oriented cube $c$ at $v$
$$
 \|(\mathrm d F)_c\|_q\le C_q\delta r_v.                            \tag{9}
$$
The argument uses the three axes of the cube, relabelled here as $1,2,3$.

For a positive edge $e=(v,w)$ and unit color $a$, vary that edge by the vector field
$$
 Y U_e=H_v^\mathsf T[a]_\times H_v U_e .
$$
If the path to $v$ contains $e$ unoriented, it ends by traversing it backwards, so the derivative is right multiplication by an independent generator. Otherwise it is left multiplication by an independent generator. Both have zero Haar divergence. For a face traversing $e$, write $\epsilon_{pe}=\mathrm d_{pe}$ and use the insertion prefix $B_{pe}$ in $V$ variables up to the start of the step for forward traversal, through the step for backward traversal. Its length is at most four. Differentiating the trace and using $-\operatorname{tr}([u]_\times Q)=2u\cdot\phi(Q)$ gives
$$
 \delta b\,Y\sum_{p\ni e}D_p
   =\sum_{p\ni e}\epsilon_{pe}(B_{pe}a)\cdot F_p
   =a\cdot(\mathrm d^*F)_e+O_q(\delta r_v).                         \tag{10}
$$
Further, $\delta Y F_p=\epsilon_{pe}a+O_q(\delta r_v)$ uniformly over *all* $p$. For an incident step differentiate the face product with the indicated prefix, replacing the prefix and $Q_p$ by identity with error bounded by (6), (8). A derivative of either base frame gives a commutator with $Q_p-I$, with norm at most $2\|Q_p-I\|_{\rm F}$ since a path contains the edge at most once. This also handles nonincident squares. Consequently, for a real linear form $P(F)$ with coefficient absolute sum at most a fixed constant, conditional Haar integration by parts yields for a color basis vector $a$
$$
 E[(\mathrm d^*F)_e^a P]
   =\sum_p\epsilon_{pe}\,\partial_{F_p^a}P+O(\delta r_v).           \tag{11}
$$
One first takes a finite sum and then uses (8) and the uniform derivative error to pass to the limit.

### Separating the low frequencies

Put $\omega_j=2-2\cos k_j$, $D(k)=\sum_j\omega_j$, and $\Pi=\mathrm d\mathrm d^*/D$ on two-forms off $k=0$. Indeed the Fourier symbol of $\mathrm d$ is exterior multiplication by $(e^{ik_j}-1)_j$, so $\mathrm d\mathrm d^*+\mathrm d^*\mathrm d=D I$ and $\Pi$ is an orthogonal projection. Both operators act componentwise in color. Take an even real smooth cutoff $\chi$ on $\mathbb R^d$, between zero and one, equal to one for $|k|\le1/2$ and supported in $|k|\le1$. For a dyadic $R\ge1$ denote by $S,G$ the scalar convolutions with multipliers $\chi(Rk)$ and $(1-\chi(Rk))/D(k)$, setting the latter to zero at zero. Then
$$
 \|S\|_{\ell^1}\le C,\qquad
 \|\nabla G\|_{\ell^1}\le CR,\qquad
 \sum_x |x|_1|\nabla G(x)|\le C R^2,                              \tag{12}
$$
with a first forward or backward difference and norms of the kernels. For example decompose the numerator of $G$ into $1-\chi(k)$ and $\chi(Lk)-\chi(2Lk)$ for dyadic $1\le L<R$. After rescaling $u=Lk$ on each annulus, all fixed derivatives of the difference multiplier divided by $D$ and multiplied by $e^{\pm ik_j}-1$ are bounded by $C_j L$. This follows from $L^2D(u/L)$ being smooth with uniform derivative bounds and bounded below there. Fourier inversion and integration by parts bound that kernel by $C L^{1-d}(1+|x|_1/L)^{-d-3}$. The fixed term is smooth, and the same argument for $S$ gives $C R^{-d}(1+|x|_1/R)^{-d-3}$. Summation proves (12).

Write $H=SF$ for the low-frequency two-form, distinct from the path matrices $H_v$, and $X=F-H$. The exact identity
$$
 X=\mathrm dG\mathrm d^* F+\mathrm d^*G\mathrm d F
$$
holds with convergent sums in each finite $L^q$ by (8).

### A second integration by parts in the same color

Write $L_e=\delta Y_e$ using the same fixed unit color $a$ throughout, and
$$
 \sigma_e=L_e b\sum_{p\ni e}D_p-a\cdot(\mathrm d^* F)_e
       =\sum_{p\ni e}\epsilon_{pe}(B_{pe}a-a)\cdot F_p .
$$
The following estimates hold uniformly over all positive edges $h$.
$$
 \begin{aligned}
 |L_h F_p^a-\epsilon_{ph}|&=O_q(\delta^2 r_v^2),\\
 L_h(\mathrm d F)_c^a&=O_q(\delta^2 r_v^2),\\
 L_h\sigma_e&=O_q(\delta^2 r_v^2).
 \end{aligned}                                                       \tag{11a}
$$
Here $v$ is the base of the cell on the left, and superscript $a$ denotes scalar projection. We give the verification since the extra power of $\delta$ matters.

Let $\tau_h(z)\in\{0,\pm1\}$ be signed incidence of $h$ in the ordered path to $z$. Every prefix is an ordered path and every tree edge has $V=I$, so $L_h H_z=\delta\tau_h(z)[a]_\times H_z$, also for negative steps. The resulting base-frame rotation contributes exactly zero to $L_h F_p^a$. On an incident step the other term, after removing $\epsilon_{ph}$, is
$$
 a\cdot\phi([u]_\times Q_p)=\tfrac12 a\cdot[(\operatorname{tr}Q_p)I-Q_p]u,
 \qquad u=B_{ph}a ,
$$
where $\phi$ is extended linearly to matrices. Here $a\cdot u-1=-|u-a|^2/2$, $a\cdot(Q_p-I)a=-|(Q_p-I)a|^2/2$, and $\operatorname{tr}Q_p-3=-\|Q_p-I\|_{\rm F}^2/2$. The remaining mixed term is bounded by $\|Q_p-I\|_{\rm F}|u-a|$. This proves the first line by (6), (8). The second line follows directly by $\mathrm d^2=0$ on the elementary cochain supported at $h$.

For the third, differentiating the edge $V_{zw}$ gives
$$
 L_h V_{zw}=\delta\left((\tau_h(z)+{\bf1}_{h=(z,w)})[a]_\times V_{zw}
                  -\tau_h(w)V_{zw}[a]_\times\right)
$$
for positive orientation, with transposed formula in reverse. Therefore $L_h(B_{pe}a)=O_q(\delta^2 r_v)$, since after replacing all prefix $V$ matrices by identity each differentiated term acts on $a$ by a multiple of $[a]_\times$. In the product $(B_{pe}a-a)\cdot L_h F_p$, the leading part $\epsilon_{ph}a$ also costs only $O_q(\delta^2 r_v^2)$ by orthogonality. Use the full vector derivative bound after (10) for the error. This proves (11a).

For a face index $i$ in the ball of radius $R$ put
$$
 \mathcal L_i=\sum_e (\mathrm d G)_{ie} L_e,\qquad
 u_i=-(\mathrm d G\sigma)_i+(\mathrm d^*G\,\mathrm d F^a)_i .
$$
By (9)–(12), with $L_h$ and $\mathcal L_j$ always in color $a$,
$$
 \|u_i\|_q\le C_q\delta R^2,\qquad
 \|L_hu_i\|_q\le C_q\delta^2 R^3,\qquad
 \|\mathcal L_j u_i\|_q\le C_q\delta^2 R^4.                          \tag{11b}
$$
The second bound uses $\sum_x|x|_1^2|\nabla G(x)|\le CR^3$ from the same annular estimate in (12). The exact integration rule is
$$
 E[X_i^a P]=E[\mathcal L_i P]+E[u_i P].
$$
All uses with convolutions or errors as tests follow by truncation from Haar integration on individual links. For fixed $R,b$ the kernels have summable moments of every order, and all estimates above hold uniformly in the differentiating edge.

For $P=F_j^a$ or $P=H_j^a$, the first line of (11a) implies
$$
 E[\mathcal L_i P]=[(I-S)\Pi P']_i+O(\delta^2R^3)
$$
when $i,j$ have bases within distance $R$. Indeed the coefficient sum weighted by $r^2$ is at most $CR^2$ by the scaled kernel bound on $S$, and $\mathrm d G$ has absolute sum $O(R)$. Now write $F_i^a F_j^a=X_i^a F_j^a+H_i^a X_j^a+H_i^a H_j^a$ and use the rule again on $E[u_i X_j^a]$. This gives
$$
 \begin{aligned}
 E[F_i^a F_j^a]={}&[(I-S^2)\Pi]_{ij}+E[H_i^a H_j^a]\\
 &+E[u_iH_j^a+u_jH_i^a]+O(\delta^2R^4).                           \end{aligned}\tag{13}
$$
In fact $E[u_i X_j^a]=E[\mathcal L_j u_i]+E[u_i u_j]$, both bounded by (11b). This replacement improves the uniform error and keeps both low-frequency cross terms visible.

### Keeping the low-frequency contribution positive

For the spatial orientation $32$ write $H(n)$ for the three-color value at $ne_1$, and $B(n)=E[H(0)\cdot H(n)]$. Ordered paths started at $je_1$ and the segment from $0$ to $je_1$ concatenate to the paths from zero, because time comes first. Consequently a common time shift of all $F$ indices gives the $F$ field of the shifted configuration rotated by the same orthogonal matrix at every index. This also holds for $H$ by scalar convolution. The matrix need not be independent. Translation invariance thus gives $E[H(i)\cdot H(j)]=B(j-i)$. In particular $B$ is real even and positive definite.

Its finite positive spectral measure on the circle is supported in $|\theta|\le1/R$. Indeed if $\varphi(\theta)=\sum_m c_m e^{im\theta}$ is smooth and vanishes on this arc, then for each $v$
$$
 \sum_m c_m S(me_1-v)=\int e^{-ik\cdot v}\varphi(k_1)\chi(Rk)
             \,\frac{d^d k}{(2\pi)^d}=0.
$$
Thus $\sum_m c_m H(m)=0$ in $L^2$ by (8), (12). Pairing with $H(0)$ proves the support statement using the trigonometric moment theorem. Therefore
$$
  \tfrac12 B(0)\le B(n)\le B(0)\qquad (0\le n\le R),              \tag{14}
$$
since $\cos 1>1/2$.

As the paths to $ne_1$ are straight, taking the color trace in (13) gives
$$
  \begin{gathered} 2b\,g_n=3K_R(n)+B(n)+O(\delta R^2\sqrt{B(0)}+\delta^2R^4),\\
  K_R(n)=\int e^{ink_1}(1-\chi(Rk)^2)
         \frac{\omega_2+\omega_3}{D(k)}\,\frac{d^dk}{(2\pi)^d}.\end{gathered}
                                                                    \tag{15}
$$
The error uses (11b), Cauchy–Schwarz and stationarity of the low-frequency second moments. Reversing the two positive axes in the square negates both field values. Let $K(n)$ be the same integral without the cutoff. Then
$$
 |K_R(n)-K(n)|\le C R^{-d},\qquad c n^{-d}\le K(n)\le C n^{-d}
 \quad(n\ge1).
$$
The first bound is by support. For the second, put $\cosh u=1+\sum_{j>1}\omega_j/2$. The $k_1$ integral of $e^{ink_1}/D$ is $e^{-nu}/(2\sinh u)$ by summing the geometric Fourier series. Both $u$ and $\sinh u$ are comparable on this spatial frequency cube to the spatial radius $\rho$. The numerator is comparable to $k_2^2+k_3^2$. Integrate radially for the upper bound and integrate over $1/(2n)\le\rho\le1/n$ for the lower bound.

Choose $M\ge4$ large depending only on dimension, take the least dyadic $R\ge MN$ and use this same $R$ for $n=N,2N$. The cutoff error can be made smaller than half the uncut lower bound at both times. For $1\le N\le c_0 b^{1/(d+4)}$ with $c_0$ sufficiently small, $\delta^2 R^4\le 8 M^4 c_0^{d+4}N^{-d}$. Apply Young's inequality to bound the error in (15) by $B(0)/4+C_d\delta^2R^4$. The former is absorbed by (14), and the latter by the kernel lower bound. We have proved
$$
 2b\,g_n\asymp N^{-d}+B(0)\quad(n=N,2N),\qquad
 g_{2N}/g_N\ge c>0.                                                 \tag{16}
$$
Keeping the same positive contribution at both times avoids a logarithmic loss from the small amplitude of the endpoint field.

## 6. From the ratio to the perimeter coefficient

Take $N=\lfloor c_0 b^{1/(d+4)}\rfloor$ for sufficiently large $b$. By log convexity, the average slope of $\log g_n$ from $N$ to $2N$ is a lower bound for later slopes. Thus (16) gives, for $n\ge2N$,
$$
 g_n\ge c b^{-1}N^{-d}\exp(-C n/N).
$$
For $n=\max(r,s)\ge N\log b$, use (5) and retain at least the fraction $\binom d2^{-1}$ in the symmetrized state. The logarithm of the full prefactor costs at most $C_d(1+\log b+\log N)$, bounded by $C_d n/N$. This proves the first estimate for these rectangles in either construction.

For $n\le N\log b$, (7) holds uniformly in all summands. Here $N^4(\log b)^4/b\to0$, so for large $b$ we have $-\log w_{r,s}\le C n^4/b\le C' n/N$. In particular the small rectangles require no division by the number of target planes. The bounded range of remaining $b\ge1$ is covered by (4)–(5) after increasing $C_d$. This proves the first estimate. Log convexity in $s$, $w_{r,0}=1$, and positivity imply that $-s^{-1}\log w_{r,s}$ is nonincreasing to a nonnegative limit, at most the available perimeter coefficient.

For completeness the small-$b$ uniqueness used in §1 also follows from single-link contraction. Each link conditional density relative to Haar is between $e^{-8b(d-1)}$ and $e^{8b(d-1)}$ since its exponent oscillates by at most $8b(d-1)$. It depends on at most $6(d-1)$ neighbouring links. Thus the sum of total variation influences is at most $\alpha=6(d-1)(1-e^{-8b(d-1)})<1$ for small $b$. In a finite region compare two Gibbs laws with different exterior links by coupled uniform random single-link updates using maximal couplings. Start with the two correct marginals. The Cesàro averages of disagreement probabilities in a converging subsequence satisfy $p_e\le\sum_{f\sim e}(1-e^{-8b(d-1)})p_f$ inside, with exterior probabilities bounded by one, by telescoping the expected update. Iterating to distance $k$ from the exterior bounds the interior probability by $\alpha^k$. A union bound controls every fixed local observable uniformly in the exterior. The Gibbs equations give uniqueness, and all free-box subsequential limits satisfy them. Hence the common limit exists for every sufficiently small positive coupling, with no exceptional set.

# Supplement A. A reflection estimate for the slow field

We first improve the large-$b$ estimate of §6 to
$$
 K_d(b)= C_d b^{-1/(d+2)}.                                          \tag{A1}
$$
The Gibbs states and hypotheses are unchanged. In dimension four this is a one-sixth power. The observable throughout is a defining-representation Wilson loop for $SO(3)$. The separate work on the $SU(2)$ scalar plaquette mass suggested using site reflection on an electric field to estimate its low frequencies. Here the temporal smoothing used in that step has compact support only in time. A second integration in the ordered frame controls an error that is linear in a transported plaquette field with a random coefficient.

## 1. Kernels and notation

Use the notation of §§4–5 of the paper with $\delta=(2b)^{-1/2}$. Throughout let $R\ge2$ be dyadic and assume
$$
  \delta R^{(d+2)/2}\le1 .
$$
Constants may depend on $d$, fixed smooth cutoffs and a fixed moment exponent $q<\infty$. Use any ordering of the positive axes to define the path frames, initially with a specified time axis first. Fix an even smooth function $\chi$ on the real line, between zero and one, equal to one on $[-1/2,1/2]$, supported on $[-1,1]$. Use in the paper's (12) the multiplier
$$
 \widehat S(k)=\prod_{j=1}^d\chi(Rk_j),\qquad
 \widehat G(k)=(1-\widehat S(k))/D(k).
$$
The same dyadic annular argument applies with a cubical cutoff, since each annulus stays a comparable distance from zero. Write $H=SF$, $X=F-H$, distinguishing the field $H$ from path matrices. For each fixed large $A$ use the majorant
$$
 \rho(x)=(1+|x|)^{1-d}(1+|x|/R)^{-A},\qquad \lambda_x=1+|x|/R .
$$
Lengths here are in $\ell^1$. Each first difference of $G$, including bounded shifts, is bounded by $C_A\rho$ by summing the annular estimates in (12) with sufficiently many integrations by parts. Likewise $|S(x)|\le C_A R^{-d}\lambda_x^{-A}$. We always choose the exponent of decay large enough for any fixed polynomial weights being summed. In particular, for every fixed $k\ge0$,
$$
 \sum_x \lambda_x^k\rho(x)\le C_k R,\quad
 \sum_x \lambda_x^k\rho(x)^2\le C_k,\quad
 \sup_{\ell}\sum_{h\in\ell}\rho(x-h)\le C                          \tag{A2}
$$
for every lattice axis line $\ell$. The last bound uses $d\ge3$. We will also need
$$
 \sup_\ell\sum_y \rho(x-y)\sum_{h\in\ell}\rho(y-h)
          \le C(1+\log R).                                          \tag{A3}
$$
Indeed convolution of two copies of $(1+|x|)^{1-d}$ is bounded by $C(1+|x|)^{2-d}$. Split a convolution at separation $r$ into the two balls of radius $r/2$, the region outside the balls within distance $2r$ of the first center, and dyadic shells beyond. The two balls contribute at most $C(1+r)^{1-d}(1+r)$ each, and the shell sums are geometric for $d>2$. The two cutoff weights retain a factor $(1+r/R)^{-A}$ by the triangle inequality. Summing along the line proves (A3), also with each $\rho$ multiplied by any fixed power of its own $\lambda$ if $A$ is increased.

Use an index $i$ for an oriented face, $x_i$ for its base and $a$ for a unit color. The differential operator $\mathcal L_{i,a}$ and the remainder $u_i^a$ of the paper's (11b) satisfy
$$
 E[X_i^a P]=E[\mathcal L_{i,a}P]+E[u_i^aP],
 \quad \mathcal L_{i,a}=\sum_e(\mathrm dG)_{ie} L_e^a,\quad
 \|u_i^a\|_q\le C_q\delta R^2\lambda_{x_i}.                         \tag{A4}
$$
The last inequality now allows arbitrary centers by (9), (10), (A2). Both the notation $L_e^a=\delta Y_e^a$ and the derivatives below use real colors. In the same color, $L_e^a F_j^a$ is zero unless $e$ is incident on $j$, and is bounded by a universal constant deterministically. Indeed the derivative of the base frame acts by a rotation around $a$ and has zero component along $a$, as in (11a). Thus
$$
 |\mathcal L_{i,a}F_j^a|\le C\rho(x_i-x_j).                          \tag{A5}
$$
The same bound for $X_j^a$ holds with $\rho$ replaced by $\rho+\rho*|S|$. All sums below follow by truncating the fields and the variations. For fixed $R,b$ the deterministic weights decay faster than any inverse power, and the single-link derivatives are bounded by constants times polynomial functions of the path lengths.

## 2. A preliminary bound on the slow field

We claim that in every ordered frame rooted at zero, for every orientation and every finite $q$,
$$
 \|H_i\|_q\le C_q R^{-1/2}\lambda_{x_i}^{2}.                        \tag{A6}
$$

First take an electric orientation, with the first step of the square along the first axis of the ordering. Call that time. Let $\alpha>0$ be a small fixed constant. We can assume $R$ sufficiently large depending on $\alpha$ since the finitely many other scales are covered by (8). Let $j=\lfloor\alpha R\rfloor\ge1$. Use a real nonnegative even time kernel $J$ of total mass one supported in $[-j,j]$, of supremum $O_\alpha(R^{-1})$, for example the uniform distribution there. Take the spatial multiplier $\prod_{l\ne1}\chi(Rk_l/2)$, equal to one on the spatial support of $\widehat S$. Its product with the time kernel is denoted by $P$. Then $\|P\|_1\le C$, $\|P\|_\infty\le C_\alpha R^{-d}$ and $PH=J*_{\rm time}H$.

For $|n|\le 4j+2$, denote the electric field $(PF)$ at time $n$ on the time axis by $W_n$. The high-frequency portion $(PX)_n$ has
$$
 \|(PX)_n\|_q\le C_{q,\alpha}(R^{(1-d)/2}+\delta R^2).              \tag{A7}
$$
For a color component $Z=(PX)_n^a$ and even $q\ge2$, apply (A4) with test $Z^{q-1}$ and sum the outer weights. The derivative term costs at most $C_{q,\alpha} R^{1-d}\|Z\|_q^{q-2}$ by (A5), the supremum of $P$, and $\|\rho+\rho*|S|\|_1\le CR$. The remainder costs at most $C_{q,\alpha}\delta R^2\|Z\|_q^{q-1}$. This gives (A7), and the other moments follow by increasing $q$.

Write $T=\|H(0)\|_q$ in this orientation. The time-first frame ensures $\|H(n)\|_q=T$ on the entire time axis as in the paper. Also
$$
 \|H(n+m)-H(n)\|_q\le C |m|T/R .
$$
To see this convolve in time with a smooth multiplier equal to one on $[-1/R,1/R]$ and zero outside $[-2/R,2/R]$. The result is $H$ exactly by the multiplier support. The first difference of the convolution kernel has absolute sum $O(1/R)$ by rescaling and integration by parts. Consequently, for $m=2j$ and $m'=-2j-1$,
$$
 \|W_m-H(0)\|_q+\|W_{m'}-H(0)\|_q
     \le C\alpha T+C_{q,\alpha}(R^{(1-d)/2}+\delta R^2)=:\varepsilon .
                                                                    \tag{A8}
$$
Here $PH$ involves only the temporal kernel, so the coefficient of $\alpha T$ is independent of $\alpha$.

Reflect about time zero. Every path and square entering $W_m$ is supported in the nonnegative half-space, including all spatial tails of the convolution. The reflected variable obeys
$$
 \|\theta W_m+W_{m'}\|_q\le C_q\delta R.                           \tag{A9}
$$
Indeed reflection takes an electric square at $(s,x)$ first going forward in time to the square at $(-s,x)$ first going backwards. The latter loop is the inverse of the positive electric square based at $(-s-1,x)$ conjugated by the single backward temporal link. The reflected frame path is the prescribed path to $(-s,x)$. Hence the reflected field is minus the positive field at $(-s-1,x)$ rotated by the corresponding backward $V$ link. Its difference from the negative field costs $C_q\delta(1+|s|+|x|)$ by (8) and Hölder. The time weights pair by evenness of $J$, and summing the spatial tail gives (A9).

For even $q\ge2$ put $f(z)=|z|^{q/2-1}z$, with $f(0)=0$. Site reflection positivity gives $E[f(W_m)\cdot f(\theta W_m)]\ge0$. This holds first with spatial truncation and then by convergence in $L^q$. The inequality
$$
 |f(x)-f(y)|\le C_q(|x|+|y|)^{q/2-1}|x-y|
$$
and (A8)–(A9) imply
$$
 T^q\le C_q(T+\varepsilon+C_q\delta R)^{q-1}(\varepsilon+C_q\delta R)
$$
by comparing to $E[f(H(0))\cdot f(-H(0))]=-T^q$. It follows that $T\le C_q(\varepsilon+C_q\delta R)$. Choose $\alpha$ sufficiently small for this fixed $q$ to absorb the $T$ term in (A8). Thus $T\le C_q(R^{(1-d)/2}+\delta R^2)\le C_q R^{-1/2}$.

Finally, for any face centered at base $z$ and either spatial or electric, choose an ordering starting in one of its two axes, rooted at $z$. The above bound at the root applies by translation invariance and site positivity in that axis. Express its $H$ at $z$ in the original frame by the common rotation of the original path to $z$. At each $y$ entering this convolution the remaining difference is a rotation given by the product of original $V$ links along the new ordered path from $z$ to $y$. Its distance to identity is bounded in $L^{2q}$ by
$$
 C_q\delta |y-z|(1+|z|+|y-z|)
$$
by telescoping and (8). Multiplication by $F_y$ and summation with $|S(z-y)|$ cost at most $C_q\delta R^2\lambda_z$. This proves (A6), also for reversed orientation by a change of sign.

## 3. A square-root estimate along a strip

For a positive edge $e$ based at $z$ the improved estimate is
$$
 \|V_e-I\|_q\le C_q\delta\sqrt R\,\lambda_z^4.                       \tag{A10}
$$
Take the axes in order $1,\ldots,d$ and let $e$ have direction $i$. Starting with all coordinates after $i$ equal to zero, add the later coordinates $z_l$ one at a time in increasing order of $l$. At a base $y$ with coordinates after $l$ zero, the two $l$-edges of the $il$ face are tree edges and
$$
 Q_{il}(y)=V_i(y)V_i(y+e_l)^\mathsf T.
$$
Thus moving forward one step replaces the $i$-link by $Q_{il}(y)^\mathsf T V_i(y)$ and moving backward uses left multiplication by the corresponding $Q_{il}$. The initial $i$-link is a tree edge. Expanding each increment gives
$$
 V_e-I=\delta\Big[\sum_{p\in\mathcal T_e}\epsilon_p F_p\Big]_\times
                +O_q(\delta^2(1+|z|)^2)
$$
with oriented unit signs and a set of at most $d-1$ axis strips of total length at most $|z|$. Indeed the symmetric part of $Q-I$ is $-(Q-I)^\mathsf T(Q-I)/2$, and each cross term with the current link increment costs $C_q\delta^2(1+|z|)$ by (6), (8). The low-frequency sum of fields costs $C_q\sqrt R\,\lambda_z^3$ by (A6).

For the high-frequency sum in a single color let $Z=\sum_{p\in\mathcal T_e}\epsilon_p X_p^a$. As in (A7), apply (A4) with test $Z^{q-1}$ for even $q$. By (A5), the sum of absolute derivative bounds for one fixed row against the strips is $O(1)$ by (A2), also after convolution by $|S|$. Hence
$$
 \|Z\|_q^q\le C_q R\lambda_z\|Z\|_q^{q-2}
                 +C_q\delta R^3\lambda_z^2\|Z\|_q^{q-1}.
$$
Since $\delta R^3\le\sqrt R$ for $d\ge3$, the desired bound follows. Inserting (A10) in the proof of (9)–(10), with the products of two face increments still costing $O_q(\delta^2)$, yields
$$
 \|u_i^a\|_q\le C_q\delta R^{3/2}\lambda_{x_i}^4.                   \tag{A11}
$$
Indeed each short prefix multiplying a field differs from identity by at most $C_q\delta\sqrt R\,\lambda^4$ in norm. The remaining first-difference convolution has weighted absolute mass $O(R)$.

## 4. One more integration for the nonlinear term

We prove the key estimate for all $|x_i|\le R$:
$$
                       \|u_i^a\|_2\le C\delta R.                   \tag{A12}
$$
Fix this $i,a$, and abbreviate $\rho_p=\rho(x_i-x_p)$ and $\lambda_p=\lambda_{x_p}$. The explicit structure of the errors gives
$$
 u_i^a=\sum_{p,c}D_{pc}F_p^c+E_i,\qquad
 \|E_i\|_2\le C\delta R,\quad
 \|D_{pc}\|_q\le C_q\delta\sqrt R\,\rho_p\lambda_p^4.              \tag{A13}
$$
Here $p$ runs over faces and $c$ over a fixed orthonormal color basis. For the score error $\sigma$ in the paper take the coefficients of $(Ba-a)\cdot F_p$ with $B$ an insertion prefix. For $\mathrm d F$ expand the two products of three transported faces as in (9), retaining only linear increments in the **transported** faces. Each term of higher order has norm $O_q(\delta^2)$ before division by $\delta$, so contributes to $E_i$ after the convolution. The other terms, after comparison to the untransported oriented boundary sum, have coefficients of the form $\pm(B^\mathsf T a-a)$ for path prefixes of bounded length in $V$. Every face enters boundedly many such terms. These descriptions give (A13) by (A10) and the shifted kernel bounds. The symbol $D_{pc}$ here denotes coefficients, distinct from the action defect $D_p$.

The derivative of a coefficient has support in a set $\Gamma_p$ contained in at most $C_d$ coordinate segments, from its local edges and the tree paths to their endpoints. For every pair of colors $b',c$,
$$
 \begin{aligned}
 |L_h^{b'} D_{pc}|&\le C\delta \rho_p\,{\bf1}_{h\in\Gamma_p},\\
 \|L_h^c D_{pc}\|_2&\le C\delta^2\sqrt R\,\rho_p\lambda_p^4
                            {\bf1}_{h\in\Gamma_p}.                  \end{aligned}
 \tag{A14}
$$
Indeed a differentiated bounded prefix has norm $O(\delta)$ by the formula after (11a), and, at identity $V$ links, the derivative of the prefix divided by $\delta$ is a multiple of $[b']_\times$. Acting on $a$ this has zero component along $b'$. Subtract the identity value, bound by the sum of link distances, and use (A10) for the second line. This also applies to transposed prefixes.

The $H$ part of the sum (A13) has $L^2$ norm at most $C\delta R$ directly by (A6), (A13) and (A2). It remains to bound
$$
 U=\sum_{p,c}D_{pc}X_p^c,\qquad m=\|U\|_2 .
$$
For every pair of faces and colors the full derivative obeys
$$
 \mathcal L_{p,c}X_l^{b'}
    =[ (I-S)^2\Pi ]_{pl}{\bf1}_{c=b'}+V_{pc,lb'},\qquad
 \|V_{pc,lb'}\|_2\le C\delta\sqrt R\,\lambda_l^4 .                \tag{A15}
$$
For $F_l$ the derivative on incident edges differs from the untransported incidence by $O_2(\delta\sqrt R\,\lambda_l^4)$ by (A10) and (6). The path commutator has norm $O_2(\delta)$ per edge, summed over at most $d$ coordinate segments with weight bounded by (A2). Applying $I-S$ on the column side preserves the claimed estimate since $|S|$ has uniformly bounded scaled moments. This proves (A15).

Use (A4) in $m^2=\sum_{p,c}E[X_p^c D_{pc}U]$ and expand the product rule. We bound all terms.

* When the remainder $u_p^c$ occurs, (A11) and (A13) bound the sum by $C\delta^2 R^3m\le C\delta R m$. The derivatives falling on $D_{pc}$ outside $U$ cost at most $C\delta^2 R^{3/2} m$ by the second line of (A14), the line sum of (A2) and then the full sum of (A2).
* Inside $U$, the exact first term of (A15) costs at most $E\sum_{p,c}D_{pc}^2\le C\delta^2 R$ by the operator contraction and (A2). Its error costs at most $C\delta^3 R^{7/2}$ by Hölder with exponents $4,4,2$, the two bounds in (A13), (A15) and the two full kernel sums. This is $O(\delta^2 R^2)$.
* For the derivative falling on the coefficient inside $U$ use the first line of (A14), $\|X_l^{b'}\|_2\le C$, and (A13). The sum is bounded by
$$
 C\delta^2\sqrt R\sum_l \rho_l\sum_p\rho_p\lambda_p^4
                     \sum_{h\in\Gamma_l}\rho(x_p-x_h)
       \le C'\delta^2 R^{3/2}(1+\log R)
       \le C''\delta^2 R^2.
$$
This uses (A3), since $\lambda_p\le 2(1+|x_i-x_p|/R)$ when $|x_i|\le R$.

Hence $m^2\le C(\delta Rm+\delta^2R^2)$. This proves (A12).

## 5. Locality in the same color and the two times

We sharpen the derivative estimate in (11b) for $|x_i|,|x_j|\le R$:
$$
                 \| \mathcal L_{j,a} u_i^a\|_1\le C\delta^2 R^2.     \tag{A16}
$$
The important observation is exact locality in the same color, before taking any absolute bounds. The derivative $L_h^a F_p^a$ vanishes outside the face. Thus $L_h^a(\mathrm d F)_c^a$ vanishes outside the cube. For $L_h^a\sigma_e$, consider a face term $(B a)\cdot F_p$. If $h$ is outside the face, the derivative only acts on the root paths to the base of $p$ and to the starting vertex of the positive edge $e$. The former rotation is common to both vectors, and the latter rotates the input $a$ around itself. Both contributions vanish. The same reasoning applies to a reversed traversal since its prefix ends at that starting vertex. Thus the derivative is supported on the faces meeting $e$. On these bounded incidence sets (11a) gives $O_1(\delta^2(1+|x|)^2)$ for base $x$ of the cube or edge. Consequently the norm in (A16) is bounded by
$$
 C\delta^2\sum_x\rho(x_i-x)\rho(x_j-x)(1+|x|)^2
       \le C'\delta^2 R^2
$$
by Cauchy–Schwarz and (A2). Likewise for $P=F_j^a,H_j^a$ the exact derivative in (13) has error $O(\delta^2 R^2)$, using (11a), incidence support and $\sup|\nabla G|\le C$ instead of its absolute sum.

Now repeat the argument of (13)–(15) in the paper. The $E[u_i^a X_j^a]$ term costs $C\delta^2R^2$ by (A12), (A16) and (A4). The two cross terms with $H$ have size at most $C\delta R\sqrt{B(0)}$ by time stationarity. Temporal support of the residual field is still $|k_1|\le1/R$ with the cubical cutoff, and the cutoff error in the kernel is still $O(R^{-d})$. This proves
$$
 2b\,g_n=3K_R(n)+B(n)+O(\delta R\sqrt{B(0)}+\delta^2 R^2).
$$
Choose the same least dyadic $R\ge M N$ for both $n=N,2N$ with $M$ large as before. For $N\le c_0 b^{1/(d+2)}$ the assumption on $\delta R^{(d+2)/2}$ holds if $c_0$ is sufficiently small. Young's inequality and (14) absorb the part $B(0)/4$ of the error. The rest is at most $C_d M^2 c_0^{d+2}N^{-d}$ and is absorbed in the kernel lower bound by further reducing $c_0$. Thus (16) holds on this larger range. Since $4/(d+2)<1$, the short-rectangle estimate (7) still applies up to $N\log b$ exactly as in §6. This proves (A1).

# Supplement B. A second variation for the Wilson line

This strengthens the first supplement to the following large-$b$ coefficient, still in every dimension $d\ge3$:
$$
                         K_d(b)=C_d b^{-1/(d+1)}.                  \tag{B1}
$$
In particular the coefficient decays at least as a one-fifth power of inverse coupling in dimension four. The hypotheses, states and representation are exactly those of the paper. The improvements are a second derivative of a random coefficient, a smaller frequency scale for controlling changes of frame, and an estimate on short rectangles that works also at $d=3$.

## 1. Estimates at smaller scales

Here $R$ is dyadic and $\delta R^{(d+1)/2}\le1$, so throughout we have $\delta R^2\le1$. The kernels $S_L,G_L$ have the cubical cutoffs of §1 in the first supplement at scale $L$. Take $s$ and $r$ to be the least dyadic integers at least $R^{1/2}$ and $R^{2/3}$ respectively. We may assume $R$ arbitrarily large, treating a bounded set of scales by increasing constants in the estimates. Denote the low and high fields by $H_L=S_LF$ and $X_L=F-H_L$. Moment estimates below hold in every fixed finite $L^q$ unless otherwise stated. Write $O_q(\cdot)$ for a bound in that norm.

For a fixed $B\ge1$ work on $|x|\le BR$. We suppress factors bounded by a polynomial in $1+B$, with degree depending on $q,d$ and on the particular bound. We can enlarge the ball by any fixed multiple. When summing away from this ball, all bounds with a center $x$ are applied with $B$ increased by $1+|x|/R$. Since all kernel upper bounds allow arbitrary fixed powers of decay, this convention is valid also for the convolutions below.

First, at either $L=s,r$ we have $\delta L^{(d+2)/2}\le1$ for all sufficiently large $R$, by $(d+2)/3<(d+1)/2$. Thus (A6), (A10) and (A11) hold at these smaller scales. In fact at the root, for **every ordering**,
$$
             \|(H_L)_p\|_q\le C_q(L^{-d/2}+\delta L^{3/2}).        \tag{B2}
$$
To verify this for an electric square, repeat (A7)–(A9). In (A7) the undifferentiated error is now $O_q(\delta L^{3/2})$ by (A11). In the derivative of one color replace the absolute bound by the exact matrix $(I-S_L)^2\Pi$ plus an error. The exact term paired with the two averaging kernels $P$ costs at most $\|P\|_2^2\le C_\alpha L^{-d}$ by contraction. On each incident edge the same-color error in (11a) costs $O_q(\delta^2(1+|y|)^2)$ at base $y$, and there is no nonincident term. The weighted derivative error is therefore at most $C_{q,\alpha}\delta^2 L^{3-d}$ by $\|P\|_\infty\le C_\alpha L^{-d}$ on the outer side, $\|\nabla G_L\|_1\le CL$ and the quadratic moment of $|P|*|I-S_L|$ on the inner side. Hölder in the moment inequality bounds the high field by $C_{q,\alpha}(L^{-d/2}+\delta L^{3/2})$. The reflection cost in (A9) is at most $C_q\delta L$. The absorption step of (A8) proves (B2) in this orientation. Changing the ordering at this same root costs $O_q(\delta L^{3/2})$ by telescoping at most $|y|$ links with (A10) at scale $L$ against $|S_L(y)|$. This proves (B2).

For $L=s$ the coarser change of root from (8) costs $O_q(\delta Rs)$ at distance $O(BR)$, so $(H_s)_p=O_q(R^{-1/2})$ there by (B2). For an axis strip of length $O(BR)$ in such a box, repeat the high part of the proof of (A10) with $X_s$ on the strip. The line sum of the absolute derivatives is still $O(1)$ by (A5), and now $u_i$ at scale $s$ is $O_q(\delta R s)$ by (9), (10) and (A2) with the centers allowed in this box. Thus the strip sum costs $O_q(\sqrt R+\delta R^2s)=O_q(\sqrt R)$. Its low part costs the same by the bound on $H_s$. In the link expansion of §3 of the first supplement the remainder is $O_q(\delta^2 R^2)$, which is $O_q(\delta\sqrt R)$. Consequently
$$
           V_e-I=O_q(\delta\sqrt R),\qquad
           u^{(L)}_i=O_q(\delta\sqrt R\, L)\quad (L=r,R).          \tag{B3}
$$
The latter follows by summing the score and curl errors in the proof of (A11) with the new link estimate, allowing the polynomial weights just specified.

## 2. Changes of root across a long strip

At scale $r$, (B2) is $O(R^{-1})$ at the root by $d\ge3$. Changing the root by the original ordered path and then comparing the frames as in the proof of (A6), using the link bound (B3), costs $O_q(\delta\sqrt R\,r)$. We obtain the preliminary estimate
$$
                   (H_r)_p=O_q(R^{-5/6})
$$
at any point of the box. We will improve this via a rectangle sum.

Take a real row $\ell$ of coefficients bounded by one, supported on at most $C_B Rr$ faces in that box, and a single color. Then
$$
                      \|\ell F^a\|_q\le C_{q,B} R^{5/6}.           \tag{B4}
$$
Indeed the low part follows by the preliminary bound. For $Z=\ell X_r^a$ apply (A4) at scale $r$ to $Z^{q-1}$ as before. The exact derivative contraction costs $C_B Rr$ by the squared Euclidean norm of the row. The same-color remainder on an incident edge is $O_q(\delta^2 R)$ by the proof of (11a) with (B3) in place of (8). Nonincident terms vanish. After composition on the right by $I-S_r$, its contribution is at most $C_{q,B}\delta^2 R (Rr)r$ by the absolute sum of the outer row, the first-difference mass $O(r)$ and bounded supremum of the inner row. Polynomial growth away from the box is absorbed by the outer first-difference kernel about points of the box. The undifferentiated error costs $C_{q,B} Rr\,\delta\sqrt R\,r$ by (B3). Solving the moment inequality proves (B4), since $Rr\asymp R^{5/3}$ and $Rr\,\delta\sqrt R\,r=O(R^{5/6})$.

The product of $V$ links on any segment in its own edge direction of length at most $C_B r$ in this box now differs from identity by $O_q(R^{-1})$. Here are the estimates. The strip expansion before (A10), summed over the segment, has a linear part supported on a bounded number of rectangles, each of size at most $C_B R r$. Indeed in the strip for an edge in direction $i$ and later axis $l>i$, the coordinate $i$ of each face equals that of the edge, and varying it along the segment gives the rectangle. Hence the sum of linear parts costs $O_q(\delta R^{5/6})$ by (B4), and the remainders cost $O_q(\delta^2 R^2 r)$. The difference between the product increment and the sum of increments costs $O_q(\delta^2 Rr^2)$ by telescoping twice with orthogonal matrices and using (B3). Inverse links give the same bounds by transpose. Each of the three bounds is $O_q(R^{-1})$.

This applies to paths of any bounded number of coordinate segments, in particular the change of root in the convolution at scale $r$. To spell out the tail bound, for a center $z$ and summation point $y$, increase $B$ by $1+|y-z|/r$ to cover the segment lengths, location and all rectangle sizes. Every preceding constant grows at most polynomially with that increase. The weights $|S_r(y-z)|$ have bounded moments of all orders in $|y-z|/r$. Thus by (B2) and Hölder,
$$
        (H_r)_p=O_q(R^{-1}),\qquad (H_R)_p=O_q(R^{-1}) .           \tag{B5}
$$
The second statement follows from $S_R S_r=S_R$ for all sufficiently large $R$.

## 3. The second derivative of a coefficient

From now on use the outer scale $R$ and suppress that subscript. Fix a face $i$ in the box and a color $a$, and use $\rho_p=\rho(x_i-x_p)$ as in (A13). In all coefficient estimates a factor $\rho_p$ may decay to any prescribed polynomial order in $|x_i-x_p|/R$, by taking a higher decay order on the initial kernel. Thus the polynomial center weights in (B3)–(B5) can be absorbed in $\rho_p$ when a weighted sum is involved, with polynomial dependence on $B$ for the center $i$.

We refine (A13) to
$$
 u_i^a=\sum_{p,c} D_{pc} F_p^c+E_i,\qquad
 \|D_{pc}\|_q\le C_q\delta\sqrt R\,\rho_p,\qquad
 \|E_i\|_q\le C_q\delta^2 R^{3/2}.                               \tag{B6}
$$
Retain the previous coefficients of the terms from one transported face. For the products of transported faces in the cube identity retain in addition the quadratic terms. In fact for each transported face $Q'$,
$$
 Q'-I=\delta [F_p]_\times+O_q(\delta^2\sqrt R)
$$
by (B3), the skew definition and the symmetric part identity preceding (A10). Use the traversal sign when a face is inverted. Thus the skew vector of a product of two increments divided by $\delta$ has main term $\pm(\delta/2) F_p\times F_l$, with error $O_q(\delta^2\sqrt R)$. This follows from $[v]_\times[w]_\times=wv^\mathsf T-(v\cdot w)I$. Products of three increments divided by $\delta$ cost $O_q(\delta^2)$. Absorb the quadratic main terms after projection onto $a$ into the coefficients of $F_p^c$, so their additional coefficients contain only components $F_l^{b'}$ with $b'\ne c$ from neighbouring faces, with weights $O(\delta\rho_p)$. Summing the residual estimates gives (B6).

Take $\Gamma_p$ to include the local edges and all path segments in these formulas. Its number of coordinate segments remains bounded by a dimensional constant. The following bounds hold in each fixed moment:
$$
 \begin{aligned}
 \|L_h^{b'}D_{pc}\|_q &\le C_q\delta \rho_p {\bf1}_{h\in\Gamma_p},\\
 \|L_h^{c}D_{pc}\|_q &\le C_q\delta^2\sqrt R\,\rho_p {\bf1}_{h\in\Gamma_p},\\
 \|L_g^f L_h^{b'}D_{pc}\|_q &\le C_q\delta^2\rho_p
                          {\bf1}_{h\in\Gamma_p}{\bf1}_{g\in\Gamma_p}.
 \end{aligned}                                                     \tag{B7}
$$
For the old coefficients these follow from (A14) using (B3), and the exact derivative of $V$ after (11a). Applying two such derivatives to a bounded prefix gives a bounded product times $\delta^2$, since every path incidence in that derivative formula is deterministic. For the new terms use $L_h^{b'} F_l=\epsilon_{lh} b'+O_q(\delta\sqrt R)$ by (B3) and the argument after (10). This proves the second line since only components different from $c$ enter. For the third, the exact expression for $F_l$ is $\delta^{-1}$ times the skew vector of a product of four $V$ links, so its second derivative has norm at most $C\delta$ on the indicated support. This establishes (B7) including all frame derivatives.

We need a square-summed version of (A3). For any fixed coordinate line $\ell$ and $x$,
$$
        \sum_y \rho(x-y)\left(\sum_{h\in\ell}\rho(y-h)\right)^2
              \le C_d .                                             \tag{B8}
$$
Indeed the line sum is bounded by $C(1+\operatorname{dist}(y,\ell))^{2-d}$ by integrating the one-dimensional tail, even without the scale cutoff. On a dyadic shell of radius $D\ge1$ around $x$, the first factor is at most $C D^{1-d}$. The projection along $\ell$ has length $O(D)$. The sum of $(1+\operatorname{dist}(y,\ell))^{4-2d}$ over the projected transverse ball is bounded by $C(1+\log(2D))$ uniformly in its center. For $d=3$ sum by transverse shells of dimension two, and for $d\ge4$ the power is summable in dimension $d-1$. For a transverse ball far from the projected line the same bound follows by volume times the supremum. Hence the shell total is at most $C D^{2-d}(1+\log(2D))$, summable over dyadic $D$. The same estimate holds for the bounded union of segments in $\Gamma_p$ and with fixed polynomial weights on either $\rho$, starting with a sufficiently large decay order.

## 4. Two integrations on the high field

Use indices $p,l$ now including a color and write $\mathcal L_p$ for the corresponding differential operator of (A4). Denote
$$
 A_{pl}=\sum_{h\in\Gamma_l}\rho(x_p-x_h).
$$
By (A2), (A3) and (B8),
$$
 A_{pl}\le C,\qquad
 \sum_p\rho_p A_{pl}\le C(1+\log R),\qquad
 \sum_p\rho_p A_{pl}^2\le C.                                      \tag{B9}
$$
The base $x_i$ is implicit in the weight $\rho_p$ and the finitely many colors and orientations only affect constants. The bounds also hold after the same polynomial weight allowances as before.

Let $U=\sum_p D_p X_p$ with the coefficients of (B6). Here $D_p$ abbreviates $D_{pc}$ including color and has no connection to the plaquette action. We first establish
$$
              \|U\|_q+\|u_i^a\|_q\le C_q\delta R                  \tag{B10}
$$
for every fixed finite $q$. The proof in §4 of the first supplement works with the following details. For even $q$ write $m_q=\|U\|_q$ and apply (A4) to $D_p U^{q-1}$, summed over $p$. The remainder $u_p$ initially costs $O_q(\delta R^{3/2})$ by (B3). Its contribution is bounded by $C_q\delta^2 R^3 m_q^{q-1}$ and the derivative on $D_p$ by $C_q\delta^2 R^{3/2}m_q^{q-1}$, using (B7) and (B9). The derivative falling on the $X_l$ inside $U$ contributes at most
$$
 C_q(\delta^2 R+\delta^3 R^{7/2})m_q^{q-2}
$$
by (A15) with (B3), the contraction of the exact matrix and (B6). For the contraction, the norm in $L^{q/2}$ of the squared Euclidean length of the coefficient vector is bounded by $\sum_p\|D_p\|_q^2$. All product estimates with $U^{q-1}$ or $U^{q-2}$ follow by Hölder, using the bounds on the other factors in arbitrarily high fixed moments. The derivative on the other coefficient inside $U$ contributes at most
$$
 C_q\delta^2\sqrt R\sum_{p,l}\rho_p\rho_l A_{pl}\,m_q^{q-2}
       \le C'_q\delta^2 R^{3/2}(1+\log R)m_q^{q-2}.
$$
These bounds imply $\|U\|_q\le C_q\delta R$ since $\delta R^2\le1$. By (B5) and (B6) the low term $\sum_p D_p H_p$ already costs $O_q(\delta\sqrt R)$. This proves (B10).

We now show
$$
                     \|u_i^a\|_2\le C\delta\sqrt R .              \tag{B11}
$$
Take $q=2$ in the last argument and put $m=m_2$. The remainder $u_p$ can now be bounded using (B10) throughout the enlarged box convention. Its contribution is at most $C\delta^2 R^{5/2}m\le C\delta\sqrt R\,m$. The derivative acting on the outside coefficient has the same required bound. The exact contraction from $\mathcal L_p X_l$ costs $C\delta^2 R$ as before. For the associated error improve (A15) by retaining the kernel on incident terms. The path part costs $C\delta$ pointwise in $L^2$ by (A2) and the frame commutator. The incident part costs at most
$$
 C\delta\sqrt R\sum_z \rho(x_p-z)
                  |(I-S)(z-x_l)|\,(1+|z|/R)^k
$$
for a fixed $k$, with bounded shifts understood. After multiplication by the two coefficient norms the total path error is at most $C\delta^3R^3$. For the incident error use
$\sup_z\sum_p \rho_p\rho(x_p-z)\le C$ by Cauchy–Schwarz and (A2), then the scaled moments of $I-S$ and the sum over $l$. This costs $C\delta^3 R^{5/2}$. Both are $O(\delta^2 R)$.

It remains to bound the term
$$
                 \sum_{p,l} E[D_p(\mathcal L_p D_l) X_l].
$$
Apply (A4) a second time, now at $l$. The three resulting sums are estimated as follows.

* The $u_l$ remainder costs at most $C\delta^3 R^{3/2}\sum_{p,l}\rho_p\rho_l A_{pl}\le C'\delta^3 R^{5/2}(1+\log R)$ by (B10), (B6), (B7), (B9).
* The two first derivatives give at most $C\delta^2\sum_{p,l}\rho_p\rho_l A_{pl}A_{lp}\le C'\delta^2 R$ by Cauchy–Schwarz, (B9) and symmetry of the two weights.
* For $D_p\mathcal L_l\mathcal L_p D_l$ use the last line of (B7). The two path sums give $A_{pl} A_{ll}$, so the cost is at most $C\delta^3 R^{3/2}(1+\log R)$ by (B9).

All three bounds are $O(\delta^2 R)$ since $\delta R^2\le1$. Hence $m^2\le C(\delta\sqrt R\,m+\delta^2 R)$ and $m\le C'\delta\sqrt R$. The estimate on the low term and (B6) prove (B11).

## 5. The two times and short rectangles

In (11a) all three derivative bounds improve to $O_q(\delta^2 R)$ on the prescribed box. The proof is identical using (B3) for the distances of link prefixes to identity. The exact locality argument of §5 of the first supplement therefore gives
$$
 \|\mathcal L_{j,a}u_i^a\|_1\le C\delta^2 R,\qquad
 E[\mathcal L_{i,a}P]=[(I-S)\Pi P']_i+O(\delta^2 R)
$$
for $P=F_j^a,H_j^a$ when both centers are within distance $R$ of zero. Indeed the two outer derivatives for the first bound pair kernels with bounded weighted square sums. For the second use the bounded supremum of the first-difference kernel and the absolute sum with polynomial weights of the coefficients of $P$. Using these estimates and (B11) in (13) as in that supplement yields
$$
                2b\,g_n=3K_R(n)+B(n)
                  +O(\delta\sqrt R\sqrt{B(0)}+\delta^2 R).          \tag{B12}
$$
Here $B(n)$ again denotes the time correlation of the low field in the paper. Use the same least dyadic $R\ge MN$ for $n=N,2N$, with $M$ fixed sufficiently large. For $N\le c_0 b^{1/(d+1)}$, the scale condition $\delta R^{(d+1)/2}\le1$ holds by taking $c_0$ sufficiently small. The error after absorbing $B(0)/4$ is bounded by $C_d M c_0^{d+1} N^{-d}$ and can be absorbed too, exactly as for (15). This proves the two-time ratio (16) at this scale.

Take $N=\lfloor c_0 b^{1/(d+1)}\rfloor$ for large $b$. The argument for rectangles with $m=\max(r,s)\ge N\log b$ is unchanged from §6 of the paper. For $1\le m\le N\log b$ use (B3) in place of the single-face area estimate (7). Start the rectangle at the origin. Its holonomy is the ordered product of at most $4m$ links $V$ or their inverses. Telescoping and the polynomial dependence of (B3) on the size of the box yield in every summand
$$
 1-w_{r,s}\le C_d \delta^2 R m^2(1+m/R)^k
$$
for a fixed dimensional $k$, by the identity between trace defect and squared Frobenius distance. Dividing by $m/N$ bounds the result by $C_d\delta^2 R^3(1+\log b)^{k+1}$, which tends to zero since $\delta^2R^4\le1$. This gives $-\log w_{r,s}\le C_d m/N$ uniformly over the short rectangles, including in dimension three. Averaging over the orientations and covering the remaining bounded ranges as in the paper proves (B1).

# Supplement C. Changing the root at every integration

For the states and representation of the main paper we obtain the following large-$b$ coefficients, for any fixed $\eta>0$:
$$
 K_d(b)=
 \begin{cases}
 C_d b^{-1/d},&d\ge4,\\
 C_\eta b^{-1/(3+\eta)},&d=3 .
 \end{cases}                                                       \tag{C1}
$$
All statements concern the $SO(3)$ defining representation. This argument uses §§1–3 and §5 of the first supplement and the expansion (B6)–(B7) from the second. We give the numerical powers below without suppressing any scale loss in dimension four. The key integration formula uses a different path frame for each row, with exact control of its divergence.

## 1. A preliminary link estimate

Take $R\ge2$ dyadic and
$$
 \delta R^{d/2}\le1,\qquad \delta=(2b)^{-1/2}.
$$
In dimension three we will impose the stronger $\delta R^{(3+\eta)/2}\le1$ for the absorption argument. Use the cubical frequency kernels from the first supplement. All moments with fixed finite exponent are allowed. On a box $|x|\le BR$ allow constants polynomial in $1+B$ as in the second supplement, with fixed degrees independent of the decay power chosen for the outer kernels. This convention applies at each of the smaller scales below too.

We claim
$$
                   \|V_e-I\|_q\le C_{q,B}\delta\sqrt R.           \tag{C2}
$$
The proof needs only the smaller-scale electric estimate at the root
$$
 \|(S_sF)(0)\|_q\lesssim s^{-d/2}+\delta s^{3/2}
       \qquad\text{if }\delta s^{(d+2)/2}\le1 .
$$
This is (B2). Its proof uses (A10)–(A11) at scale $s$, the order-one contraction for the high-field derivative, and the electric reflection (A8)–(A9). It depends only on the displayed restriction on $s$. We use it at dyadic $s$ comparable to $R^\alpha$, with $\alpha\le1/3$.

Suppose (C2) holds with $R^\beta$ instead of $\sqrt R$, initially with $\beta=1$ by (8). Compare the field at a site of the box to its version in a frame rooted there. For the $s$-average the required path has length of order $s$ with rapidly decreasing weights beyond this range. Telescoping the links and applying Hölder gives cost at most $C_{q,B}\delta R^\beta s$. Also $u_i$ of (A4) with inner scale $s$ costs at most $C_{q,B}\delta R^\beta s$ by the same link estimate on short prefixes and the first-difference sum. For a signed strip of length $O_B(R)$ use (A5) in the high-field moment identity as in the proof of (A10). The absolute derivative costs $O_B(R)$ by the line sum, so the full strip sum has norm bounded by
$$
 C_{q,B}\left[\sqrt R+R(s^{-d/2}+\delta s^{3/2}+\delta R^\beta s)\right].
$$
The original strip expansion before (A10) costs additionally $O_{q,B}(\delta^2R^2)$ on the link, at most $O_{q,B}(\delta\sqrt R)$. Thus the three choices
$$
 (\beta,\alpha)=(1,1/5),\quad(7/10,3/10),\quad(11/20,1/3)
$$
give successively $\beta=7/10,11/20,1/2$ after insertion in that expansion. Indeed use $d\ge3$ and $\delta\le R^{-3/2}$ in each of the three terms. All arguments used fixed moments of the previous bounds, so this finite induction proves (C2) for every fixed moment. The statement holds at every smaller scale $r$, replacing $R$ by $r$. For a larger box of radius $O(r)$, $r>R$, use (C2) at scale $R$ with a polynomial loss in $r/R$.

## 2. A local formula at each root

Let $S,G$ be the kernels at scale $R$. In any ordered frame write $H=SF$, $X=F-H$, and use the vector of remainders $u$ from (11b). At the root take the largest, over orderings and face orientations, of $\|H(0)\|_2+\|u(0)\|_2$. Denote this maximum plus $\delta$ by $G_0$. By translation invariance the same number works at every new root. The goal is to estimate $G_0$ in terms of itself with a small coefficient.

Fix the original frame. An index $i$ includes a face based at $x_i$ and a coordinate color $a_i$. In the frame rooted at $x_i$, with the same axis order, the face at $x_i$ has no base transport. Apply (A4) in that frame to each component, multiplying the test by the appropriate entry of the original path matrix $H_{x_i}$ from the paper. This aligns the output with $a_i$ in the original frame. It gives
$$
 E[F_i P]=E[\mathcal D_i P]+E[g_iP],\qquad
 \|g_i\|_2\le C G_0,\qquad \|g_i\|_4\le C R .                    \tag{C3}
$$
Here $F_i$ denotes the scalar component. The two aligned low and remainder fields cost at most $G_0$ in $L^2$. The derivative of the aligning matrix costs at most $C\delta$ per edge on the original path to $x_i$. Its sum with $|(\mathrm dG)_{ih}|$ is $O(\delta)$ by (A2). This accounts for the divergence from the change of root. The rough fourth moment follows from (8) and (A4) at the new root, since $\delta R^2\le\sqrt R$. In particular no bound on a distant original-frame pointwise remainder is needed.

For an edge $h$ with starting vertex $z_h$, let $P_i(z)$ be the product of original $V$ links on the ordered path **from** $x_i$ **to** $z$. With $L_h^a$ the original vector field, the derivative in (C3) is
$$
 \mathcal D_i=\sum_h(\mathrm dG)_{ih} L_h^{P_i(z_h)^\mathsf T a_i}.   \tag{C4}
$$
This follows by concatenating the original path to $x_i$, the new ordered path, and the inverse original path to $z_h$. The direction inside $L$ is evaluated at the configuration. A subsequent derivative acts also on this direction. In original link variables the three-part path contains each unoriented edge at most three times. For any fixed $k$,
$$
                  |\mathcal D_k P_i(z)|\le C\delta               \tag{C5}
$$
by differentiation on those segments and (A2). These formulas apply also to transposes. For bounded $|x_i|,|z|\le C r$ we have
$$
              \|P_i(z)-I\|_q\lesssim\delta\sqrt r\,|z-x_i|        \tag{C6}
$$
by telescoping (C2) at scale $r$. Throughout §§2–4 estimates at $r>R$ allow a fixed polynomial factor in $r/R$. In convolutions whose centers lie in the prescribed ball or a fixed dilation, rapidly decreasing tails absorb such factors after increasing the initial decay power.

## 3. The differentiated field

For $|x_i|,|x_j|\le C r$ take
$$
 \rho_\infty(z)=(1+|z|)^{1-d},\qquad
 a_{ij}=\sum_{h\in\Gamma_j}\rho_\infty(x_i-z_h)
$$
where $\Gamma_j$ is a bounded union of coordinate segments. It includes the original path to $x_j$ and will also include the paths needed in the coefficients below. Put $K=(I-S)\Pi$, with the color identity included. We have
$$
 \mathcal D_i F_j=K_{ij}+V_{ij}+\delta\, C_{ij}\cdot F(x_j),
 \qquad
 \begin{aligned}
 \|V_{ij}\|_q&\lesssim\delta\sqrt r\,\rho_\infty(x_i-x_j),\\
 |C_{ij}|&\lesssim a_{ij},\qquad
 |\mathcal D_j C_{ij}|\lesssim\delta a_{ij}.
 \end{aligned}                                                     \tag{C7}
$$
Here $F(x_j)$ is the three-color vector on that face. In the last estimate $\mathcal D_j$ can use any one color at $x_j$.

Indeed the derivative of the original path to $x_j$ contributes a commutator, hence a cross product on the vector $F(x_j)$ with rotation axis $P_i(z_h)^\mathsf T a_i$ times the signed incidence on that path. It has precisely the last form and the two bounds by (C5) and (A2). Keep this term separate also on incident edges. The other terms are incident insertions only. On an incident edge $h$ their leading vector after including the incidence sign is
$$
             \epsilon_{jh} P_i(x_j)^\mathsf T a_i .
$$
The error in its use is $O_q(\delta\sqrt r)$ by (6), (C2) and the prefix formula after (10). To justify the change from $P_i(z_h)$ to $P_i(x_j)$ in this estimate, one must compare two new ordered paths with endpoints a bounded distance apart. Specifically, for neighbouring endpoints $z,z'$,
$$
 \|P_i(z)-P_i(z')\|_q\lesssim\delta\sqrt r .
$$
This follows by comparing the original $V$ link from $z$ to $z'$ to the same link in the new ordered frame transported by the original path to $x_i$. The latter is $P_i(z)V_{zz'}P_i(z')^\mathsf T$, and both links have the bound (C2), including at the translated root. A bounded chain suffices.

Summation of the common leading vector gives the scalar face kernel of $(I-S)\Pi$ times the color rotation. The scalar kernel is $O((1+|x_i-x_j|)^{-d})$ by the second-difference version of the dyadic estimates in (A2). Indeed a second difference adds a factor equal to the frequency scale on each annulus, so its shell bound at frequency $s$ is $C_m s^d(1+s|x_i-x_j|)^{-m}$. Thus (C6) absorbs removal of this common rotation into the stated $V_{ij}$ error. Using only first differences before extracting the common rotation would lose a power of distance.

## 4. Shell estimates with two integrations

Use weights $w_j$ supported on $|x_j|\le C r$ with $|w_j|\le C r^{1-d}$, $r\ge1$. For
$$
 L_d(r)=
 \begin{cases}1,&d\ge4,\\ 1+\log(2r),&d=3,\end{cases}
$$
the following absolute sums hold:
$$
 \begin{aligned}
 \sum_i|w_i|&\lesssim r,\qquad\sum_i|w_i|^2\lesssim r^{2-d},\\
 \sup_z\sum_i |w_i|\rho_\infty(x_i-z)&\lesssim r^{2-d},\\
 \sup_j\sum_i |w_i|a_{ij}&\lesssim r^{3-d},\qquad
 \sup_j\sum_i |w_i|a_{ij}^2\lesssim r^{2-d} L_d(r).
 \end{aligned}                                                     \tag{C8}
$$
The point sum before multiplying by $r^{1-d}$ is $O(r)$ by shells. A line sum of $\rho_\infty$ is bounded by $C(1+\operatorname{dist})^{2-d}$. Its transverse sum on a ball of radius $Cr$ in dimension $d-1$ costs $C r$ and its transverse squared sum costs $C L_d(r)$. There are at most $Cr$ longitudinal values. The estimates are uniform also for balls displaced from the line, by summing about the line when nearby and using volume times the maximum when far away.

We consider $U=\sum_i w_i D_i F_i$ in two cases. In the first, $D_i$ is the coefficient of a local score or curl term **after extracting $\delta$ and its deterministic weight**, as in (B6)–(B7). Thus it can be a component of $(B^\mathsf T a-a)/\delta$ or $(Ba-a)/\delta$ for a bounded prefix $B$, or a signed multiple of a different color component on a nearby face. This includes a bounded single-link rotation difference divided by $\delta$. In the second case $D_i$ is a component of $(P-I)/(\delta r)$ for a product of $V$ links on a bounded number of segments of total length $O(r)$ in the ball. The latter occurs in changes of ordering. We always take $a_i$ to be the color paired with $D_i$.

In both cases include the local paths and their original root paths in $\Gamma_i$. For a long product only its original root paths at the two endpoints need be added, by telescoping. The resulting sets still comprise boundedly many coordinate segments. The needed estimates are
$$
 \begin{aligned}
 \|D_i\|_q&\lesssim\sqrt r,\qquad
 |\mathcal D_i D_j|\lesssim a_{ij},\qquad
 |\mathcal D_k\mathcal D_i D_j|\lesssim\delta a_{ij},\\
 \|\mathcal D_i D_i\|_2
    &\lesssim\delta\sqrt r(1+\log(2r))\quad\text{in the first case},\\
 |\mathcal D_i D_i|&\lesssim 1/r\quad\text{in the second case}.
 \end{aligned}                                                     \tag{C9}
$$
For the moment bound use (C2) on bounded prefixes or telescope along the long path. For fixed colors the original derivatives of a local coefficient are bounded by $C$ on $\Gamma_j$, with second derivatives bounded by $C\delta$ on the double support, as in (B7) after removal of the weight and the factor $\delta$. These bounds are deterministic since the quantities are polynomials in boundedly many $V$ links divided by $\delta$, and their first two derivatives have the explicit path formula after (11a). For a long path the bounds improve by $1/r$ using the bounded occurrence of each original edge on the concatenated path. In the second derivative this includes the variation of the direction $H_{z_h}^\mathsf T a$ on an edge $h$ from the first derivative. If $h$ is on the long path, the ordered path from zero to $z_h$ need not be a subset of $\Gamma_j$. Nevertheless its derivative summed in $\mathcal D_k$ costs $O(\delta)$ by the line bound, uniformly in $h$. The derivative of the extra rotation in (C4) costs the same by (C5). These facts prove the double derivative estimate as stated, since a single deterministic path sum remains in $\mathcal D_i$.

For a local coefficient that uses a different component of a nearby face, the leading insertion in input color $a_i$ has zero projection onto that different component. For the local diagonal estimate with fixed input color $a_i$, the same-color gain from (B7) gives $O_2(\delta\sqrt r)$ before summing over the differentiation edges. The actual direction differs from that color by at most $C\delta\sqrt r\,|z_h-x_i|$ in $L^2$ by (C6). Sum over the segments of $\Gamma_i$ against $\rho_\infty$. The line sum with one extra distance is at most $C(1+\log(2r))$, proving (C9).

Fix $\epsilon>0$ with $\epsilon<1/2$ and, for $d=3$, also $\epsilon<\eta/2$. For every fixed $A>0$ we have
$$
 \|D_i g_i\|_2\le C_{\epsilon,A}\sqrt r
                     \big(R^\epsilon G_0+R^{-A}\big).             \tag{C10}
$$
Indeed restrict first to $|D_i|\le\sqrt r R^\epsilon$ in (C3). On the rest use $\|g_i\|_4\le CR$, Hölder and a sufficiently high moment in (C9), choosing that exponent once. For $r>R$ the tail estimate permits a fixed polynomial in $r/R$. This argument needs only a second moment for the sharp field bound at the new root.

Let $m=\|U\|_2$ and put $Z=R^\epsilon G_0+R^{-A}$. In the application of (C3) to $w_i D_i U$ the undifferentiated term costs $C r^{3/2}Z m$, and the diagonal derivative costs $C T_r m$ with
$$
 T_r=\delta r^{3/2}(1+\log(2r))
     \quad\text{or}\quad T_r=1
$$
in the first or second case respectively. For the derivative inside $U$ we bound every term as follows.

* The exact kernel in (C7) costs at most $C r^{3-d}$ by its $\ell^2$ contraction and $E\sum_i |w_i D_i|^2$. The $V_{ij}$ part costs at most $C\delta r^{9/2-d}$ by (C8) and Hölder.
* The path term in (C7) contributes
$$
 \delta\sum_{ij}w_iw_j E[D_i D_j C_{ij}\cdot F(x_j)] .
$$
Apply (C3) to each component at $j$ a second time. The $g_j$ term costs at most $C\delta r^{5-d}G_0$ by Hölder with exponents $4,4,2$ and $\sum_{ij}|w_iw_j|a_{ij}\lesssim r^{4-d}$. The derivatives on $D_i,D_j$ cost at most $C\delta r^{9/2-d}$, using $a_{ji},a_{jj}\lesssim1$. The derivative on $C_{ij}$ costs $C\delta^2 r^{5-d}$ by (C7). In particular the apparently larger path error in dimension three has acquired an extra small factor.
* The contribution where the first derivative hits the other coefficient is
$$
 \sum_{ij}w_i w_j E[D_i(\mathcal D_i D_j)F_j] .
$$
Use (C3) once at $j$. The $g_j$ term costs $C r^{9/2-d}G_0$ by (C9). The two first derivatives cost at most
$$
 C\sum_{ij}|w_i w_j|a_{ij}a_{ji}
      \lesssim r^{3-d}L_d(r)
$$
by the squared sum of (C8) and symmetry of the weights. The second derivative costs $C\delta r^{9/2-d}$ by (C9).

Since $r^{9/2-d}G_0\le r^{3/2} Z\, r^{3-d}$, the terms linear in $G_0$ without $m$ are bounded by $C(r^3 Z^2+r^{3-d})$ for $1\le r\le R$ using $\delta\sqrt r\le1$. Solving the resulting quadratic inequality gives
$$
 m\lesssim r^{3/2}Z + T_r + r^{(3-d)/2} L_d(r)^{1/2}
           +\big(\delta r^{9/2-d}+\delta^2 r^{5-d}\big)^{1/2}.       \tag{C11}
$$
Any use of $r\le R$ for larger shells can be replaced by a polynomial loss in $r/R$. As in (A4) all identities follow first for finite sums. At fixed $R,b$ every path used grows at most polynomially with the positions, and the rapidly decreasing kernels justify truncation in the inner sums.

## 5. Closing the estimate at the root

Impose $\delta R^{(3+\eta)/2}\le1$ for $d=3$ as announced. Write $L=L_d(R)^{3/2}$. Over dyadic $1\le r\le R$ the first case of (C11) sums to
$$
                   C\left(R^{3/2+\epsilon} G_0+L\right).           \tag{C12}
$$
Here take $A=3$ in (C10). The sum of $T_r$ is bounded because $\delta R^{3/2}\log(2R)$ is bounded in both parameter ranges. The term containing $L_d(r)^{1/2}$ sums geometrically for $d>3$ and costs at most $C L$ when $d=3$. The last square root sums to at most a constant by $\delta R^{3/2}\le1$, using the worst exponents at $d=3$. For the second case we use only one ball at $r=R$ and larger dyadic tails, so the same bound holds. The tails in both cases are included by the rapid decay of the weights, taking the initial decay exponent sufficiently large after fixing the moment orders of (C10).

Consider the following three quantities in their original ordered frames, allowing all face orientations.

1. $u(0)$ at the root.
2. $(P u)(n)$ on the first axis for the electric-reflection averaging kernel $P$ of (A7) and $|n|\le 4\lfloor\alpha R\rfloor+2$.
3. The difference due to the single-link rotation in (A9) or to changing the ordering in $H(0)$.

Each has $L^2$ norm bounded by
$$
                 C\delta\left(R^{3/2+\epsilon}G_0+L\right).        \tag{C13}
$$
In the first case expand the score and curl terms as in (B6), using (C2) on the box. This expansion uses only the link estimate and the plaquette moments. The total error from the transported quadratic terms and all higher orders is $O_2(\delta^2 R^{3/2})$, bounded by $C\delta$. Each remaining term uses a deterministic first-difference weight and the local coefficients of §4, with an outside factor $\delta$. The weights satisfy the shell assumption of (C8) by (A2), with rapid decay past scale $R$. Apply (C12).

For the second case the same local expansion is convolved with $P$, whose bounds are $|P(y)|\le C_{\alpha,m}R^{-d}(1+|y|/R)^{-m}$ for each fixed $m$. Thus the resulting weight on each local coefficient is bounded by $C_{\alpha,m}R^{1-d}(1+|y|/R)^{-m}$ measured from zero, using (A2) and the bound on $n$. Apply (C11) on the ball at $R$ and sum dyadic tails. The expansion error remains $O_2(\delta^2 R^{3/2})$.

In (A9) the reflected average is a sum of signed fields rotated by a single original $V$ link. Its difference from the unrotated sum uses local coefficients as in the first case of §4, with weights bounded by the $P$ estimate. For the change of ordering, compare two ordered paths from zero to the same site. The remaining rotation is a product of original $V$ links along the second path. Use the second case of §4 with weight $rS(y)$ on the ball at $R$ and then successive dyadic tails of radius $r>R$. This accounts for the factor $1/r$ in the long path coefficient. Thus both frame differences satisfy (C13).

Repeat the electric argument (A7)–(A9) at moment two. For the high term $PX$, the integration in the **original** frame gives its exact quadratic form bounded by $\|P\|_{\ell^2}^2\lesssim_\alpha R^{-d}$. Its same-color derivative error from (11a) is now at most $C_\alpha\delta^2 R^{2-d}$ by (C2), since it vanishes off the incident edges, the original prefix error is $O_2(\delta^2R)$ on the box, the outer $P$ has supremum $O_\alpha(R^{-d})$, and the first-difference absolute sum is $O(R)$. The inner weights $P*(I-S)$ absorb all polynomial box factors. Thus this error is $O_\alpha(R^{-d})$. The remaining term is bounded by the second estimate in (C13) times $\|PX\|_2$. As a result
$$
 \|PX\|_2\lesssim_\alpha
          R^{-d/2}+\delta\left(R^{3/2+\epsilon}G_0+L\right)
$$
at the specified centers. Equation (A8) and site reflection, using the third estimate of (C13), now yield the same bound for the electric $H(0)$ after taking $\alpha$ small and fixed. A change of ordering gives it for all orientations by (C13) once more.

It follows that
$$
 G_0\le C\big[R^{-d/2}+\delta L+\delta R^{3/2+\epsilon}G_0\big].
$$
The last coefficient tends to zero as $R$ increases by the choice of $\epsilon$, and $\delta L\lesssim R^{-d/2}$. Hence $G_0\lesssim R^{-d/2}$. Substitution back into (C13) gives the sharper
$$
                          \|u(0)\|_2\lesssim\delta L .             \tag{C14}
$$
The finitely many smaller scales are covered by (8), (A4) with constants depending on the chosen exponents.

## 6. Endpoint errors and the perimeter

For the endpoint sites $0,ne_1$, $0\le n\le R$, use the time-first frame of the paper. Translation along this first axis rotates all the original $V$ links and fields by a common frame change. The vector of score errors and hence $u$ transform by the same rotation. Thus (C14) holds at both endpoints. For an edge at $x$ the sharper form of (C2) here is
$$
 \|V_e-I\|_q\lesssim\delta\sqrt{1+\operatorname{dist}(x,\mathbb Z e_1)}
$$
inside the box, with polynomial losses for larger distances divided by $R$. Translate the time coordinate to zero and use (C2) at the resulting distance scale. In the original-frame locality calculation of (A16) one can therefore use $(1+\operatorname{dist}(x,\mathbb Z e_1))$ in place of $(1+|x|)^2$. In detail the same-color derivative of a score vanishes off the incident squares and that of the curl vanishes outside the cube. On their bounded supports the three errors in (11a) cost the square of the prefix bound plus $O_q(\delta^2)$. For a kernel centered at either endpoint $z$, one has
$$
 \sum_x\rho(z-x)^2(1+\operatorname{dist}(x,\mathbb Z e_1))
                \lesssim L_d(R)
$$
by summing dyadic shells at $z$. Each shell of radius $r\le R$ contributes $O(r^{3-d})$ and outside use rapid decay to absorb all polynomial factors. Cauchy–Schwarz gives the corresponding bound on the product of the two kernels. Hence $\|\mathcal L_j u_i\|_1\lesssim\delta^2 L_d(R)$ for endpoint indices in the same color. The derivative errors with a single $F_j$ or $H_j$ cost $O(\delta^2)$ because $\rho(z-x)(1+\operatorname{dist}(x,\mathbb Z e_1))$ is bounded and the test coefficients have bounded absolute sum with scaled moments.

Use (13)–(15) and (C14) in the original frame to get
$$
 2b\,g_n=3K_R(n)+B(n)+O(\delta L\sqrt{B(0)}+\delta^2 L^2).
$$
Take the same least dyadic $R\ge MN$ for $n=N,2N$ as in the paper. In dimensions $d\ge4$ take $N=\lfloor c_0 b^{1/d}\rfloor$ and in dimension three take $N=\lfloor c_0 b^{1/(3+\eta)}\rfloor$. After fixing $M$ large and reducing $c_0$ the scale conditions hold. Young's inequality absorbs $B(0)/4$ and the rest is at most a small multiple of $N^{-d}$ since $L=1$ for $d\ge4$ and $\delta^2 N^3 L^2\to0$ for $d=3$. Thus (16) holds at these scales.

For side lengths at most $N\log b$, use (C2) on the links of the perimeter starting at zero as in §5 of the second supplement. The error divided by $m/N$ with $m=\max(r,s)$ is at most $C\delta^2 R^3(1+\log b)^k$ for a fixed exponent $k$, which tends to zero in both parameter ranges. For the other rectangles use (5), the two-time ratio and logarithmic convexity as in §6 of the paper. This proves (C1).

# Supplement D. The three-dimensional logarithmic estimate

In dimension three one may take, for $b\ge1$,
$$
              K_3(b)=C b^{-1/3}(1+\log b).                         \tag{D1}
$$
We refine only the link moments, the cutoff in (C10), and the final scale choice. There is no appeal to uniformity as $\eta\to0$ in (C1).

## 1. Moment constants for links

Assume $\delta R^{3/2}\le1$, without a logarithmic restriction. We use inner scales $s$ comparable to $R^\alpha$, $\alpha=1/5,3/10,2/5$. The constants of comparison are fixed, with dyadic scales rounded down. In this section $q\ge2$ varies and all unrecorded constants and polynomial powers are independent of $q,R,\delta$. It suffices to consider even integers by rounding upward. The exponential bound (6) gives $\|Q_p-I\|_q\le C\delta\sqrt q$ by integration of the Gaussian tail, and $\|F_p\|_q\le C\sqrt q$. Thus (8) costs just $\sqrt q$ times its scale factors by telescoping.

We first prove at the root in any ordering
$$
            \|(S_sF)(0)\|_q\le C q^3(s^{-3/2}+\delta s^2).        \tag{D2}
$$
For the electric orientation repeat (A7)–(A9) at scale $s$, taking its time width parameter $\alpha_0=c/q$ for a sufficiently small absolute $c$. If $\alpha_0s<2$, use the trivial bound $C\sqrt q$ from the absolute kernel mass, which is covered by (D2). Otherwise take $j=\lfloor\alpha_0s\rfloor$ and the uniform time weights on $[-j,j]$. Then $P$ has bounded absolute sum with any fixed scaled moments, independent of $q$. Its supremum is at most $C q s^{-3}$, since only the one time coordinate has been narrowed. In the derivative term the exact matrix gives $C q s^{-3}$ by contraction. By (11a), each same-color incident error costs at most $C q\delta^2(1+|y|)^2$ in $L^{q/2}$, and is zero off incidence. To see the moment factor, both link and face increments have bounds with a single $\sqrt q$ at moment $q$ by (8) as quantified above. The derivative error paired against the two averaging kernels is at most $C q^2\delta^2$ using $\|P\|_\infty$, the first-difference sum $O(s)$, and the quadratic moment $O(s^2)$ of the inner coefficients. These estimates include the centers in (A8).

The undifferentiated remainder in this calculation costs $C q\delta s^2$ in $L^q$. In fact for the curl estimate (9) products of two face increments cost $C q\delta^2$ before division by $\delta$, using deterministic boundedness of any extra factors. A changed short prefix in (9) or (10) costs $C q\delta(1+|y|)$ after multiplication by the field using moments $2q$. Sum against the first-difference kernel at scale $s$ with absolute mass $O(s)$. With $m=\|(PX)^a\|_q$ for one color the moment identity therefore gives
$$
 m^2\le C q\delta s^2 m+C q(qs^{-3}+q^2\delta^2).
$$
Here the outer factor $q$ comes only from the derivative of the test power. This proves $m\le C q^{3/2}(s^{-3/2}+\delta s^2)$.

For the reflection step the power map $f(z)=|z|^{q/2-1}z$ satisfies
$$
 |f(x)-f(y)|\le(q/2)\max(|x|,|y|)^{q/2-1}|x-y|.
$$
The bound follows by integrating its derivative on the segment. Site positivity, invariance under reflection, and Hölder give
$$
 \|W_{2j}\|_q^q
 \le E f(W_{2j})\cdot[f(W_{2j})-f(-\theta W_{2j})]
 \le Cq\|W_{2j}\|_q^{q-1}\|W_{2j}+\theta W_{2j}\|_q .
$$
Indeed the moment of the maximum to power $q$ is at most twice the moment of one argument. The cost in (A9) is at most $Cq\delta s$ by the unrefined (8). The Bernstein first-difference estimate in (A8) uses the absolute mass of the time weights and an independent smooth reproducing kernel. Its constant is independent of $q$ and $\alpha_0$. Consequently the coefficient on the right multiplying the unknown electric norm is at most $Cq\alpha_0$. Choose $c$ small to absorb it. The other terms are bounded by the right side of (D2), since the preceding moment bound loses at most one further power of $q$. Changing the ordering at the root by the original telescoping estimate adds $C q\delta s^2$. This proves (D2) with all moment dependence accounted for.

In the link induction of §1 of the third supplement, suppose that a link at $|x|\le BR$ has norm of its difference from identity at most $C(1+B)^k q^k\delta R^\beta$, initially with $\beta=1$. Then the estimate after one induction step takes the form
$$
 C(1+B)^{k'}\delta\left[
       \sqrt{q R}
        +q^{k'}\{R s^{-3/2}+\delta R s^2+
                     \delta R^{1+\beta}s+\delta R^2\}\right].       \tag{D3}
$$
Here $k'$ is a fixed finite exponent depending on $k$. The high part uses the deterministic line derivative bound (A5), so the derivative of the moment power costs $q$ and contributes exactly the scale $\sqrt{qR}$. The smaller kernel remainder uses the prefix estimate and a field at moment $2q$, and changing the root in the low part costs the same $\delta R^\beta s$ times a polynomial in $q,1+B$. The low part at its own root is bounded by (D2). The original strip expansion remainder costs $C(1+B)^2q\delta^2 R^2$ directly from (8) and the two-increment product. Sums against spatial tails absorb the polynomial in the box parameter by taking a larger fixed decay exponent. These arguments require only finitely many moment doublings and fixed finite powers at each step.

To gain strict slack even at $\delta R^{3/2}=1$, bound the **last** term in braces using the previous link estimate in the strip expansion. Each cross term has a face increment times the current link increment. This gives $C(1+B)^{k'}q^{k'}\delta^2 R^{1+\beta}$ including the symmetric increments, in place of $C(1+B)^{k'}q^{k'}\delta^2 R^2$. Use successively
$$
 (\beta,\alpha)=(1,1/5),\quad(18/25,3/10),\quad(14/25,2/5).
$$
The exponents in the improved braces are at most $7/10,11/20,23/50$ respectively. In fact they are bounded by the maximum of
$1-3\alpha/2,\,-1/2+2\alpha,\,-1/2+\beta+\alpha,\,-1/2+\beta$.
The first two maxima lie below the next chosen $\beta$. Thus for some absolute exponent $k$,
$$
 \|V_e-I\|_q\le C(1+B)^k\delta
                 \left(\sqrt{q R}+q^k R^{23/50}\right).           \tag{D4}
$$
Only this finite induction needs growing moments.

## 2. The cutoff and the scale

Return to the proof of (C10) at radius $r\le R$. By (D4) and telescoping, the local and long-path coefficients of (C9) obey
$$
 \|D_i\|_q\le C\left(\sqrt{q r}+q^k r^{23/50}\right).
$$
Let $\ell=1+\log R$ and take an even integer $q$ just above $C_A\ell$ with $C_A$ large. If $T$ is twice the last displayed upper bound then
$$
 \|D_i{\bf1}_{|D_i|>T}\|_4\le T\,2^{-q/4}
$$
by comparison of powers. Using (C3) and choosing $C_A$ sufficiently large gives
$$
 \|D_i g_i\|_2\le C_A'
   \left[(\sqrt{r\ell}+\ell^k r^{23/50})G_0+\sqrt r\,R^{-A}\right].
                                                                    \tag{D5}
$$
For $r>R$ include the polynomial box losses from (D4) before taking the threshold, so the final loss is a fixed polynomial in $r/R$. The $g_i$ themselves only use the second and fourth moments of (C3).

In (C11) replace $Z$ by $C_A'[(\ell^{1/2}+\ell^k r^{-1/25})G_0+R^{-A}]$ on each inner shell. The $r^{3/2}Z$ terms sum to at most $C(1+R^{3/2}\ell^{1/2}G_0)$ since $\ell^k R^{-1/25}\le C_k$ and $A=3$. The logarithmic trace term sums to $O(\delta R^{3/2}\ell)$, with no sum of this term needed for the long-path case. The other terms cost $O(\ell^{3/2})$ as in (C12). Thus when $\delta R^{3/2}\ell^{3/2}\le1$ we obtain the same proof of (C13)–(C14), using
$$
 G_0\le C\left[R^{-3/2}+\delta\ell^{3/2}
                         +\delta R^{3/2}\ell^{1/2}G_0\right].
$$
The last coefficient tends to zero, giving $G_0\lesssim R^{-3/2}$ and $\|u(0)\|_2\lesssim\delta\ell^{3/2}$.

Choose $N=\lfloor c_0 b^{1/3}/(1+\log b)\rfloor$ at large $b$ and the same least dyadic $R\ge MN$ as before. The only change needed in §6 of the third supplement is that $\delta^2 N^3\ell^3\le C c_0^3$ is made sufficiently small by the choice of $c_0$, after $M$ has been fixed. This proves the two-time estimate. For a short rectangle with largest side $m\le N\log b$, the bound $\delta m^{3/2}\le1$ holds by reducing $c_0$. Apply (C2) directly at scale $m$, rounding up by at most a factor two if needed and allowing for that factor in $c_0$. The squared perimeter estimate now gives $1-w_{r,s}\le C\delta^2 m^3$. This is at most $1/2$ for small enough $c_0$, and after division by $m/N$ it is bounded by $C\delta^2 N^3(\log b)^2$. This proves (D1) for short rectangles too. All bounds in this supplement concern the same states and the same normalization as in (1) of the paper.

# Supplement E. A slice trial field and the power one third

This supplement uses the notation and states of the SO(3) manuscript. For $d=3,4$ we strengthen the large-$b$ conclusion to
$$
 w_{r,s}\ \ge\ \exp[-C_d b^{-1/3}(r+s)]\qquad(b\ge1).             \tag{E1}
$$
There is no loss from the normalization of the endpoint field. The only estimates from the preceding supplements we will need are (C2), (C3), (C7), and the second-moment bound preceding (C14). We explain below how the local estimates (C2) and (C7) apply on the larger box in this argument. The convolution in (C3) will have a smaller scale than the support of the trial field.

We work in the state for axes $1,2$ of §2, or in the common limit, with axis $1$ as time. Put $p=d-1$, fix a large integer $R$ and assume
$$
            \delta R^{3/2}\le c_0,\qquad \delta=(2b)^{-1/2}.       \tag{E2}
$$
Here $c_0>0$ is a sufficiently small absolute constant. All constants below can depend on fixed compactly supported profiles, with uniformity for $0<c_0\le c_*$ once a preliminary absolute bound $c_*$ is fixed. We round dyadic scales up by a factor less than two when using (C2), allowing for this in $c_*$. All estimates before the final averaging are in the unsymmetrized state.

For clarity, in dimension four the general hypothesis $\delta R^{d/2}\le1$ at the start of Supplement C need not hold at this outer scale. The link estimate (C2) alone still holds. In its proof the inner scales $s$ have $s\lesssim R^{1/3}$, so that $\delta s^{(d+2)/2}\le1$ follows from (E2), including when $d=4$. Each of the three updates of $\beta$ uses only $\delta R^{3/2}\le1$ and $d\ge3$. In dimension three the extra power involving $\eta$ was used only at the later absorption step, and is unnecessary for (C2). At all shifted roots in this supplement we may therefore use the link bound on boxes of radius $O(R)$, with constants depending on the fixed ratio of the radius to $R$.

## 1. A slice bound

In the slice $x_1=0$ take $I$ any subset of the lattice sites in a box of radius $C R$ about the origin. For a fixed spatial orientation, in the ordered frame of §5,
$$
 \left\|\sum_{i\in I}v_i F_i\right\|_2^2
             \le C' |I|\max_{i\in I}|v_i|^2.                      \tag{E3}
$$
Here the coefficients are deterministic and the constant is independent of the shape of $I$. The empty sum is zero.

To prove this let $s$ be dyadic comparable to $R^{p/d}$, rounded down. At scale $s$, in dimension four $\delta s^2\le c_0$, and in dimension three $\delta s^{(3+\eta)/2}\le c_0$ with, for example, $\eta=1$. Thus the bound preceding (C14), including the $\delta$ term, gives $G_0(s)\lesssim R^{-p/2}$. Use (C3) at this scale separately for each color and index in the sum. The original frame is the same for all indices. It is the new frame in the integration rule that is rooted at $i$. For $\mathcal D_i F_j$ use (C7) with
$$
 \|V_{ij}\|_1\lesssim \delta\sqrt R(1+|x_i-x_j|)^{1-d},
 \qquad |C_{ij}|\lesssim \sum_{h\in\Gamma_j}(1+|x_i-z_h|)^{1-d}.
$$
There is no loss in $R/s$ here. Indeed the first- and second-difference kernels at scale $s$ obey the scale-independent bounds $(1+|z|)^{1-d}$ and $(1+|z|)^{-d}$ by (A2) and the proof of (C7). The transport comparisons (C6) and the adjacent-endpoint estimate in (C7) use only (C2) at scale $R$, valid by (E2) in both the original and shifted frames. The exact matrix $K$ still has norm at most one. The paths $\Gamma_j$ for this application have length $O(R)$.

Assume $\max |v_i|\le1$. At every point $z$ the sum of $(1+|x_i-z|)^{1-d}$ over the slice box is $O(\log(2R))$ by shells in dimension $p$. Thus summing the derivative errors, first in $i$ at fixed $j$, costs at most
$$
 C |I|\,\delta(\sqrt R+R)\log(2R)\le C'|I|.
$$
This uses $\|F_j\|_1\le C$ for the path term. The exact quadratic form costs $|I|$. For the undifferentiated term in (C3), writing $m$ for the norm of the scalar sum, the cost is at most $C |I| R^{-p/2}m\le C' |I|^{1/2}m$. The quadratic inequality proves (E3).

## 2. A transfer estimate for real polynomials

Let $Z(X)$ be a polynomial, scalar or vector valued, in actual matrix entries of finitely many spatial links in a time slice. For vector values assume it transforms like a vector at the spatial origin of that slice. Scalar values here are invariant. Write $\nabla^\alpha$ for ordinary ambient partial derivatives, of the specified polynomial extension, and write $U_{01}$ for the time link between the two origins. Then
$$
 E|Z(X_0)-U_{01}Z(X_1)|^2
   \le \sum_{\alpha\ne0}\frac{b^{-|\alpha|}}{\alpha!}\,
                         E|\nabla^\alpha Z(X_0)|^2 .              \tag{E4}
$$
For a scalar drop the connector. The right side uses ordinary derivatives before imposing orthogonality.

To see this, use the symmetric finite cylinders of §2 cut between $0,1$. Gauge the crossing links to identity. The crossing kernel for the two slices, up to a positive constant, is
$$
                          K(X,Y)=\exp(b X\cdot Y)
$$
in the full list of real spatial entries. Integrating the other variables in the two halves gives the same nonnegative measure on each side. The squared difference with the connector becomes the ordinary squared difference, since both endpoints transform covariantly. All normalizations use the integral of $K$ against this product of measures.

For clarity consider one real component $f$. In the real Hilbert space of square-summable sequences indexed by multi-indices put $v_X(\nu)=(\sqrt b X)^\nu/\sqrt{\nu!}$. Its Gram kernel is $K$. The lowering operators $(a_j u)(\nu)=\sqrt{\nu_j+1}\,u(\nu+e_j)$ satisfy $[a_j,a_k^*]={\bf1}_{j=k}I$ and $a_j v_X=\sqrt b X_j v_X$. The polynomial $A=f(a/\sqrt b)$ acts on $v_X$ by $f(X)$. The matrix elements of
$$
       A^{*2}-2A^*A+A^2
          =-(A^*-A)^*(A^*-A)+[A,A^*]
$$
therefore give $(f(X)-f(Y))^2 K(X,Y)$. Moving the lowering operators to the right gives
$$
 [A,A^*]=\sum_{\alpha\ne0}
 \frac{b^{-|\alpha|}}{\alpha!}
     (\nabla^\alpha f)(a/\sqrt b)^*\,(\nabla^\alpha f)(a/\sqrt b).
$$
Indeed commuting a single lowering operator through a power of its adjoint differentiates the power, and iteration gives the falling factorials and the divisor $\alpha!$ independently in each coordinate. The formulas on the vectors and their integrals are valid termwise by factorial decay on compact sets in any fixed finite dimension.

The negative square integrates to a nonpositive number. In each term of the commutator use $uv\le(u^2+v^2)/2$ and the pointwise positivity of $K$. Sum the components. The resulting right side is the expectation of the ambient squared derivatives under the one-slice marginal after gauging. Choose the gauge transformation to leave the zeroth slice unchanged. Sending the boundaries to infinity as in §2 proves (E4).

## 3. The field and its temporal energy

Choose a fixed nonzero real smooth function $\psi$ supported in the open cube $(1,2)^p$. In time slice zero let
$$
 w_x=R^{-p/2}\psi(x/R),\quad
 Z=\sum_x w_x F_{32}(0,x)
   =\delta^{-1}\sum_x w_x H_{(0,x)}\phi(U_{32}(0,x)).              \tag{E5}
$$
The subscript $32$ always specifies the steps $3,2,-3,-2$. In each later slice use the identical field with the spatial paths starting at its own origin. In (E4) take the polynomial on the right of (E5), with transposes used for reverse traversals. Each summand is affine in each separate matrix. The ordered paths only increase coordinates on this support, ending at the lower corner of the square. No square edge occurs on its path.

We claim
$$
              E|Z_0-U_{01} Z_1|^2\le C R^{-2}.                    \tag{E6}
$$
The following estimates account for all derivatives in (E4). A nonzero derivative on any summand replaces one entry on each of a set of distinct edges. There are nine possible elementary insertion matrices per edge. All have operator norm one. For a fixed order we split the resulting sum into derivatives on paths alone and derivatives meeting a square, using $|u+v|^2\le2|u|^2+2|v|^2$.

For pure path derivatives on an edge set $S$, write $I_S$ for the sites whose path contains it. If this set is nonempty all paths in it have the same initial segment through the last marked edge by the tree property. Denote the original prefix by $A$ and the modified prefix by $A'$. The derivative sum is exactly
$$
                 A'A^\mathsf T\sum_{x\in I_S} w_x F_{32}(0,x).
$$
The multiplier has norm at most one pointwise. By (E3) the squared norm in expectation is at most $C R^{-p}|I_S|$. For $|S|=k$, summing $|I_S|$ costs at most $C R^p\binom{\lceil C R\rceil}{k}$ by counting at each site. Consequently the total in (E4) from paths alone is at most $C[(1+9/b)^{\lceil CR\rceil}-1]\le C R/b$.

For derivatives of order $k\ge2$ meeting a square, any fixed set $S$ can contribute at most $2k$ summands of this type, since each marked edge meets at most two squares of the orientation $32$. Cauchy–Schwarz costs a factor $2k$. Each squared summand is at most $C\delta^{-2}w_x^2$. The number of edge sets at one site is at most $4\binom{\lceil CR\rceil+4}{k-1}$ by first marking a square edge. Since $\sum w_x^2\le C$, the total is at most
$$
 C\delta^{-2}\sum_{k\ge2}k(9/b)^k
                  \binom{\lceil CR\rceil+4}{k-1}\le C R/b .
$$
The binomial bounds use $R/b=O(1)$ in (E2).

For first derivatives meeting the square, take an edge $e=(z,z')$ with insertion matrix $B$. In the frame at the configuration this insertion is $M=H_z B H_{z'}^\mathsf T$ for a positive traversal and $M^\mathsf T$ for a negative one. This formula differentiates the square factor alone, keeping all frame matrices fixed. Its contribution to the derivative of $H_{(0,x)}\phi(U_{32}(0,x))$ is $\phi$ of the product of this insertion with the three other $V$ links in path order. Replacing the three links by identity costs $O_2(\delta\sqrt R)$ by (C2). The leading vectors $\pm\phi(M)$ have opposite signs on the two adjacent squares. Extending the weights by zero, their sum after weighting has the factor $w_x-w_{x'}$ on adjacent sites. Thus the first derivatives on squares contribute at most
$$
 C b^{-1}\delta^{-2}
       \left(\sum_{x\sim x'} |w_x-w_{x'}|^2
                          +\delta^2 R\sum_x w_x^2\right)\le C R^{-2}.
$$
Together these bounds prove (E6).

## 4. The signal at one time

Let $a$ be a fixed unit color, $A=a\cdot Z$. We prove for some constants $\lambda,c>0$
$$
                   P\{|A|\ge\lambda R^{-1/2}\}\ge c .             \tag{E7}
$$
Choose real smooth compactly supported one-form profiles $Y_j$ on $\mathbb R^d$ such that
$$
 m_*=\int_{\mathbb R^p}\psi(u)
       (\partial_3Y_2-\partial_2Y_3)(0,u)\,du>0.
$$
Here the indices include time as $1$. For example take $Y_3=0$ and $Y_2=-\partial_3\psi$ times a time cutoff equal to one at zero, with all other components zero. Set
$$
 y_e=R^{-p/2}Y_j(z/R)\quad(e=(z,z+e_j)),\qquad
 \mathcal Y=\sum_e y_e L_e^a,
$$
where $L_e^a U_e=\delta H_z^\mathsf T [a]_\times H_z U_e$. Thus $\sum y_e^2\le C R$ and $\sum_\square |(\mathrm d y)_\square|^2\le C/R$. With $D_\square=3-\operatorname{tr} U_\square$ define the score
$$
                  T=b\,\mathcal Y\sum_\square D_\square ,
$$
using only squares meeting the finite support. Each summand of the vector field has zero Haar divergence as in (10). Conditional Haar integration on a finite set containing all these links and paths gives
$$
 E[\mathcal Y f]=E[fT],\qquad E[T^2]=E[\mathcal Y T].             \tag{E8}
$$

To bound the variance, first note that for every path to a vertex $z$ in the ordered tree
$$
       \mathcal Y H_z=\delta\bigg(\sum_{e\in\mathrm{path}(z)}
                      \!\!\pm y_e\bigg)[a]_\times H_z .
$$
This follows by differentiating each step, including the reverse-step sign. In particular the directions $H_z^\mathsf T[a]_\times H_z$ have derivative zero. At any given configuration, in computing the first two variations of the square trace we may therefore keep the frame matrices fixed at their initial values, using the variation $\exp(t\delta y_e[a]_\times)V_e$ on each positive step and its transpose on a reverse step.

For a square write $c_j$ for its four signed $y$ values in path order. Move the inserted exponentials to the left through the unperturbed links, giving the product
$$
           \prod_{j=1}^4\exp(t\delta c_j [u_j]_\times)\, Q_\square ,
$$
where $u_j$ is the corresponding prefix applied to $a$, with the prefix through the step for a reverse edge. By (C2), $\|u_j-a\|_2\le C\delta\sqrt R$ on the relevant box. Up to the common $\delta^2$ factor the second derivative of the product is
$$
 \left(\left[\sum_j c_j u_j\right]_\times^2
       +\sum_{j<k}c_j c_k \big[[u_j]_\times,[u_k]_\times\big]\right) Q_\square .
$$
The first term in absolute trace has expectation at most $C[(\sum c_j)^2+\delta^2 R\sum c_j^2]$. The commutator is skew, so its trace against the identity vanishes. Use $\|Q_\square-I\|_2\le C\delta$ from (6) and $\|u_j\times u_k\|_2\le C\delta\sqrt R$ to bound this contribution by $C\delta^2\sqrt R\sum c_j^2$. Since $b\delta^2=1/2$, (E8) yields
$$
 E[T^2]\le C\left(\sum_\square |(\mathrm d y)_\square|^2+
                         \delta^2 R\sum_e y_e^2\right)\le C/R .     \tag{E9}
$$

In $\mathcal Y A$ the derivatives of the tree transports in (E5) are perpendicular to $a$. On each square differentiation gives the signed coboundary in color $a$, with an $L^1$ error at most $C\delta\sqrt R\sum |c_j|$, by the same prefix estimate and $\phi([a]_\times)=a$. Thus
$$
 \mathcal Y A=m_R+\mathcal E,\qquad
 m_R=\sum_x w_x(\mathrm d y)_{32}(0,x)
       =R^{-1}(m_*+o(1)),\qquad E|\mathcal E|\le C\delta\sqrt R .
$$
Here $\sum_x|w_x|\sum |c_j|\le C$ by the chosen scaling and the formula for $m_R$ follows by smooth Riemann sums. Choose $c_0$ small and then $R$ large to have $m_R\ge m_*/(2R)$ and $E|\mathcal E|\le m_*/(16R)$.

Choose a smooth real function $f$ with $0\le f'\le1$, with $f'=1$ on $[-h,h]$, $f'=0$ outside $[-2h,2h]$, and $f(0)=0$, for $h=\lambda R^{-1/2}$. Equations (E8) and (E9) give
$$
 m_R P(|A|\le h)\le 2h\,\|T\|_2+E|\mathcal E| .
$$
Choosing $\lambda>0$ small gives (E7). This scalar test is used only for the signal estimate and does not have to transform covariantly.

## 5. Bounded endpoints and bending

At each time define the covariant field $W=Z/\max(h,|Z|)$ using the same spatial paths in that slice. The map is the Euclidean projection onto the unit ball applied to $Z/h$, hence is $h^{-1}$-Lipschitz and commutes with all rotations. Put
$$
 g_n^W=E\,W_0^\mathsf T U_{0\to n e_1} W_n .
$$
By (E6), (E7) and time translation,
$$
       1\ge g_0^W\ge c,\qquad 2(g_0^W-g_1^W)\le C/R .
$$
Both Gram statements of §3 hold for this field, because its entire support lies in its time slice and it transforms at that slice's origin. Consequently for $R$ sufficiently large, successive ratios are positive and nondecreasing, and
$$
                         g_n^W\ge c\exp(-Cn/R) .                   \tag{E10}
$$

The bending argument in §3 applies for every $n\ge 3R$. Indeed all links used by $W_0$ lie in $x_1=0$, $0\le x_2\le 2R+1$. In the first half-space $x_1\ge x_2$ take the path to $n e_1$ ending in $W_n$ and use as the second test the reflection of $W_0$ under $x_1=x_2$. Its support has $x_2=0$, $x_1\ge0$. At the next reflection, the two endpoint fields based at $n e_1$ and $n e_2$ have support in $x_1+x_2\ge n$. The bent path lies in $x_1+x_2\le n$. Their vector norms are at most one and the same two Cauchy–Schwarz bounds give $w_{n,n}\ge (g_n^W)^4/3$. For $n=\max(r,s)\ge3R$ the constant factor, including the fraction of good coordinate planes after the finite symmetry average, is absorbed into $\exp(-C'n/R)$ by (E10). The other planes have nonnegative expectations as in §3.

For $n\le 3R$ take the ordered frame rooted at the starting corner of the rectangle. The $L^2$ distance between the loop product and identity is at most $C n\delta\sqrt R$ by telescoping (C2) on the perimeter, in every plane. Since $1-\operatorname{tr}Q/3=\|Q-I\|_{\rm F}^2/6$, the loss is at most $C\delta^2 R n^2$. Decrease $c_0$ to make this at most $1/2$. The loss is also at most $C'n/R$, proving the same exponential inequality for these rectangles. Finally take $R=\lfloor c_1 b^{1/3}\rfloor$ with $c_1$ small and fixed. This gives (E1) for large $b$. The bounded range $1\le b\le b_0$ follows from (4) and (5) by increasing the constant. The ordered static potential bound follows as in §6.

## References


1. Ron Nissim, *Perimeter law lower bound for center-neutral Yang–Mills theories*, repository revision 761039e3179793740c887f16e8b42b4b1579ce6b, Assumption 1.6, Theorem 1.9 and §2. [Source at the pinned revision](https://raw.githubusercontent.com/rn9801/Perimeter-law-lower-bound-for-center-neutral-Yang-Mills-theories/761039e3179793740c887f16e8b42b4b1579ce6b/paper/main.pdf).

2. Companion notes on the SU(2) plaquette correlation, ordered frames and integration by parts and time differences with a compact frequency cutoff. The vector-field argument above includes all model-specific changes needed here.
