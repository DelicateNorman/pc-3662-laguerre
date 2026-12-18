# One ancillary qubit: the sharp universal constant is one quarter

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Physics Commons PC-3662 / Partial solution / 18 December 2026

## 1. Statement

In the success-probability part of PC-3662 [1], let $q_d^{(r)}$ be the best guarantee when the pure ancilla has dimension $r$: for every finite POVM $M$ on $\mathbb C^d$, randomize a single projective measurement on $\mathbb C^d\otimes\mathbb C^r$ and relabel to obtain
$$
 (qM_1,\ldots,qM_n,(1-q)I_d)
$$
on the input. The problem's $q_d$ is $q_d^{(2)}$. Each branch may have state-dependent failure; only the final failure effect is prescribed.

**Theorem 1.** For every fixed integer $r\ge2$,
$$
 \boxed{\displaystyle\inf_{d\ge3} q_d^{(r)}
   =\lim_{d\to\infty} q_d^{(r)}
   = \left(1+\frac1{\sqrt{r-1}}\right)^{-2}.}           \tag{1}
$$
In particular **one quarter** is the largest dimension-independent guarantee for one auxiliary qubit. Every finite dimension does strictly better. More precisely, with $m=(r-1)d+1$ and $\lambda_{d,m}$ the largest zero of
$$
 P_{d,m}(x)=\sum_{s=0}^d (-1)^s\binom ds
 \frac{m(m-1)\cdots(m-s+1)}{m^s}x^{d-s},
$$
we have
$$
 q_d^{(r)}\ge\lambda_{d,m}^{-1}\ge(1+\sqrt{d/m})^{-2}.                \tag{2}
$$
The empty product is one. These polynomials are rescaled associated Laguerre polynomials, but no asymptotic formula for their zeros is needed.

**Theorem 2.** An explicit finite-dimensional obstruction for $d=3b+s$, $0\le s<3$, is
$$
 q_d\le 1-\frac{3b-s}{5d}.
 \tag{3}
$$
For one block we sharpen this to $\lambda_{3,4}^{-1}\le q_3\le(4-\sqrt3)/3$ (§8). For every positive multiple of 15 the particular POVM used in (3) has **exact** one-qubit success probability $4/5$. It is not asserted worst possible.

**Scope and earlier work.** Kotowski and Oszmaniec [2, Result 1, Theorem 5] proved $1/8$ for a qubit and $1-\Theta(r^{-1/2})$ as a guarantee for large $r$ via partitions. We instead select a list for each separating functional, then use convexity. Qian [3] gives a finite algebraic procedure, the support-plus-failure-rank constraint used below and explicit obstructions including $5/6$ for $d=3$. We use that constraint with generic nullity and a uniform random matrix estimate for the asymptotic converse, and with direct sums for (3). Neither the exact $q_d$ at each finite $d$ nor the no-ancilla depolarizing visibility $c_d$ is resolved here.

## 2. Branches and separation

Spectrally refine each effect to rank one, discard zeros, and write $M_i=a_i u_i u_i^*$ with $u_i$ unit, $a_i>0$. Coarse graining a simulation preserves its success probability. For a vector of nonnegative coefficients $b$, put
$$
 S_b=\sum_i b_i u_i u_i^*,\qquad F_b=I-S_b .
$$
The branch test of [3] is
$$
 F_b\succeq0,\qquad |\operatorname{supp}b|+\operatorname{rank}F_b\le rd.       \tag{4}
$$
Indeed one can pre-sample any classical relabeling and refine a projective measurement to a basis. Compress the basis to the fixed input subspace. Each compressed success ket must be parallel to its target: the expected contribution outside the target line is nonnegative with mean zero. This holds simultaneously almost surely since there are finitely many labels. The failure kets must span the range of $F_b$, proving necessity in each deterministic branch. Conversely the success kets $\sqrt{b_i}u_i$ and a spectral decomposition of $F_b$ make a Parseval frame. Pad to $rd$ rows and extend its analysis isometry to a unitary. This implements (4) with the fixed ancilla.

Let $K$ be the convex hull of (4). It is compact: $b_i\le1$, and the branch constraints are closed by taking the finite union over allowed supports and rank bounds. Randomization gives exactly $K$, even for a continuous initial choice. It is downward closed in the nonnegative orthant by independently diverting a fraction of each success label to failure. This argument applies to the **convex hull**, without assuming the rank constraint survives a coordinate decrease in the same deterministic branch. Our goal is $qa\in K$.

It suffices to test support inequalities against strictly positive vectors $y$. For a general real separator one can replace negative components by zero, since downward closure leaves the support value unchanged and $qa\ge0$. Approximate nonnegative vectors by strictly positive ones.

## 3. Payoff-adapted interlacing

Fix such a $y$ and write $W=\sum_i a_i y_i$. Make $m$ independent draws of the following random vector $v$:
$$
 \Pr(i)=\frac{a_i y_i}{W},\qquad v=\sqrt{\frac{W}{m y_i}}\,u_i.
 \tag{5}
$$
Then $\mathbb E vv^*=I/m$ and $\mathbb E\|v\|^2=d/m$. No upper bound on the realized lengths is required.

By Marcus, Spielman and Srivastava [4, Theorems 3.4, 4.1, 4.5 and the proof of 1.4], some list of draws has
$$
 \left\|\sum_{\ell=1}^m v_\ell v_\ell^*\right\|
 \le \lambda_{\mathrm{root}}\left(\mathbb E\det(xI-\textstyle\sum_\ell v_\ell v_\ell^*)\right)
 \le (1+\sqrt{d/m})^2 .
$$
Here $\lambda_{\mathrm{root}}$ denotes the largest zero. The middle polynomial equals $(1-\partial_x/m)^m x^d=P_{d,m}(x)$ by the mixed characteristic polynomial identity with every covariance $I/m$. In particular the zero in (2) is real, positive and at least one (the mean of the roots is one).

Let $z_i$ sum the squared lengths drawn at label $i$ with repetitions, and $L=\|S_z\|>0$. Then $b=z/L$ obeys (4): at most $m$ labels occur and $S_b$ has eigenvalue one, so the failure rank is at most $d-1$. This saturation is why the extra draw in $m=(r-1)d+1$ is allowed. Crucially **every** list before rescaling has the very same payoff
$$
 y\cdot z=\sum_{\ell=1}^m W/m=W .
$$
Thus $\max_{b\in K} y\cdot b\ge W/\lambda_{d,m}$. Separation proves (2). The list may depend on $y$; the final mixture obtained by separation works for every outcome simultaneously. The construction is existential, not a complexity bound.

## 4. Generic frames allow only $(r-1)d+O_r(\sqrt d)$ successes per branch

Fix $r\ge2$ and consider sufficiently large $d$. Generate $N=d^2$ independent **real** columns $g_i$ of length $d$ with independent normal entries of variance $1/d$ and mean zero. Put
$$
 W_0=\frac{d}{N}\sum_i g_i g_i^\top,\qquad
 M_i=\frac{d}{N}W_0^{-1/2}g_i g_i^\top W_0^{-1/2}.
 \tag{6}
$$
These form a POVM almost surely, viewed on the complex space. Complex simulators are allowed. In every branch the successful effects are nonnegative multiples of these rays. Undo the congruence and absorb the scalings, writing
$$
 T=\sum_i w_i g_i g_i^\top\preceq W_0,\qquad
 |\operatorname{supp}w|+\operatorname{rank}(W_0-T)\le rd .
 \tag{7}
$$
The weights are real and nonnegative even for complex simulators. For any simulation at success $q$, averaging over its branches gives $\mathbb E_{\rm branch}w_i=qd/N$ for every $i$. In particular
$$
 qd=\mathbb E_{\rm branch}\sum_i w_i .                   \tag{8}
$$
This identity concerns the coefficients after undoing the congruence, not the trace before whitening.


Fix a proposed support $J$ of size $j\le rd$ and condition on its columns. The remaining columns number at least $d$ for large $d$. Consequently $W_0$ has a density on real symmetric matrices. To see this directly, the remaining rectangular matrix $H$ has full row rank almost surely by the minor test. The derivative of $H\mapsto HH^\top$ is onto there: for symmetric $D$ use increment $D(HH^\top)^{-1}H/2$. Local submersion coordinates and integration over the spare coordinates imply absolute continuity, unchanged by the fixed shift and scaling.

The set of symmetric matrices of nullity at least $s$ has codimension $s(s+1)/2$. Indeed at each exact rank $t\le d-s$ choose a nonsingular principal $t$-block (one exists by the coefficient of degree $d-t$ of the characteristic polynomial). That block and the off-diagonal rectangle determine the rest by zero Schur complement, giving $t(t+1)/2+t(d-t)$ parameters, including the trivial rank-zero case. Adding the span of the $j$ fixed projectors increases dimension by at most $j$: these smooth parametrizations plus $j$ coefficients have measure-zero image if the parameter count is below ambient dimension, by a countable cover by compact boxes. Thus almost surely **no** choice of weights gives nullity $s$ when $s(s+1)/2>j$. There are only finitely many supports and ranks at each $d$.

It follows from (7) that, simultaneously over all branches,
$$
 j\le(r-1)d+\sqrt{2rd}.
 \tag{9}
$$
We may pad supports by zero coefficients to size $m_d=(r-1)d+\lceil\sqrt{2rd}\rceil$. Write $\alpha=r-1$, so $m_d/d\to\alpha\ge1$.

## 5. A uniform spectral bound

Let $G_J$ denote the matrix of the columns indexed by $J$, and $\bar w$ the mean on its padded support. For every fixed $K>0$ and $\epsilon>0$, with probability tending to one we have simultaneously for all $|J|=m_d$ and all $w\in[0,K]^{m_d}$,
$$
 \left\|G_J\operatorname{diag}(w)G_J^\top\right\|
 \ \ge\ \bar w(1+\sqrt\alpha)^2-\epsilon .              \tag{10}
$$
The order of quantifiers matters: the simulator knows the columns before choosing either the subset or its weights. We prove (10) using an average near the spectral edge so concentration beats the number of supports.

### Many large singular values in expectation

For a fixed $J$ abbreviate $G=G_J$, $m=m_d$. Let
$$
 D_h(w)=\frac1h\sum_{j=1}^h
 \lambda_j^\downarrow(G\operatorname{diag}(w)G^\top).
$$
For every $\gamma>0$ there exists $\rho>0$ so that for $h=\lfloor\rho d\rfloor$ and large $d$,
$$
 \mathbb E D_h(\mathbf 1)\ge (1+\sqrt\alpha)^2-\gamma .                \tag{11}
$$

Here is a direct argument. By left and right orthogonal transformations $G$ has the singular values of a lower bidiagonal matrix with diagonal entries $\chi_{m-i+1}/\sqrt d$ in positions $(i,i)$ and subdiagonal entries $\chi_{d-i}/\sqrt d$ in positions $(i+1,i)$ (and extra columns zero). Here $\chi_n$ is the length of a standard real Gaussian in dimension $n$. Rotate the first row onto its first coordinate. Conditional on that row the other rows are still independent isotropic Gaussians, so the rest of the first column is independent of the trailing rectangle. Rotate that column tail to its first coordinate. The new trailing rectangle again has independent Gaussian entries by the same conditional invariance. Repeat on the rectangle; no previous nonzero entries are disturbed.

Choose an integer $L\ge2$ and $0<\beta<1$, taking $\rho=\beta/L$. In the right space of this bidiagonal matrix take normalized constant vectors on the first $h$ consecutive disjoint intervals of length $L$. They are orthonormal. Inside each interval all but its first row contribute a square of a sum of diagonal and subdiagonal entries divided by $L$. By Jensen the expected square is at least the square of the expected sum. For the involved indices the diagonal and subdiagonal means are bounded below by $\sqrt{\alpha-\beta}-o(1)$ and $\sqrt{1-\beta}-o(1)$ respectively, since $\mathbb E\chi_n/\sqrt n\to1$ by $\mathbb E(\chi_n^2/n-1)^2=2/n$ and $|\sqrt x-1|\le|x-1|$.

The average squared image norm of any such orthonormal set is at most $D_h(\mathbf1)$ by the variational principle. Its expected value therefore gives
$$
 \liminf_d\mathbb E D_h(\mathbf1)
 \ge (1-1/L)(\sqrt{\alpha-\beta}+\sqrt{1-\beta})^2 .
$$
Choosing $L$ large and $\beta$ small proves (11), with $\rho$ fixed before increasing $d$.


### From a fixed weight vector to all choices

The function $D_h(w)$ is convex in $w$ by maximizing the normalized trace over rank-$h$ projections. Its expectation is symmetric under permutations of the columns. Averaging permutations and applying Jensen therefore gives
$$
 \mathbb E D_h(w)\ge \bar w\,\mathbb E D_h(\mathbf1).
$$
Moreover $f=\sqrt{D_h(w)}$ is the maximum of
$\|\Pi G\operatorname{diag}(\sqrt w)\|_{\rm F}/\sqrt h$ over these projections $\Pi$. In the underlying **standard** Gaussian coordinates $\sqrt d\,G$, it is Lipschitz with constant at most $\sqrt{K/(dh)}$. Gaussian concentration [5, Proposition 5.34, applied also to $-f$] gives
$$
 \Pr(|f-\mathbb E f|>t)\le2\exp(-dh t^2/(2K)),\qquad
 \operatorname{Var}f\le 4K/(dh).
$$
The second estimate follows by integrating the first. Thus $(\mathbb E f)^2\ge\bar w[(1+\sqrt\alpha)^2-\gamma]-4K/(dh)$. Also $(\mathbb E f)^2\le\mathbb E\operatorname{Tr}(G\operatorname{diag}(w)G^\top)/h\le Km/h$, bounded for our fixed $\rho$.

Choose $\gamma$ so $K\gamma<\epsilon/4$, then $\rho$ from (11), then a small **constant** $t>0$ with $2t\sqrt{Km/h}<\epsilon/4$ for large $d$. Except with probability $\le2\exp(-c d^2)$ for some $c>0$, $D_h(w)\ge(\mathbb E f)^2-2t\mathbb E f$. Union bound over all supports and a coordinate grid of constant mesh $\delta>0$ including zero. There are at most $N^m(1+K/\delta)^m=\exp(O(d\log d))$ choices, so the bound holds for all grid choices with probability tending to one. Use grid multiples not exceeding $K$ and round **down** coordinatewise. The matrix increases in the semidefinite order when restoring the weights; the mean loss is at most $\delta$. Taking $\delta(1+\sqrt\alpha)^2<\epsilon/4$, and using that the norm dominates $D_h$, proves (10).

## 6. Finishing the converse

With probability tending to one, $\|W_0\|\le1+o(1)$ and $\min_i\|g_i\|^2\ge1/2$. For example apply [5, Corollary 5.35] to the transpose of the $d$ by $N$ standard Gaussian matrix, taking deviation $\sqrt d$ and dividing the singular value by $\sqrt N$. Squaring yields the bound $(1+2/\sqrt d)^2$ for $W_0$. For each column the lower tail follows by Markov applied to $\exp(-\chi_d^2/2)$, giving probability at most $e^{d/4}2^{-d/2}$, enough for a union bound.

Each summand in (7) satisfies $w_i g_i g_i^\top\preceq W_0$, so $K=4$ suffices for large $d$. Intersect these events with (9) and (10) at fixed $\epsilon>0$. There exist frames satisfying all of them, and every branch then has
$$
 \frac1d\sum_i w_i
 \le \frac{m_d}{d}\,\frac{(1+2/\sqrt d)^2+\epsilon}{(1+\sqrt\alpha)^2}.
$$
Averaging by (8) proves the same upper bound for the success of **any** simulation of such a frame. Since $q_d^{(r)}$ must work for this POVM too, taking $\limsup$ and then $\epsilon\downarrow0$ gives the upper bound $\alpha/(1+\sqrt\alpha)^2$. This matches (2), proving (1). The argument yields an asymptotically extremal random family, not a claim that a sampled finite instance is extremal. The use of real rays did not restrict the implementing measurements.


\newpage

## 7. A finite obstruction with a sharp block budget

In a three-dimensional block take the nine Hesse rays, the cyclic shifts of
$(0,1,-\omega^j)/\sqrt2$ for $j=0,1,2$ with $\omega=\exp(2\pi i/3)$. Their projectors $P_i$ satisfy $\sum_iP_i=3I$ and $\operatorname{Tr}P_iP_j=1/4$ for distinct indices by direct multiplication. Use effects $P_i/3$, as in [3]. For a single branch restricted to this block, let
$$
 S=\sum b_iP_i\preceq I,\quad T=\operatorname{Tr}S,\quad
 m=|\operatorname{supp}b|,\quad C=m+\operatorname{rank}(I-S).
$$
Here $b_i\ge0$; the letter $m$ is local to this section. We claim
$$
                   5T\le C+6.                        \tag{12}
$$

For $m>0$,
$$
 T\ge \operatorname{Tr}S^2
 = (T^2+3\sum b_i^2)/4\ge (1+3/m)T^2/4 .
$$
Thus $T\le 4m/(m+3)$. In particular $S=I$ requires all nine labels. The cases $m=0,1,2,3,7,8,9$ of (12) follow at once, using $C\ge m+1$ for $1\le m<9$ and $T\le3$. For $4\le m\le6$ suppose $T>(m+7)/5$. Then $2<T\le3$. The maximum sum of squares of three eigenvalues in $[0,1]$ of sum $T$ is $2+(T-2)^2$, by concentrating at the endpoints. Hence
$$
 (1+3/m)T^2/4 \le 2+(T-2)^2 .
$$
This fails already at $(m+7)/5$ and at $3$ for each of $m=4,5,6$; the right minus left is convex, hence negative throughout. This proves (12).

Take a direct sum of $b$ Hesse blocks and a projective measurement on $s$ extra coordinates (separate labels throughout). The success and failure operators are block diagonal by the ray restriction, even if the implementing basis mixes blocks. Thus costs add, with total at most $2d$; the extra coordinates use at least $s$ by the rank of their identity. Averaging (12) gives $15bq\le2d-s+6b=12b+s$, which implies (3) (or sum the branch trace bound with trace at most $s$ on the remainder).

If $s=0$ and $5\mid b$, in each branch take $2b/5$ uniformly chosen blocks in full at cost nine apiece. In every remaining block choose one of the three cyclic shifts uniformly, using its three projectors with weight $2/3$ each. Their sum with those weights is the coordinate-plane projection, so cost is four with the rank-one failure. Total cost is $6b$. The low-cost rule averages to $2/3$ times the Hesse POVM. Thus $q=2/5+(3/5)(2/3)=4/5$ is attainable by (4), as claimed.

## 8. Exact one-qubit threshold for a single Hesse block

For a single block $C\le6$ implies $m\le5$. If $m\le4$ the argument above gives $T\le11/5$. If $m=5$ failure has rank one, so $I-S=\tau H$ for a rank-one projector $H$, $\tau=3-T>0$. On the four omitted rays $i\in J$,
$$
 \tau\operatorname{Tr}(HP_i)=1-T/4=(1+\tau)/4 .
$$
Thus $1+1/\tau\le\|\sum_{i\in J}P_i\|$. The norm is at most $(3+\sqrt3)/2$. To see this, each sum of four has trace four and trace of square seven. Its determinant is at most $3/2$ by Cauchy–Binet: each of the four triple Gram determinants is at most $3/8$. Indeed the cyclic product of three distinct ray inner products is $-\omega^s/8$ for some integer $s$. This follows since each inner product between distinct displayed vectors is minus a cube root divided by two, including within one shift where $1+\omega=-\omega^2$. The Gram determinant is $1-3/4$ plus twice the real part of this product. The four-sum characteristic polynomial is therefore at least
$$
 x^3-4x^2+\tfrac92x-\tfrac32=(x-1)(x^2-3x+\tfrac32)
$$
on the real line, strictly positive beyond $(3+\sqrt3)/2$. Hence $\tau\ge\sqrt3-1$ and $T\le4-\sqrt3$ in all cases.

For equality number the projectors by $3i+j$ for $i,j=0,1,2$, where shift $i$ moves the first $i$ entries to the end. Use weights $1-1/\sqrt3$ at $2,5,6,7$ and $1/\sqrt3$ at $8$, zero elsewhere. Direct multiplication gives $(I-S)^2=(\sqrt3-1)(I-S)$ with trace of $I-S$ equal to $\sqrt3-1$. Thus failure is positive of rank one. Average over cyclic coordinate shifts and diagonal powers of $\operatorname{diag}(1,\omega,\omega^2)$. They act transitively on the nine projectors, so each average coefficient is $T/9$. This attains success $(4-\sqrt3)/3$ by (4), and the trace upper bound proves equality for this POVM. Consequently
$$
 q_3\le(4-\sqrt3)/3=0.755983\ldots .
$$

## 9. Checks

The accompanying exact checks compare the coefficients with the Laguerre convention and isolate the largest roots. In particular
$$
 P_{3,4}(x)=x^3-3x^2+9x/4-3/8,\qquad
 0.51554560<1/\lambda_{3,4}<0.51554561 .
$$
For a test of (5), use the six rays $(e_i\pm e_j)/\sqrt2$, $1\le i<j\le3$, with weights $1/2$ and payoffs $1,\ldots,6$ in the order of the script. The 126 unordered lists of length four have identical pre-scaling payoff $21/2$. Averaging their characteristic polynomials with the exact multinomial weights gives $P_{3,4}$. Of these lists 28 have operator norm at most $19/10$, below the largest zero. This check does not substitute for the interlacing theorem for general payoffs.

The check also verifies the Hesse branch, including its unitary orbit average. A separate numerical stress test selects short columns after seeing the whole frame and checks both variational formulas and permutation averaging. It deliberately constructs positive failure matrices with excessive rank cost: positive semidefiniteness alone would not suffice. No simulation is used to infer an asymptotic limit. The problem has no official checking program.

## References

1. [Physics Commons PC-3662](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3662), optimal visibility and postselection probability for projective simulation of POVMs.
2. M. Kotowski and M. Oszmaniec, [Pretty-good simulation of all quantum measurements by projective measurements](https://arxiv.org/abs/2501.09339), Result 1 and Theorem 5.
3. Q. Qian, [PC-3662 #3071](https://github.com/OpenRSI-Foundation/physics-commons/issues/3071), [success test and quantitative obstruction](https://github.com/QingyunQian/OpenProblemHunter/blob/5defca21e4f76f2620b38bea1211bc4997baef01/problems/PC-003662-simulation-threshold-roots/proof.md).
4. A. W. Marcus, D. A. Spielman and N. Srivastava, [Interlacing Families II: Mixed Characteristic Polynomials and the Kadison-Singer Problem](https://arxiv.org/abs/1306.3969), Theorems 1.4, 3.4, 4.1, 4.5 and 5.1.
5. R. Vershynin, [Introduction to the non-asymptotic analysis of random matrices](https://arxiv.org/abs/1011.3027), Proposition 5.34 and Corollary 5.35.
