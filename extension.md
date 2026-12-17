# Different fluctuation rates and static orientation domains

The [original calculation](method.md) used a common exponential decay time and Gaussian amplitudes. Here we keep its equal-time current covariance and transfer matrices and change the dynamics. This separates the assumptions on the field at one muon from the assumption that the neutron and muon samples share the same currents.

## A bound in both directions

At one site write $B(t)=\sum_i L_i X_i(t)$ with real vectors $L_i$ in tesla. The $X_i$ are independent stationary scalar processes of unit variance. Each is either a standard Ornstein–Uhlenbeck diffusion with decay rate $\nu_i$ or a symmetric sign switching at rate $\nu_i/2$. In both cases the autocorrelation is $\exp(-\nu_i |t|)$. We allow different rates and different field directions. The spin starts along the longitudinal field axis, independently of these processes.

Use [the original loss observable and precession convention](polarization.md). Put $R=\sum_i L_iL_i^T$, $r=\operatorname{tr}R$, $T=R_{xx}+R_{yy}$, $\nu_*=\min_i\nu_i$ and
$$
D=\max_i\left(s+\nu_i+\frac{(\gamma H)^2}{s+\nu_i}\right)
   +\frac{2\gamma^2 r}{s+2\nu_*}.
$$
For any finite collection,
$$
\frac{\gamma^2 T}{sD+\gamma^2r}\ \le\ \mathcal L_s\ \le\
\frac{\gamma^2 T}{s(s+\nu_*)+\gamma^2 T}.
$$

To prove this, use the product orthonormal basis of normalized Hermite polynomials for the Gaussian coordinates and $1,X_i$ for each sign. Index functions by multi-indices $k$, with entries 0 or 1 on sign coordinates. The negative Markov generator $N$ has eigenvalues $\nu\cdot k$. For signs this follows by applying the flip generator to $X_i$. Both processes are reversible. Thus the same conditional-spin argument gives
$$
(s+N-A_H-A_B) f=e_z,\qquad e_z^T c=\sum_k(s+\nu\cdot k)|f_k|^2,\qquad c=\mathbb E f.
$$
Here $f_k$ are expansion coefficients. The bound $|f|\le1/s$ makes $A_B f$ square integrable, and the projected equations then put $Nf$ in the same space.

Let $\Pi_j$ project onto total degree $j$. Multiplying by a sign toggles its index and multiplying by a Gaussian coordinate raises or lowers its index by one. Consequently
$$
A_B c=(s+N-A_H)\Pi_1 f-\Pi_1 A_B\Pi_2 f,\qquad
\sum_i\|\Pi_1 X_i\Pi_2 f\|^2=2\|\Pi_2 f\|^2 .
$$
Indeed the squared lowering coefficient is $k_i$ for both types of modes. For a fixed $i$ distinct indices still give orthogonal outputs. The second term has norm at most $|\gamma|\sqrt{2r}\,\|\Pi_2 f\|$. On the degree-one coordinate $i$, skew symmetry bounds the squared norm of $s+N-A_H$ by $(s+\nu_i)^2+(\gamma H)^2$. Dividing by the energy weight $s+\nu_i$ gives the maximum in $D$. The degree-two weight is at least $s+2\nu_*$. Applying Cauchy–Schwarz to these two contributions gives
$$
c^T\gamma^2(rI-R)c\le D(e_z^T c-s|c|^2).
$$
The positive-metric argument of the original proof yields the lower bound. For the upper bound, the degree-zero equation gives
$$
\mathcal L_s=\langle A_B e_z,\Pi_1 f\rangle,\qquad
(s+\nu_*)\|\Pi_1 f\|^2\le e_z^T c-s|c|^2\le\mathcal L_s(1-\mathcal L_s)/s.
$$
Use $\|A_B e_z\|^2=\gamma^2 T$ and Cauchy–Schwarz. This also covers zero transverse fields.

Countably many modes of finite summed variance follow by truncation, using the supremum and infimum in place of extrema. The fields converge in mean square. For two fields coupled on the same space, the difference between spin trajectories at time $t$ is bounded by $|\gamma|$ times the time integral of the field difference in norm, by orthogonality of spin propagation. Thus the expected spins converge at fixed time and bounded convergence applies to the exponential average. With finite spatial correlation lengths the lattice transfer has finite variance because its closed-cell fields decay at least as inverse distance cubed and the spatial correlation kernel is summable.

[The direct test](modes.py) works in the sign-state basis. It solves one three-component precession equation per sign configuration coupled by the actual flip rates. For a single transverse mode of amplitude $b$, eliminating the two opposite conditional spins gives loss $\gamma^2 b^2/[s(s+\nu+(\gamma H)^2/(s+\nu))+\gamma^2 b^2]$. This tests both the factor of two in the flip convention and the frequency units. The result does not apply to arbitrary non-Markov processes merely because their autocorrelation is exponential.

## Spatial and temporal hypotheses

Use the equal-time spatial covariance of the [transfer calculation](method.md). Its positive-semidefinite factorization supplies linear coefficients for independent modes. For example, taking independent coordinates in a square root of the lattice covariance and assigning each its own decay rate realizes these hypotheses. The muon and neutron transfers must act on the same modes. At a given neutron setting each mode contributes a nonnegative amount to each projected variance before energy weighting. Spatial stationarity of the two-time statistics is natural and can be implemented by assigning equal rates to translated copies. Only the equal-time spatial covariance and the bounds on all component acceptances enter the estimates.

For a Gaussian energy window of FWHM 1 meV, a Lorentzian of HWHM $\hbar\nu_i$ has peak-normalized acceptance at least 0.999587 for 3–15 ns correlations. Assume every mode contributes a fraction in $[a,1]$, $a=0.9995$, to each of the relevant variance measurements. This includes fully integrated equal-time constraints. It is a sensitivity assumption about energy acceptance and common polarization-channel calibration, without a measured energy resolution function for each instrument. Under the D7 setting apply one energy window to all spin-flip channels before combining them. Otherwise a subtraction of unequally weighted large channels need not isolate the vertical component.

Denote equal-time D7 projected variances by $U,V$ and the accepted ones by $U',V'$. Since $aU\le U'\le U$ and $aV\le V'\le V$, the measured tilt interval implies
$$
a\tan^2 22^\circ\le 2V/U\le \tan^2 58^\circ/a.
$$
The equal-time (100) intensity is at least the observed lower limit of 0.6 mb/f.u. A measured (101)/(100) ceiling $q$ implies an equal-time ceiling $q/a$. These one-sided relaxations need no common temporal profile. The former central neutron examples use the elastic approximation. They can also be realized exactly with one common rate and identical energy windows by dividing the covariance by the common acceptance.

## What counts as a domain

For a static orientation domain choose one of the two geometries $d=\pm1$ and one overall sign. Only the geometry is frozen. Its current amplitudes still fluctuate with zero mean. Use the **full** common per-domain covariance $C$ on that one orientation. All domains have the same $C$ and the same spatial widths, with the two parity blocks uncorrelated at equal time. Domain boundaries are neglected in both transfers. This excludes arbitrary variation of current power with position, nonmagnetic fractions and changes induced locally by a muon. The neutron setting is averaged incoherently over macroscopic domains. Each has the same equal-time forms after transverse resolution integration and the assumed equal twinning. The sign disappears on squaring.

Reflect a site about $x=0$, $y=0$ or $z=1/2$ in fractional coordinates. If the coordinate signs are $(s_x,s_y,s_z)$, the orientation becomes $d s_xs_y$. Each current path acquires the same overall sign $s_y$ from its normalization, with an extra factor $s_z$ on odd modes. The field transforms as an axial vector. The diagonal field variances are therefore unchanged after relabelling the orientation, because the parity blocks have zero cross covariance. Reflection in $y$ fixes the apical site, making its two bounds identical. [domains.py](domains.py) compares the full covariance transformation on a small box.

For each site use the loss inequality separately on each domain and partner **before** averaging. The mean of the two directional lower bounds applies when the two effective directions are equiprobable at the site. This holds for equal orientation weights conditional on each partner, or for balanced reflected partners conditional on each orientation. Marginal balance alone is insufficient if partner and orientation are correlated. Arbitrary weights are covered by the smaller one. This allows correlations between the preferred stopping partner and the geometry. The only fractions still needed are the total chain and apical populations. For fluctuating superpositions use the summed field covariance at that site. With any orientation power split and common normalized covariance, the scalar lower bound is a ratio of weighted sums, hence at least the smaller directional bound. Equal power reproduces the original superposition.

## Optimization with a second intensity

For $s=10^6$ s⁻¹ and $H=4$ mT, [response.py](response.py) already bounds $D$ term by term for every rate in the allowed interval. The numerator $A:C$ and homogenized denominator $B:C$ of its loss floor use the lower (100) scale. Impose $D_1:C\ge0$ for the active widened tilt edge as in [the original minimization](method.md). For the optional extra ceiling use $D_2=(q/a)N_{100}-N_{101}$. A candidate $v$ is a valid floor if
$$
A-vB-\alpha D_1-\beta D_2\succeq0,\qquad\alpha,\beta\ge0
$$
on both parity blocks. [ratio.py](ratio.py) varies $\beta$ by bisection and solves the original tilt problem for $A-\beta D_2$. The slope of the concave minimum as a function of $\beta$ is $-D_2:C$ for a unique normalized optimizer. At jumps, convex interpolation of the adjacent optimizers enforces the active ceiling. The code checks the final slack and the feasibility and value of a primal covariance independently of this search logic. Numerical PSD checks are floating-point diagnostics.

For a fixed apical fraction $p$ the combined bound $(1-p)v_{\rm chain}+pv_{\rm apex}$ is affine. Its minimum on any closed interval is at one endpoint. Relative changes of the two positive box estimates use a ratio of affine functions, which is monotone or constant on the interval. It is sufficient to check both endpoints.

## Why two percent cannot be universal

[population.py](population.py) also minimizes transverse variance at fixed equal-time (100) intensity with a tilt interval and an upper ratio ceiling. The minimizing angle reaches the lower edge. This uses the same two-multiplier calculation with $B=N_{100}$ and no angular widening because all rates and windows are identical. Set the common time to 3 ns, take the thin wires, choose the chain site only and superpose the two orientations with equal power. Scale the minimizing covariance by 0.6 divided by the common acceptance at that rate. This gives [a specific feasible matrix](population.txt) with accepted intensities 0.6 and 0.4 mb/f.u. and apparent tilt 22°. These values are on the edges of the sensitivity assumptions. The nonnegative eigenvalue check concerns the full-precision numerical covariance. Each parity block can equivalently be built from its leading eigenvector and eigenvalue at the rank-one optimum.

Using that **same** covariance on all three spatial boxes gives a loss upper bound below 1.26% including the 5% allowance on the largest box. This holds for the 4 mT field and does not use Redfield theory. It also holds for a conditionally balanced static mixture because the upper bound is concave in the transverse variance. The example disproves a universal 2% exclusion under these assumptions. It does not show compatibility with a 4 ms⁻¹ curve, whose loss would be below 0.4%.

## The comparison with a full-amplitude exponential

A polarization $P_z(t)=\exp(-\lambda t)$ gives $\mathcal L_s=\lambda/(s+\lambda)$. For $\lambda=10$ ms⁻¹ and $s=10^6$ s⁻¹ this is $1/101$. A fully visible mixture of normalized exponentials of rates at most 10 ms⁻¹ would give no more. The fitted scale of a few ms⁻¹ near 100 K motivates this comparison. A fit over a restricted time range does not bound the full exponential integral. In particular a fast initial decay could be absorbed into an unknown asymmetry or background. The test requires calibration of the full polarization, or an equivalent bound on this weighted integral, to adjudicate an actual sample.
