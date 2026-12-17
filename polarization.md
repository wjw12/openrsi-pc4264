# A longitudinal polarization bound for Gaussian fluctuating fields

This single-rate case is generalized in the [mixed-rate calculation](extension.md). This argument replaces the weak-fluctuation approximation for the muons. Let a muon precess about $H e_z+B(t)$ in tesla with angular gyromagnetic ratio $\gamma$. The random field is stationary, zero-mean Gaussian with covariance $R\exp(-|t|/\tau)$, independent of the initial spin $e_z$. No isotropy, small-field assumption or perturbation series in the current is needed. Define the observable

$$
\mathcal L_s=1-s\int_0^\infty e^{-st}\langle P_z(t)\rangle\,dt,\qquad s>0 .
$$

Write $\nu=1/\tau$, $r=\operatorname{tr} R$ and

$$
D=s+\nu+\frac{(\gamma H)^2}{s+\nu}+\frac{2\gamma^2 r}{s+2\nu}.
$$

Then

$$
\boxed{\mathcal L_s\ \ge\ \frac{\gamma^2(R_{xx}+R_{yy})}{sD+\gamma^2 r}}.
$$

For a normalized exponential polarization the loss is $\lambda/(s+\lambda)$. For a population mixture of sites the losses add with their population weights. In particular the calculation needs neither an effective single site nor an exponential fit to multiple components.

## Derivation

Represent $B=L X$, $L L^T=R$, with independent standard stationary Ornstein–Uhlenbeck variables $X_i$ of rate $\nu$. Work in real vector-valued $L^2$ of their stationary Gaussian law. Let $N$ have eigenvalue $n$ on normalized Hermite polynomials of total degree $n$. Write $A_H=\gamma H e_z\times$ and $A_B=\gamma B\times$ for the skew generators. Reversing both precession signs gives the same bound.

The stationary-law-weighted conditional spin density, divided by that law, evolves from $e_z$ under $-\nu N + A_H + A_B$. This follows by applying the diffusion generator to the joint density, taking its first spin moment and using reversibility of the OU process. Its Laplace transform $f$ obeys

$$
(s+\nu N-A_H-A_B)f=e_z .
$$

The conditional mean spin has norm at most one pointwise, so $f$ is bounded by $1/s$, and $A_B f$ is square integrable. Projecting the equation onto the Hermite basis then gives $Nf\in L^2$, justifying the energy identity. Denote the degree-$n$ projection by $f_n$ and the constant part by $c=f_0$. Taking the scalar product with $f$ removes the skew terms,

$$
e_z^T c = \sum_n(s+n\nu)\|f_n\|^2 .
$$

Multiplication by a Gaussian coordinate only changes degree by one. The degree-one projection $\Pi_1$ gives
$$
A_B c=(s+\nu-A_H)f_1-\Pi_1 A_B f_2 .
$$

The norm of the first operator on the right is at most $\sqrt{(s+\nu)^2+(\gamma H)^2}$ by skew symmetry. The second term has norm at most $\gamma\sqrt{2r}\,\|f_2\|$. Indeed $\Pi_1 X_i f_2$ is the normalized Hermite lowering operation, with $\sum_i\|\Pi_1 X_i f_2\|^2=2\|f_2\|^2$. Use Cauchy–Schwarz over the columns of $L$, whose squared norms sum to $r$. A second Cauchy–Schwarz inequality with weights $s+\nu,s+2\nu$ yields

$$
c^T Kc=\|A_Bc\|^2\le D\,(e_z^T c-s|c|^2),\qquad K=\gamma^2(rI-R).
$$

Thus $e_z^T c\le e_z^T(sI+K/D)^{-1} e_z$ by Cauchy–Schwarz in that positive metric. Since $\mathcal L_s=1-s e_z^T c$,

$$
\mathcal L_s\ge e_z^T K(sD I+K)^{-1} e_z
\ge \frac{e_z^T K e_z}{sD+\gamma^2 r}.
$$

The last step uses $0\le K\le\gamma^2rI$. This completes the bound.

## Application

[response.py](response.py) uses $s=10^6$ s⁻¹ and $H=0.004$ T parallel to c. It upper bounds $D$ term by term on $3\le \tau\le 15$ ns. The two field variances in the boxed expression are linear in current covariance. The fraction is increasing in the overall current power, so it suffices to set the (100) cross section to its lower limit $I_*=0.6$ mb. If $N_0$ is the (100) form, replace the constant denominator term by that constant times $\operatorname{tr}(N_0 C)/I_*$. The lower bound is now a ratio of two linear forms and can be minimized with the same tilt constraint and positive-semidefinite calculation as the rms field. Site minima taken separately remain valid lower bounds under positive averaging, even when reached at different current covariances.

This calculation assumes a Gaussian **superposition** of orientations and parity modes at each site. The extension applies the inequality separately within static orientation domains before averaging. A rare magnetic volume, lost early asymmetry, a background component, dynamics outside the stipulated family or a muon that changes local currents can invalidate the experimental comparison.
