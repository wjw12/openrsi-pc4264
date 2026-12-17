# Common transfer from currents to neutrons, muons and oxygen

The starting model below uses one correlation time. The [extension](extension.md) relaxes this and the orientation assumption for the muon comparison. The question is conditional. Suppose the reported neutron signal at nominal y=6.85 and the slow muon field at y=6.83 near 100 K arise from one spatial distribution of currents with one correlation time. How little relaxation can that model produce? We can minimize over covariances without choosing a best-fit ratio of two unknown currents. The separate question of whether these samples really share a signal remains open.

## Inputs and comparison

| Source | Data used | Role |
|---|---|---|
| [Mangin-Thro et al.](https://doi.org/10.1038/ncomms8705) pp. 2–6, Figs. 1–3 and [supplement](https://arxiv.org/abs/1501.04919) pp. 9–12 | Twinned YBa₂Cu₃O₆.₈₅, onset of superconductivity 89 K. 4F1 low-temperature scale 1.2 and 0.4 mb/f.u. with neutron polarization along Q at (100) and (101). D7 apparent tilt 40° ± 9° at (1,0,0.25), 100 K. | (100) and tilt constrain amplitudes. (101) checks the even model. The odd extension also gives witnesses using all three. |
| Same paper | At 100 K magnetic H and L FWHM 0.025 ± 0.004 and 0.65 ± 0.05 r.l.u. Instrumental H widths D7 0.0195 ± 0.001 and 4F1 ≈0.08, L widths ≈0.2 | The Gaussian envelope in the registration uses the quadratic deconvolution, rounded. Assigning this width to the envelope before multiplying by the bilayer structure factor is an approximation. |
| [Zhu et al.](https://arxiv.org/abs/2008.00145) pp. 2–4, Figs. 2–4 | Longitudinal field along c. Nominal 6.83, onset 88 K, adjacent points 93 and 105 K. Nominal 6.77, onset 80 K, adjacent points 95 and 110 K. | Compare 6.83 only. The 6.77 numbers check the conversion. |
| [Sonier et al.](https://arxiv.org/abs/0906.1584) p. 2 | For 6.6, approximate stopping fractions 60% near chain oxygen at (0.15,0.44,0.071) and 40% near apical oxygen at (0.275,0,0.1333) | Transferred site hypothesis. See [Sonier et al.](https://arxiv.org/abs/cond-mat/0108479) p. 1 for site uncertainty. |
| [Wu et al.](https://arxiv.org/abs/1404.1617) pp. 10, 18, 29 and [publisher](https://doi.org/10.1038/ncomms7438) Fig. 8 | Ortho-II 6.56, 60 K. Static field limits ≈0.3 G O(4E), ≈4 G O(2). O(4E) FWHM change below about 0.4 kHz at 12 T along a. | Unmatched scale for predictions only. |
| [Nachtigal et al.](https://arxiv.org/abs/2009.09492) Fig. 1B p. 4, Fig. 9 legend p. 17, Table I p. 20 | The purple left triangles labeled Yoshinari1990 for 6.80, 10 T, indicate planar rates of order 10–20 s⁻¹ around 100 K. | Secondary visual scale only. The [underlying paper](https://doi.org/10.1143/JPSJ.59.3698) was inaccessible. No use as a bound or assertion about its field direction. |

These are different samples. The neutron intensities are approximate absolute scales, not a covariance-resolved fit to 100 K counts. The (100) high-temperature reference and D7 reduction assume a magnetic baseline. Night-to-night calibration, flipping-ratio drift, background, chain ordering and a 0.02 difference in oxygen count have no rigorous common error budget here. The comparison therefore tests the transfer assumption alongside the model. Every positive result below is conditional on the stated inputs.

### Why use the muon curves directly?

The table gives approximate figure readings from [Zhu et al. v1](https://arxiv.org/abs/2008.00145v1). Columns 3–4 read the two ordinates of Fig. 4, with reading precision about 0.01 mT and 0.2 ns. The last column reads the low-field fit in Fig. 2 or 3 to about 0.1 ms⁻¹. Reading precision excludes experimental error.

| y | K | mT | ns | Eq. (1) intercept, ms⁻¹ | curve, ms⁻¹ |
|---|---|---|---|---|---|
| 6.77 | 95 | 0.65 | 16.0 | 9.80 | 4.6 |
| 6.77 | 110 | 0.74 | 11.7 | 9.29 | 4.2 |
| 6.83 | 93 | 0.80 | 9.1 | 8.45 | 4.2 |
| 6.83 | 105 | 0.87 | 6.4 | 7.03 | 3.5 |

For transverse variance $B_T^2=\langle B_a^2+B_b^2\rangle$ the weak-fluctuation rate is $\gamma_\mu^2 B_T^2 \tau/[1+(\gamma_\mu H\tau)^2]$. The paper's Eq. (1) instead writes the numerator as $2\gamma_\mu^2 B_{\rm loc}^2 \tau$. With the plotted values the latter gives roughly twice the plotted curve. The former agrees if the Fig. 4 ordinate is the full transverse rms. Both readings are covered by the registered box. This observation concerns the arXiv version, without assuming a journal error. Table II independently scales from an order-of-magnitude 1 ms⁻¹. The nonperturbative test compares to the fitted **rate scale** without converting the plotted rms at all.

## Microscopic hypotheses

Use an orthorhombic cell $(a,b,c)=(3.82,3.89,11.68)$ Å, with flat Cu planes at fractions 0.355 and 0.645 and apical O at 0.159 and 0.841. O(2) and O(3) lie halfway along planar Cu bonds parallel to a and b. The geometry is idealized. No spin response, contact field, screening, chain currents, buckling, displacement or muon feedback is introduced.

In each plane choose orientation $d=\pm1$. For each $s=\pm1$ use the Cu at the projected cell origin, $X=(sa/2,0)$ and $Y=(0,sdb/2)$ relative to Cu, and the adjacent apical O, $A$. The basis paths are

- P, an oriented triangle Cu → X → Y → Cu.
- A, a tilted path Cu → X → A → Y → Cu.

For each path the signed current is $sd\,m\mu_B/(ab/8)$ with area in m². The P triangle carries signed c-axis moment $s\,m\mu_B$. For the A path, $m$ is a current coordinate only. Each path closes independently, so even spatially varying amplitudes satisfy current conservation. Both signs of relative current and arbitrary correlations of P and A are allowed. The A loops in a single plane give a net in-plane moment. Mirror-even layers cancel it, mirror-odd layers reinforce it. The latter are an explicit enlargement beyond the usual planar ΘII pattern.

Order the four coordinates as $(P_+, A_+, P_-, A_-)$. The lower plane takes the sum of even and odd, the upper mirror image their difference. For each of the two orientations superpose an independent zero-mean stationary Gaussian field at **every** cell with covariance

$$
\langle m_{nd}(t)m_{n'd'}(0)^T\rangle
=\delta_{dd'}\frac{C}{2} e^{-|t|/\tau}
\exp[-2\pi^2\sum_i u_i^2(n_i-n'_i)^2].
$$

Here $n$ is a lattice index, $u$ is the registered intrinsic reciprocal FWHM divided by $\sqrt{8\ln 2}$, and $C$ is any real positive-semidefinite matrix block-diagonal in mirror parity. Initially only its even block is nonzero. Both orientations have the same power. This initial model uses a Gaussian superposition in the [single-rate proof](polarization.md). The static orientation calculation uses its own site-by-site bound. All versions keep a common spatial correlation profile.

## From real space to reciprocal space

[model.py](model.py) builds both transfers from the same segment list. Convolve each wire with a spherical normalized Gaussian of standard deviation $w$. A segment of displacement $l$, midpoint $r$, and current $I$ contributes

$$
J(Q)=I l\,e^{iQ\cdot r}\operatorname{sinc}(Q\cdot l/2)\,e^{-w^2 Q^2/2},
\qquad M_\perp(Q)=\frac{-i Q\times\sum J}{\mu_B Q^2},
$$

with $\operatorname{sinc}(x)=\sin(x)/x$ and consistent length units. See [Lederer and Kivelson](https://arxiv.org/abs/1112.1755) Appendix. For a polarization $p$ the magnetic spin-flip cross section is $71.8(\langle |M_\perp|^2\rangle-\langle |p\cdot M_\perp|^2\rangle)$ mb per formula unit, using [Croft et al.](https://arxiv.org/abs/1709.06128) p. 3. The two-plane amplitude is summed coherently before squaring. One formula unit has two Cu planes. No ordered moment quoted per atom is inserted. In the long-range thin P limit the periodic (100) amplitude is $8/\pi$ per triangle moment and the intensity at 0.1 μB is 4.66 mb. [Bounoua et al.](https://arxiv.org/abs/2602.17311) pp. 15–16 quote ≈3.6 mb with their additional form-factor choice. Here the smearing changes both transfers consistently.

The spatial spectrum is the sum over reciprocal lattice vectors of normalized Gaussians of widths $u$. Multiply by a unit-peak instrumental Gaussian centered at the nominal setting, then integrate. This convention normalizes to a nuclear Bragg delta function at that setting. Products of Gaussians are integrated by tensor-product Gauss–Hermite quadrature. H and K include one reciprocal image, L includes five. Omitted images are negligible at these resolution widths. Twinning interchanges H and K with equal weights. Reflection symmetry allows one orientation for the neutron terms. For D7, if Z is vertical, $I_X^{SF}+I_Y^{SF}-I_Z^{SF}$ measures twice the projected vertical variance $2V$ for **any** orthogonal X,Y pair in the scattering plane. $I_Z^{SF}$ measures the in-plane projected variance $U$. Thus the operational squared tangent of the apparent tilt is $2V/U$ at L=0.25, as in the supplement. This is a channel ratio, without setting L to zero. A sensitivity run integrates over the full H peak.

The time spectrum is Lorentzian with energy HWHM $\hbar/\tau$, 0.0439–0.2194 μeV. For a representative 1 meV FWHM Gaussian energy window (Zhu p. 3 gives the scale), peak-normalized acceptance is $\operatorname{erfcx}(\sqrt{4\ln2}\hbar/(\tau\,\mathrm{FWHM}))>0.99958$. Using unity for a common attenuation is conservative at fixed tilt. For different rates, the extension widens the tilt constraints explicitly. The witnesses use this elastic approximation. The line widths in momentum are model inputs, with additional bilayer modulation, rather than a fitted full scan.

For a site $x$ define $F_n$ by the Biot–Savart integral from cell $n$ in mT per current coordinate. A differential wire element gives $10^{-7}I\,dl\times r/|r|^3$ tesla for displacement $r$ in metres. Gaussian smearing multiplies this kernel by the enclosed Gaussian fraction, the regularized lower incomplete gamma $P(3/2, |r|^2/(2w^2))$. Thin-wire collinear contributions at nuclei are evaluated as the symmetric smoothing limit. Near-segment integrals use Gauss–Legendre nodes, distant ones use the analytic segment integral. For each orientation use

$$
R=\frac12\sum_{d,n,n'} F_{nd} C F_{n'd}^T \exp[-2\pi^2\sum_i u_i^2(n_i-n'_i)^2].
$$

This gives the entire instantaneous site distribution $\mathcal N(0,R)$, even when several planes cancel. Symmetry partners transform by reflection. Muon site distributions have population weights. The code contracts the three separable lattice covariance matrices in turn.

## Minimization and spectroscopy

Write $A:C=\operatorname{tr}(AC)$ for symmetric forms. For $N$ the (100) intensity form, minimize $M:C$ at $N:C=1$ over allowed $C$. Use $D=2V-\tan^2(22^\circ)U$ for the lower tilt edge and its sign-reversed counterpart at 58° for the upper. If $M-\alpha D-vN$ is positive semidefinite on both allowed parity blocks and $\alpha\ge0$, every feasible mixture has $M:C\ge v$. This follows immediately by contraction with $C$. [window.py](window.py) finds a supporting multiplier by bisection and checks both the slack eigenvalue and an attaining covariance. At a parity crossing it mixes the two limiting projectors so the active angular constraint is exact. This supplies both a lower bound and a numerical witness, without searching a finite set of amplitude ratios. For example, the thin even case in [results.txt](results.txt) uses $\alpha=5010.9044$ and gives $v=324.45$ mT²/mb to displayed precision. The minimum rms scales as $\sqrt{0.6v}$. [parity.py](parity.py) obtains a neutron witness by convex interpolation between (101) extrema at fixed nominal tilt.

The muon [loss bound](polarization.md) uses the same minimizer. For illustration only, [results.txt](results.txt) and [parity.txt](parity.txt) also print the weak-fluctuation muon rates at 0, 100 and 400 mT for $\tau=8$ ns. **Do not use those rates to exclude the large-field solutions** since $\gamma_\mu B\tau\ll1$ can fail. The polarization bound has no such restriction.

For oxygen with field along axis $i$, use the high-field magnetic relaxation and motionally narrowed Lorentzian width

$$
R_1=\frac{\gamma_O^2(\operatorname{tr} R-R_{ii})\tau}{1+(\gamma_O H\tau)^2},\qquad
\Delta f=\frac{R_1/2+\gamma_O^2 R_{ii}\tau}{\pi}.
$$

Use tesla and $\gamma_O=-3.6279\,10^7$ rad s⁻¹ T⁻¹. The fluctuating mean shift vanishes. These are magnetic contributions only. They omit quadrupolar recovery, hyperfine response and the convolution with the intrinsic line. [response.py](response.py) minimizes a conservative floor by bounding each time coefficient separately. The oxygen predictions are conditional on weak fluctuations, unchanged dynamics at NMR fields and the quoted orbital field model. They do not exclude models at arbitrarily large current.

## Relation to earlier work

[Zhang et al.](https://arxiv.org/abs/1703.06799) p. 2 already compared point dipoles at candidate muon sites to measured mT fields. Sonier et al. calculated static site fields for a minority phase. [Pal et al. 2016](https://arxiv.org/abs/1606.04865) pp. 2–5 considered fluctuating fields in 6.57. Lederer and Kivelson used neutron-normalized currents for static nuclear fields in 6.6. Mangin-Thro et al. already questioned apical models with vanishing L=0 tilt. [Strässle et al.](https://doi.org/10.1103/PhysRevLett.106.097003) studied Ba in YBa₂Cu₄O₈, a different material, checked from the abstract only. None of these comparisons supplies the all-covariance calculation here. The additional result is the finite-L mixture test and the nonperturbative polarization constraint even when both layer parities are permitted. Whether the reported neutron signal exists in the muon samples is outside this calculation.
