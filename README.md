# PC-4264 · YBCO loop currents at three probes

Jiewen Wang · Independent researcher

[Physics Commons PC-4264](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4264) is partially resolved, research frontier, expert review. No accepted contribution in the [solutions list](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) or matching [issue](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=%22PC-4264%22) on 2026-12-16. The comparison to improve on is [Zhu et al.](https://arxiv.org/abs/2008.00145) scaling every nuclear field from the muon, and the time window of [Bourges et al.](https://arxiv.org/abs/2103.13295) §4.3.

## Result

**Conditional tension between neutron and muon signals.** The neutron data alone admit planar and apical loop currents of both layer parities. We exhibit positive-semidefinite covariances giving 1.2 and 0.4 mb/f.u. at (100) and (101) and 40° apparent tilt at (1,0,0.25). Their compatibility with muon polarization requires a separate test.

Our observable is the loss of longitudinal polarization in 4 mT, averaged with a normalized exponential weight of mean 1 μs. We assume the transferred (100) signal is at least 0.6 mb/f.u. and the apparent tilt is 22–58°. The model permits independent Gaussian Ornstein–Uhlenbeck and symmetric telegraph modes, with arbitrary correlation times in 3–15 ns. The two current orientations can be superposed with zero equal-time cross covariance or occupy different static domains. All domains have the same current covariance after reflecting the geometry. The following are conservative numerical lower bounds across the three tested wire widths after a 5% allowance.

| Additional (101)/(100) ceiling | Assumed fraction of muons near apical O | Loss at least |
|---|---:|---:|
| None | 40% | 2.77% |
| None | ≥24% | 2.04% |
| 2/3 | ≥13% | 2.15% |
| 4/3 | ≥16% | 2.10% |

These are sufficient conditions. The remaining muons occupy a candidate site near the chain. Either geometry can have arbitrary weight at each site. The joint distribution of orientations and reflected partners need not be balanced. The calculation assumes a common spatial profile, equal structural twin populations and energy acceptance between 0.9995 and 1. These ranges test sensitivity and have no interpretation as confidence intervals.

A model with only chain-site muons gives an upper loss estimate below 1.26% at the lower (100) and tilt edges. Thus a universal 2% criterion **fails**. For comparison, a fully visible exponential with a rate of 10 ms⁻¹ would lose 0.9901% under this weighting. The reported rates of a few ms⁻¹ would give about 0.4% if a single exponential described the full signal.

**A comparison without assumed stopping fractions.** After the same numerical allowance the model gives at least **1.12%** for any mixture of the two sites if (101)/(100) ≤ 2/3, and at least **1.013%** if the ceiling is 4/3. The second comparison with 10 ms⁻¹ is narrow, about 0.024 percentage points. These ceilings use twice and four times the approximate central neutron ratio. The initial 2% failure remains a separate result. No direct weighted polarization trace was available.

This comparison transfers measurements between different samples. A hidden early-time loss, imperfect background subtraction, other stopping sites or local suppression of currents would change its interpretation. No matched neutron, muon and oxygen dataset is claimed. The oxygen response is a prediction for a matched experiment.

### Original common-time Gaussian superposition

The following table retains the single-rate, equal-orientation calculation in the elastic approximation. The population column uses 60% chain and 40% apical before the 5% allowance.

| Gaussian wire width (Å) | Even modes minimum transverse muon rms (mT) | Even modes minimum (101)/(100) | Even modes loss floors, chain / apical | Both parities population loss floor | Apical fraction sufficient after allowance |
|---|---:|---:|---:|---:|---:|
| 0 | 13.95 | 0.516 | 4.75% / 34.19% | 2.93% | >22.81% |
| 0.3 | 15.59 | 0.503 | 5.94% / 36.54% | 3.61% | >14.24% |
| 0.6 | 16.13 | 0.466 | 11.16% / 32.56% | 6.09% | Any |

The even-only model already misses the central neutron ratio of ≈1/3. Permitting odd modes removes that obstruction, which makes the independent muon test consequential. In contrast, calibrating the thin planar model only to 1.2 mb/f.u. gives a 0.0936 μB triangle rms, 0.412 mb/f.u. at (101) and 1.59 mT transverse muon rms. It misses the polarization badly with only 0.034° apparent tilt. Comparing only an inferred scalar moment and an order-of-magnitude field loses the main discrimination.

For the thin, even-only model the 12 T, a-axis O(4) calculations predict at least 206 s⁻¹ and 650 Hz additional width in the motionally narrowed approximation (rounded). The planar-only (100) normalization gives 17.2 s⁻¹ and 69 Hz at 8 ns. The thin both-parity neutron witness in [parity.txt](parity.txt) gives illustrative 10 T, c-axis O(2) and O(3) rates of order 3,000 s⁻¹ at 8 ns. Its local fields use the smaller boxes and are indicative only. The neutron energy HWHM over the time window is 0.044–0.219 μeV.

Read the [inputs, comparison to earlier work and derivation](method.md), the [single-rate polarization proof](polarization.md) and the [extension to mixed rates and static orientations](extension.md). The proof is analytic for a given field covariance. The lattice and resolution integrations are numerical, with convergence tests and no interval certification.

## Outcomes

| Check below | Result | Interpretation |
|---|---|---|
| 1 | PASS | 6.9689, 1.2312, 1.8150 and 0.2386 s⁻¹ reproduce Zhu's Table II. |
| 2 | PASS | [Periodic controls and convergence](results.txt) test normalization and spatial truncation for even modes. |
| 3 | PASS | The registered even-mode measurement model is inconsistent with the transferred muon field box. No direct inference about a microscopic Hamiltonian follows. |
| 4 | PASS | [Polarization bounds](response.txt) remove the need for Redfield theory or a one-site fit for the even model. |
| 5 | FAIL | [Witnesses](parity.txt) exist, but enlarging the lattice changed the both-parity population bound by up to 7.11%. The odd apical basis has a net cell dipole and slower spatial convergence. |
| 6 | PASS | [Larger boxes](tail.txt) changed that bound by at most 1.09%. This separate calculation supports the conditional both-parity result above. |
| 7 | PASS | The [sign-state resolvent](modes.txt) checks both inequalities for 240 multi-rate cases with maximum absolute violation below 10⁻¹³. |
| 8 | PASS | [Static orientations](domains.txt) give at least 2.77% loss after allowance with 60/40 site weights. Changes between the two large boxes were at most 1.10%. |
| 9 | FAIL | [Adding the neutron ratio](ratio.txt) did not give a 2% floor at each site. The chain-site estimate also changed by up to 2.47%, above the 2% spatial criterion. |
| 10 | PASS | [Population intervals and converse](population.txt) pass. The converse initially missed the 2% spatial criterion at 2.114%. The registered enlargement reduced the shift to 0.55% at unchanged covariance. |
| 11 | PASS | [Full-amplitude exponential comparison](reference.txt) exceeds 1/101 for each site and both ratio ceilings. The largest change on enlarging the lattice to (112,26) is below 0.64%. |

## Reproduction

Run in this directory using Python 3.12 with NumPy and SciPy, one BLAS thread and a 2 GiB memory limit. The local compute ledger and systemd wrapper are described in [log.md](log.md). The following commands need no network, fitting data files, parent repository or official checker. The saved outputs include failed checks 5 and 9 and the initial failure in check 10. The [reviewed tool excerpts](trace/excerpts.txt) give a partial chronology. They omit the independent review sessions. The last two programs can also run without `--load` and regenerate the local tensors. The optional archive is a local intermediate.

```sh
export OPENBLAS_NUM_THREADS=1
python zhu.py
python model.py
python window.py
python response.py
python parity.py
python tail.py
python modes.py
python domains.py
python ratio.py --save tensors.npz
python population.py --load tensors.npz
python reference.py --load tensors.npz
```

## Registered checks, measurement layer

1. Reproduce all four Table II estimates in Zhu et al. pp. 3–4. Use their zero-field rate 1 ms⁻¹, gyromagnetic ratios and same-field approximation. Pass if all four round to the printed 0.1 s⁻¹. Numerical error below 10⁻⁸ s⁻¹. The measured rate is an order-of-magnitude input and the same-field assumption has uncontrolled systematic uncertainty. This checks only their conversion.
2. Validate the neutron and local-field conversion before cross-calibration. For periodic thin planar currents, check |M⊥|/m at (100), (010) and (020) against [Croft et al.](https://arxiv.org/abs/1709.06128) Table I(b) to 0.01, and the two 0.05 μB apical O fields against the OC1 reference (23.673, 24.626) G to 0.05 G. For finite correlation lengths require less than 1% change in the minimum field and the O(4) rate on enlarging the lattice and quadrature. Check each reported quadratic lower bound by positive semidefiniteness to relative 10⁻⁷. Allow 2% on field magnitudes for numerical uncertainty.
3. Test the narrow claim that the observed low-temperature (100) neutron intensity plus polarization implies too much transverse muon noise for **any** mixture of the two mirror-even bilayer paths below. No amplitude is calibrated from muons. Use 100 K, transferring the neutron signal from y=6.85 to y=6.83 and bracketing the latter by the 93/105 K points. This transfer is an explicit hypothesis. Use a broad box of 0.6–1.8 mb/f.u. at (100), apparent tilt 22–58° at (1,0,0.25), transverse rms 0.45–1.50 mT and τ=3–15 ns. These spans allow a factor of two intensity loss, twice the quoted tilt error and both readings of Zhu's field convention. They are sensitivity assumptions, not confidence intervals. Pass for exclusion only if the lower bound on rms, reduced by 2%, exceeds 1.50 mT at *each* wire width 0, 0.3 and 0.6 Å. A surviving window, lack of precision, or violation of a conversion check fails this exclusion. Check (101) and NMR as additional predictions. Do not count unmatched NMR data as exclusions.

   Use the OC1 planar triangles and closed paths Cu → Oₓ → apical O → Oᵧ → Cu in the same two quadrants, equal twin weights, Sonier et al. sites with weights 60/40, a common exponential time correlation, and Gaussian spatial correlations corresponding to intrinsic FWHM (0.016, 0.016, 0.62) r.l.u. Fold with Gaussian FWHM (0.08, 0.08, 0.2) for 4F1 and (0.0195, 0.0195, 0.2) for D7, using the in-plane value for unknown K acceptance. Vary the latter and site weights as sensitivities. Test mirror-odd admixture separately. Unmeasured changes of the muon site, form factor, L profile, magnetic background or intersample signal may dominate. No claim about *all* loop currents or a matched three-probe measurement follows.

4. Follow-up to the field bound. Test without Redfield's fast-fluctuation approximation, using the stationary Gaussian Ornstein–Uhlenbeck realization of the same correlation functions. Require the lower bound on the longitudinal polarization loss averaged with the normalized exponential kernel of mean 1 μs at 4 mT to exceed 0.02 for **each** muon site, every τ in the box and the three widths, even sector. Allow 5% numerical uncertainty on this bound (compare the two lattice sizes as above). The threshold is twice the loss of a 10 ms⁻¹ exponential under that kernel, rounded up. Zhu's inferred rates give a comparison scale, conditional on seeing the full amplitude of both sites. No direct polarization trace is available here. Compute pointwise oxygen response floors and the neutron energy linewidth as predictions.

5. Stress test after the even-sector calculation. Permit independent Gaussian mirror-odd modes, retaining equal powers in the two reflected loop orientations and their common spatial and temporal profile. Determine whether **all three central neutron numbers** (100, 101, apparent tilt) have a positive-semidefinite covariance witness within 10⁻⁶ absolute in mb and degrees for each width. If so, test whether the same 2% polarization-loss exclusion still holds with fixed 60/40 muon weights. Require stability within 2% of the population bound on a further lattice and quadrature enlargement and retain the 5% numerical allowance. Report the weight threshold. No inference of actual site populations.

6. Independent larger-box test for the slowly decaying field of the odd apical modes. Compare (72,16) to (96,22) unit-cell half widths at fixed high-order quadrature. Require a population floor above 0.02 after 5% allowance and a shift below 2% at each width, as in check 5. Report both tests. This probes spatial truncation only.

7. Separate dynamical check. Allow any finite number of independent standard Ornstein–Uhlenbeck and symmetric two-state modes at each site, with distinct correlation times in 3–15 ns. Prove the bound without a fast-fluctuation assumption. Check against the exact joint spin and telegraph resolvent on all sign states for longitudinal, transverse, noncollinear, weak and strong fields (at least 100 multi-rate cases). Require no lower-bound violation above 10⁻¹⁰ absolute, relative linear-system residual below 10⁻¹⁰, and agreement with a one-mode analytic response within 10⁻¹⁰. These checks test implementation. They do not identify a time law from experiment.

8. Compare the mixed-mode superposition and a static specimen of single-orientation domains with the same full per-domain current covariance, allowing both parities and both overall current signs. Keep the spatial and neutron assumptions of check 5. Allow mode-dependent neutron acceptance between 0.9995 and 1, including the 1 meV illustrative energy window, and widen the equal-time tilt interval accordingly. Apply the bound separately at every site and domain before population averaging. Include reflected site partners, verify their mapping on a small lattice to relative 10⁻⁹, and use the two large boxes of check 6. Require both 60/40 loss floors to exceed 0.02 after 5% allowance at each width, and each averaged floor to change by less than 2% between boxes. Retain check 2's relative slack tolerance of 10⁻⁷. Test population sensitivity by giving the sufficient apical weight for each box, and test whether arbitrary weights of reflected partners and orientations also suffice. These are conditional sensitivity tests. A violation of the numerical criterion leaves that particular extension unresolved.

9. Additional neutron ratio test motivated by the chain-site extrema in check 8. Impose (101)/(100) ≤ 2/3, twice the approximate central ratio, allowing for acceptance on both peaks. Also report a looser 4/3 ceiling corresponding to independent factor-two shifts of numerator and denominator. Neither is an experimental confidence limit. Require the loss floor to exceed 0.02 after 5% allowance separately at both sites for all orientations and all wire widths, and less than 2% change of each site minimum between the two large boxes. Verify the joint semidefinite slack to relative 10⁻⁷ and the feasible central neutron witnesses already constructed with the elastic convention. Keep both the 60/40 test and the separate results if this stronger check fails. The question is whether a **conditional** test can dispense with assumed stopping fractions.

10. Population sensitivity after the thin-wire chain test in check 9. With the original neutron box of check 8, test all apical fractions at least 24%, rounding up the worst threshold across boxes. Then test fractions at least 13% with the extra 2/3 ceiling and 16% with the 4/3 ceiling. Require the 2% loss floor after 5% allowance and the 2% spatial stability criterion for the population averages on each whole interval. These are follow-up tests chosen from the individual-site calculations, without independent data.

    For a converse check, construct a thin-wire, all-chain example with (100) = 0.6 mb/f.u., tilt = 22°, (101)/(100) ≤ 2/3 and τ = 3 ns. Use the 1 meV width for each channel. Require a common positive-semidefinite covariance at both boxes, neutron residual ≤ 10⁻⁶, and an analytic **upper** loss estimate below 2% even after a 5% upward allowance in each box. If the first two boxes differ by ≥2%, compare the larger one to (112,26), keeping the same covariance, and retain both tests. Cross-check the upper loss inequality in the finite-state test within 10⁻¹⁰. This tests whether the 2% threshold itself can hold for all populations. It does not establish a fit to muon data.

11. Separate test prompted by the failed 2% universal threshold. For every stopping fraction and each of the two neutron ratio ceilings from check 9, compare the loss to that of a full-amplitude 10 ms⁻¹ exponential. At s = 10⁶ s⁻¹ the reference is exactly 1/101. Require all individual site and orientation floors to exceed 1/101 after 5% allowance and to change by <2% from (96,22) to (112,26) at each wire width. Keep both the 2% failure and the all-chain converse check. This is an alternative physical comparison scale, without a claim to a direct experimental confidence limit.

## License

The author’s original code, text, data and agent trajectories in this revision are licensed under a [custom license based on MITNC-1.1](LICENSE). It explicitly excludes **Anthropic, PBC**, Anthropic Ireland, Limited and their Controlled Group, including for training and evaluating Claude. Independent users retain the limited inference exception in Section 2(d). Third-party materials retain their own terms. Earlier grants and Physics Commons submission terms remain unchanged.
