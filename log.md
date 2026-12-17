# PC-4264 work log (UTC)

- 2026-12-16 20:55. Read HANDOFF, OR0 and JOIN. Ran OR0 fetch.sh and GitHub search API for "PC-4264". No accepted or pending solution found. The live JOIN adds paper citation guidance in §7. Read OC1 field_tensors.py (73c949a9e).
- 20:56. Local cache default for tools/lit/lit was read-only. Set LIT_CACHE_DIR under ignored raw/. Used get and fulltext --grep on 10.1103/physrevb.103.134426, arXiv:2103.13295, wu2015 and mangin-thro2015. Zhu Table II scales from 1 ms⁻¹, not directly from their fit parameters. Wu's static bounds are for ortho-II at 60 K. Registered the Table II test.
- 20:57. Ran zhu.py via the main compute ledger (systemd-run user scope, MemoryMax=2G, one core, env b). Got 6.9688655, 1.2312059, 1.8150145, 0.2386444 s⁻¹. PASS. This validates arithmetic alone.
- 20:57–21:00. Read refs/cites with lit -n 100 --kind any for Zhu, Zhang, Lederer, Bourges, Wu and Mangin-Thro. Fulltext searches on Croft, Sonier, Zhang, Lederer, Bounoua, Nachtigal and the above. Viewed Zhu Figs. 2–4 with pdftoppm. Flagged a potential factor two discrepancy between Eq. (1) and the captioned fit curves. APS journal PDF unavailable at harvest (401). Registered an independent finite-correlation model and a mixture bound. The old 60 s⁻¹ guess in the handoff is unused.
- 21:01. Ran model.py. Croft ratios 2.54648, 2.54648, 1.27324, OC1 O(4) 23.6733 and 24.6265 G. PASS.
- 21:02. Ran window.py > results.txt. PASS for the registered measurement-layer exclusion. Lower muon fields 13.9524, 15.5935 and 16.1279 mT. Maximum fractional shift 0.00034 on increasing the box and integration orders. Even the least field needs a check of the Redfield regime. Read Nachtigal et al. Fig. 1B and Table I for an independent planar oxygen scale.
- 21:04–21:05. Ran response.py > response.txt. PASS. Thin even-sector loss floors 0.047542 and 0.341937. Enlarging the calculation changed the bounds by <0.13%. The neutron-only 101/100 floor 0.516 is above the central ratio ~1/3. Allowing an odd sector reduces it to 0.107, with site-specific losses at least 0.006478 and 0.053128. The individual-site 2% criterion does not hold for the odd extension. Read arXiv:1501.04919 supplement pp. 11–12 (publisher supplement URL not reachable), confirming the D7 ratio.
- 21:06–21:08. Ran parity.py > parity.txt after fixing a missing width argument. FAIL for check 5. All three exact central witnesses exist but (26,5) to (40,8) changes population floors by ~7%. This is a convergence failure. Inspecting the field matrices with covariance(site, 0, nx, nz) isolates slow convergence in the apical odd self-term. Unlike the planar and even loops, those cells carry a net in-plane dipole.
- 21:08–21:10. Ran tail.py > tail.txt. PASS on the new spatial convergence test. Population lower bounds 0.0293195, 0.0360790, 0.0609076. Retained the failed smaller-box result. Independent reviewer checked source readings, direct covariance and angular scan and the polarization derivation. Clarified domain statistics and the early-time visibility hypothesis.
- Run wrapper for each calculation, from the lane directory, with ROOT the main checkout and SCRIPT one of the Python files in the README. The example below uses the project environment.

```sh
systemd-run --user --scope -q -p MemoryMax=2G -p MemorySwapMax=0 \
  python3 "$ROOT/compute/cores.py" run -n 1 --label OR3 --wait -- \
  env OPENBLAS_NUM_THREADS=1 "$ROOT/.compute/envs/b/bin/python" "$SCRIPT"
```

- 21:13. Selected and read the complete set of released tool excerpts. The excerpts include primary calculations and the failed box test, without the raw session or reviewer session.

- 21:34. Registered checks 7 and 8 after review of the static-domain and shared-time assumptions. The independent telegraph test will use a finite-state spin resolvent. No change to checks 1–6.

- 21:35. Ran modes.py. The direct spin-resolvent test passed in 240 multi-rate cases. Started domains.py on the two large boxes. The thin chain-site extrema have (101)/(100) above 2.6, suggesting an additional constraint from that neutron ratio. Registered check 9 before computing the two-ceiling test.

- 21:36. domains.py passed the three 60/40 comparisons. The worst sufficient apical fraction across widths and both boxes was 0.23657. Ran ratio.py with local tensors saved to ignored scratch. Thin-wire chain floors fell below 2% for both ceilings and changed by 2.12% and 2.44%. Registered check 10, including a converse test.

- 21:39. Check 10 passed for the 24%, 13% and 16% minimum apical fractions. In the all-chain converse the 2% drift test failed at 2.114% between the first two boxes. Triggered the registered (112,26) calculation. The telegraph test with the additional upper bound passed. Registered the separate exponential reference test.
- 21:40–21:41. The unchanged all-chain witness converged to 0.55% relative shift at (96,22) versus (112,26), including a loss upper estimate of 1.258% with allowance. Ran reference.py against both ratio ceilings. The population-independent 10 ms⁻¹ comparison passed at all sites and orientations. The weakest estimate for 4/3 was 1.01365%, only 0.024 percentage points above the reference. The optional tensor archive was produced by ratio.py and consumed by population.py and reference.py.
- 21:41. Independent review checked the mixed-mode proof, attenuation, conditional partner weighting, two ratio constraints, converse, site endpoints and final reference comparison. The reviewer recomputed all 36 dual bounds of ratio.txt using generalized eigenvalues on both parity blocks and order-19 neutron quadrature at the same local tensors. The maximum absolute change was 1.03 × 10⁻¹⁵. This checks reciprocal integration and the dual calculation only. Reviewed the complete additional trace excerpts.
