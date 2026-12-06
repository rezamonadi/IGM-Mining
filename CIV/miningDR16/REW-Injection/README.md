# Injection-calibrated REW and dN/dX analysis

This standalone MATLAB package estimates the C IV 1548 REW distribution and incidence using the completed injection recovery tables. It supports S/N > 3 with absorber `p_c4 > 0.85`, `0.90`, or `0.95`. Each threshold is analyzed independently, using the matching injection recovery flag and its own completeness estimate. The REW plots and broken-power-law fits start at the global (W_{r,50\%}) threshold measured from the matching recovery curve. The f(Wr) figure uses redshift bins with at least 6,400 absorbers and a minimum width of 0.1, assigned by posterior-median redshift after the W50, fit-range, and completeness-support cuts. The final interval is merged with its neighbor if necessary.

The current run fits the full REW range through 3.5 Å and writes to `output_snr3_pXX_five_models`. The plotted uncertainties and reported panel chi-squared combine the Poisson and spatial-jackknife contributions as a sensitivity choice; the jackknife includes some counting noise, so this combination can count that contribution twice. The fit CSV retains the separate Poisson and jackknife diagnostics.

## Files

- `run_rew_injection_analysis.m` loads the existing 256-draw absorber chunks, matches them to the processed QSO ranges, builds the injection completeness table, and writes plots, CSV tables, and a MAT result file.
- `prepare_rew_draw_catalog.py` prepares the MATLAB input from the current `doublet_only_catalog.fits`, using the Table 2 S/N definition and verifying the p_CIV>0.85, S/N>3 count.
- `build_injection_completeness.m` combines completed recovery CSVs without counting overlapping test-index ranges twice. A targeted run replaces broad injections in its covered QSO-index range.
- `plot_dndx_comparison.m` makes the four-panel comparison with Anand et al. (2025) and Cooksey et al. (2013), showing the injection-corrected CIVIC curve.
- `run_all_p_thresholds.m` runs all three p_CIV thresholds in sequence.

## Run

From `REW-Injection`, prepare the current draw chunks, then run `run_rew_injection_analysis.m` in MATLAB. The input FITS is already built by the catalog exporter; rerun that exporter only if the processed chunks or FITS catalog changed.

```bash
python prepare_rew_draw_catalog.py
REW_P_THRESHOLD=0.85 matlab -batch "cd('/home/reza/gpCIVIC/REW-Injection'); run('run_rew_injection_analysis.m')"
```

The paths point to:

- current absorber draws: `/home/reza/gpCIVIC/REW-Injection/current_draw_catalog` (prepared from `data/dr16/processed/doublet_only_catalog.fits`)
- processed QSO chunks: `/home/reza/gpCIVIC/data/dr16/processed` (root doublet-only chunks)
- injection recovery: `/home/reza/gpCIVIC/injection_recovery`

Products are written to `output_snr3_p85`, `output_snr3_p90`, and `output_snr3_p95` under the current working directory. Each folder contains the four-panel literature comparison as `REW_incidence_comparison_4panels.png` and `.pdf`, the all-redshift REW and dN/dX plots, `fWr_by_redshift_hybrid_bins.png` and `.pdf` (redshift bins with minimum width 0.1 and at least 6,400 absorbers), and broken-power-law fit results in `fWr_broken_powerlaw_fit_by_redshift.csv`. The comparison reads Anand's table from `/home/reza/civic/Anand2025_Fig9_cumulative_dNdX.csv`; Cooksey values follow the existing four-panel comparison code in `REW-Work/civ_rew_distribution.m` (0.6 A from Table 4; other series from the prior PDF vector extraction). The Cooksey 0.3 A curve appears only as a differently thresholded reference in the 0.4 A panel.

The analysis uses paired `W_r_1548_draws` and `z_abs_draws` (256 posterior draws per absorber). The EWD uses equal-population REW bins below 1.2 Å, plus fixed stronger-REW bins, matching the established REW analysis. `dN/dX` is plotted against redshift for the established REW thresholds.

## Completeness estimator and interpretation

Within each REW/redshift cell, recovery is weighted by `allowed_z_length/spectrum_selection_probability`. This accounts for uniform injection placement over each sightline's allowed redshift interval and the stratified spectrum-selection probability. A targeted prior such as z_abs>2.5 shortens the allowed interval by design; that truncation is not treated as a detection failure. The targeted injections replace broad injections only where their REW/redshift design covers the cell and their test-index frame overlaps. Remaining cells use broad injections. Injections with S/N <= 3 are not used. The builder reports cell counts, Kish effective sample size, and coverage flags; unsupported cells are left unknown rather than silently assigned zero recovery. Completeness uncertainty is propagated with 1,000 stratified Bayesian cluster-bootstrap draws, resampling all injection rows from each `test_index` together and preserving the redshift/S/N design-stratum sizes. The bootstrap applies Jeffreys pseudo-counts to avoid degenerate completeness draws at zero or one.

The uncorrected curves divide by the searched redshift path estimated from the processed chunks and the broad injection sample. Processed chunks provide each sightline's search window; broad injection rows identify the S/N > 3 sampled sightlines and contribute with inverse `spectrum_selection_probability`. Targeted runs are excluded from geometry so overlapping parents are not counted twice. The prepared draw catalog is checked against the same chunk ranges in `data/dr16/processed`. Geometry covers QSO indices 1–250,000 because the available broad runs end there; the remaining 803 processed rows are excluded from both the numerator and the path. Corrected curves use that same path and inverse-weight detected absorbers by empirical recovery probability.

## Scientific limitation to check before publication

The completed targeted run injects only REW > 0.7 Å and z_abs > 2.5. Broad injections fill weaker REW and lower redshift, but cells near the targeted boundaries may have limited effective support. In the current output, 107 of 143 cells meet the minimum effective count and 100 have positive measured completeness. The lowest REW bin in `f(W_r)` has no corrected point because part of that bin has zero measured recovery. Unsupported corrected cells are left missing; the script does not silently assign them zero completeness. The second targeted QSO-index range is not used until it has a completed recovery CSV.

The fit is a continuous broken power law, `f(W_r) = f_0 (W_r/W_break)^(-beta_low)` below the break and `f(W_r) = f_0 (W_r/W_break)^(-beta_high)` above it. It is fitted with a completeness-weighted Poisson-process maximum likelihood, independently for each of the 256 paired absorber-posterior and completeness-bootstrap draws. The fit range starts at (W_{r,50\%}) and ends at 3.5 Å. The corrected binned EWD intervals therefore include both absorber-posterior and injection-completeness uncertainty; Poisson counting uncertainty is added in quadrature. For inverse-completeness weighted counts, the Poisson variance is the sum of squared weights.

The fit CSV and panel labels report reduced chi-squared for the broken power law, computed from corrected f(Wr) bins against the bin-averaged model using the full covariance across bins from paired absorber-posterior and completeness-bootstrap draws, plus Poisson counting variance on the covariance diagonal. The CSV also retains the former diagonal-error chi-squared for comparison. Covariance degrees of freedom are `covariance rank - 4`, accounting for the four fitted parameters (`f0`, `beta_low`, `beta_high`, and `Wbreak`). These binned diagnostics complement the unbinned Poisson-process MLE; they are not the likelihood statistic used to estimate the fits. Plotted asymmetric errors combine the marginal 16th–84th percentile spread, including completeness uncertainty, with Poisson counting uncertainty. No extra error floor is applied.

The redshift panels also compare a Schechter model `A (W/Wstar)^alpha exp(-W/Wstar)` and a double exponential `A [q exp(-W/w_short) + (1-q) exp(-W/w_long)]`. Both use the same absorber and completeness draws and Poisson-process maximum likelihood. The fit CSV includes their parameter percentiles, converged and boundary draw counts, and covariance-aware chi-squared with three and four fitted parameters, respectively. The double exponential is an empirical model.

The spatial diagnostic divides the broad-injection sightlines into 20 contiguous RA stripes with approximately equal sightline counts. It removes each stripe from both absorber counts and the weighted geometric search path, and estimates a standard delete-one covariance from the median corrected distributions. The fit table includes separate jackknife-based chi-squared values for all three models; these use the sum of jackknife sampling covariance and posterior/completeness covariance, with no additional Poisson term. The file `fWr_jackknife_error_comparison.csv` compares the diagonal Poisson and jackknife sampling errors. RA stripes have unequal geometric coverage, particularly across redshift panels, so this equal-region jackknife is a diagnostic whose sensitivity to region definitions should be checked. It includes counting noise and footprint variations as well as large-scale structure; it is not a pure cosmic-variance estimate.

For sensitivity comparisons, the fit table also reports combined chi-squared values using posterior/completeness covariance plus both the full jackknife sampling covariance and Poisson variance. The jackknife itself includes counting variation, so this combination can double-count that component; it is a conservative diagnostic and is not a separate cosmic-variance estimate.

The five-model comparison also fits the single power law `f(W)=A (W/1 Å)^(-beta)` and Cooksey-form exponential `f(W)=k exp(alpha W)` by unbinned Poisson-process maximum likelihood. Each has two fitted parameters; the CSV reports 16th, 50th and 84th percentiles and Poisson, jackknife, and combined covariance diagnostics.
