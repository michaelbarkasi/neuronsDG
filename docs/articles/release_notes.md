# Release Notes

## Version 1.0.2 (December 9, 2026)

- Fixed a read of uninitialised memory in the C++ method behind
  fit.edf.autocorr (and so also process.autocorr and
  estimate.autocorr.params, which call it). When fitting the exponential
  decay function (EDF) model to a neuron’s autocorrelation, the fit
  computes a penalty scale from the model’s error at the initial guess,
  and that error uses the model’s bias_term. But bias_term was only
  assigned *after* the penalty scale was computed, and the neuron
  constructor never initialised it. So the first fit on any newly
  created neuron used whatever value happened to be left in that memory,
  and the fitted A and tau depended on it. Caught by CRAN’s additional
  valgrind and OpenBLAS checks: valgrind traced the uninitialised value
  from the neuron constructor into NLopt, and on the OpenBLAS check
  machine the leftover value produced a degenerate fit that later failed
  with “matrix seems negative semi-definite”. bias_term is now assigned
  before it is used, and every numeric member of the neuron class now
  starts at zero instead of being left uninitialised.
- **Note:** because the fit now uses the intended penalty scale, fitted
  A and tau values (and everything derived from them, including the
  simulations in estimate.autocorr.params and the bootstraps in
  analyze.autocorr) can differ slightly from those of 1.0.1. For
  example, the fitted tau of the tutorials’ “low autocorrelation” demo
  cell changes from about 37.43 to 37.47. The test suite’s pinned
  regression values have been updated, and the tutorials on this site
  have been re-run with this version, so some of their printed numbers
  differ slightly from before. Their conclusions are unchanged, and the
  test suite’s replays of them pass.
- The help-page examples for fit.edf.autocorr, fetch.edf.parameters,
  process.autocorr, plot_autocorrelation, plot.neuron,
  plot.neuronsDG_autocorr_table, and test.sigma.assumption now use
  richer synthetic spike data: 20 one-second trials whose spiking
  probability follows a slowly varying drive with a time constant of
  about 45 ms. The previous examples used only a handful of spikes, too
  few for a meaningful fit. With the bug above fixed, the fit on that
  data degenerated to a negative amplitude and a huge time constant,
  which the old examples had only avoided by chance. The new examples
  recover a positive amplitude and a time constant close to the true
  value.

## Version 1.0.1 (December 8, 2026)

- Fixed the installation failure reported on CRAN for RcppEigen 0.5.x,
  which bundles Eigen 5. Eigen 5 removed Eigen::all; the package’s C++
  code now uses Eigen::indexing::all, which compiles under both Eigen 5
  and Eigen 3.4. Also removed a redundant \#include \<Rcpp.h\>
  (RcppEigen already includes it). Contributed by Dirk Eddelbuettel
  ([pull request
  \#1](https://github.com/michaelbarkasi/neuronsDG/pull/1)).
- Fixed an out-of-bounds row read in the internal C++ helper
  empirical_corr_lagged_raw. That helper is not exported or called by
  any exported function, so no results were affected.

## Version 1.0 (December 8, 2026)

- Initial CRAN release of neuronsDG, which extends the mathematical
  framework presented in [this
  paper](https://doi.org/10.1371/journal.pbio.3001803) for modelling the
  spiking of single neurons with dichotomized Gaussians.
- Neuron objects are now plain S3 objects of class “neuron”, wrapping
  the underlying C++ class, with real print, summary, and plot methods.
  Neuron data and methods that previously could only be reached with \$
  on the C++ object now have exported R functions (e.g.,
  compute.crosscorr and the fetch. accessors). plot.raster and
  plot.autocorrelation were renamed to plot_raster and
  plot_autocorrelation, since they were never real S3 methods.
- NLopt now comes from the CRAN package nloptr, so no separate system
  installation of NLopt is needed. Calls to MASS::mvrnorm,
  mvtnorm::pmvnorm, and Matrix::nearPD were replaced with native C++
  equivalents, reducing dependencies.
- The large demo datasets used by the tutorials are now hosted as a
  GitHub release rather than bundled in the package. get_kilo4demo_data,
  get_cross_corr_demo_data, and get_spike_rasters_2022_data download and
  cache them on first use.
- Fixed several bugs found while preparing the CRAN release:
  - estimate.autocorr.params crashed on realistic multi-neuron lists at
    the default bin size (“max_lag must be less than or equal to the
    trial length”), because of inconsistent units for max_lag.
  - compute.crosscorr read one row past the end of the comparison data
    at some lags.
  - NLopt fitting failures were silently reported as converged fits;
    they now raise a warning.
  - The positive-definite projection used for simulations never restored
    the correlation matrix’s diagonal to 1.
  - preprocess.kilo4 failed to extract recording names on Windows.
- Added a testthat test suite, including replays of the tutorials that
  check the claims each tutorial makes.
