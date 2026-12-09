# Function to process autocorrelation of neuron list

First estimates autocorrelation of each neuron in the list, then fits an
exponential decay function to the estimated autocorrelation, and finally
collects and returns summary statistics for each neuron.

## Usage

``` r
process.autocorr(
  neuron_list,
  bin_count_action = "sum",
  max_lag = 0,
  A0 = 0.001,
  tau0 = 1,
  ctol = 1e-08,
  max_evals = 500,
  check_autofiring_ratio = FALSE,
  print_plots = FALSE,
  plot_time_cutoff = Inf,
  use_raw = TRUE
)
```

## Arguments

- neuron_list:

  An R list of neuron objects.

- bin_count_action:

  Method for counting spikes in each bin when computing autocorrelation;
  one of "boolean", "mean", or "sum" (default: "sum").

- max_lag:

  Maximum lag (in units of the trial data) to compute autocorrelation;
  if 0, uses the number of time bins in the neuron's trial data
  (default: 0).

- A0:

  Initial guess for amplitude parameter of exponential decay function
  (default: 0.001).

- tau0:

  Initial guess for time constant parameter of exponential decay
  function (default: 1.0).

- ctol:

  Convergence tolerance for fitting exponential decay function (default:
  1e-8).

- max_evals:

  Maximum number of evaluations for fitting exponential decay function
  (default: 500).

- check_autofiring_ratio:

  Logical indicating whether to check the assumption that
  autocorrelation values are below the mean firing rate with
  `test.sigma.assumption` function (default: FALSE).

- print_plots:

  Logical indicating whether to print autocorrelation plots for each
  neuron (default: FALSE).

- plot_time_cutoff:

  Maximum lag (in bins) to display on the x-axis of plots (default:
  Inf).

- use_raw:

  Logical indicating whether to use raw autocorrelation (true) or
  standard centered and normalized correlation (false) (default: TRUE).

## Value

A `neuronsDG_autocorr_table` object: a data frame with one row per
neuron and columns for lambda (mean spike rate per ms and per bin),
amplitude (A), time constant (tau), bias term, first autocorrelation
value, maximum autocorrelation value, mean autocorrelation value, and
minimum autocorrelation value. See
[`plot.neuronsDG_autocorr_table`](https://michaelbarkasi.github.io/neuronsDG/reference/plot.neuronsDG_autocorr_table.md).

## Examples

``` r
# Synthetic spikes for two cells: 20 one-second trials each in 10 ms bins, with
# spiking probability following a slowly varying AR(1) drive (time constant ~45 ms)
set.seed(1)
raster_df <- do.call(rbind, lapply(1:2, function(cell) {
  do.call(rbind, lapply(1:20, function(trial) {
    drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
    p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
    spikes <- 10 * which(stats::runif(100) < p_spike)
    data.frame(cell = cell, time_in_ms = spikes, trial = trial)
  }))
}))
neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
process.autocorr(neurons)
#>       cell  lambda_ms lambda_bin          A      tau  bias_term autocorr1
#> 1 neuron_1 0.01646465  0.1646465 0.09658905 41.56269 0.02710846 0.1236975
#> 2 neuron_2 0.01398990  0.1398990 0.08464611 44.51790 0.01957173 0.1042178
#>   max_autocorr mean_autocorr min_autocorr
#> 1   0.10304249    0.03073183   0.02710846
#> 2   0.08718812    0.02300118   0.01957173
```
