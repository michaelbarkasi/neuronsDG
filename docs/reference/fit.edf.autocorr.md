# Fit exponential decay function to autocorrelation of single neuron object

This function fits an exponential decay function to the autocorrelation
of a single neuron object using specified parameters. It's a wrapper
around the `fit_autocorrelation` method of the neuron class.

## Usage

``` r
fit.edf.autocorr(nrn, A0 = 0.001, tau0 = 1, ctol = 1e-08, max_evals = 500)
```

## Arguments

- nrn:

  Neuron object for which to fit autocorrelation.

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

## Value

None. Modifies neuron in place.

## Examples

``` r
# Synthetic spikes: 20 one-second trials in 10 ms bins, with spiking probability
# following a slowly varying AR(1) drive (autocorrelation time constant ~45 ms)
set.seed(1)
raster_df <- do.call(rbind, lapply(1:20, function(trial) {
  drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
  p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
  data.frame(cell = 1, time_in_ms = 10 * which(stats::runif(100) < p_spike), trial = trial)
}))
nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
compute.autocorr(nrn)
fit.edf.autocorr(nrn)
fetch.edf.parameters(nrn)
#>           A         tau   bias_term 
#>  0.09658905 41.56269315  0.02710846 
```
