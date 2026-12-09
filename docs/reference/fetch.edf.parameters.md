# Fetch a neuron's fitted exponential-decay parameters

Fetch a neuron's fitted exponential-decay parameters

## Usage

``` r
fetch.edf.parameters(nrn)
```

## Arguments

- nrn:

  A neuron object.

## Value

A named numeric vector with elements `A`, `tau`, and `bias_term`
(assumes a fit has already been run with
[`fit.edf.autocorr`](https://michaelbarkasi.github.io/neuronsDG/reference/fit.edf.autocorr.md)).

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
