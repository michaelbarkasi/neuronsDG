# Helper function for testing assumption of autocorrelation processing

The approach we're using is valid if autocorr (red lines) is below mean
firing rate (blue line). If so, then the equation we're using to convert
spiking autocorr to guassian sigma should work. Thin wrapper around
[`plot.neuronsDG_autocorr_table`](https://michaelbarkasi.github.io/neuronsDG/reference/plot.neuronsDG_autocorr_table.md),
which does the actual plotting.

## Usage

``` r
test.sigma.assumption(autocor_results)
```

## Arguments

- autocor_results:

  Data frame of autocorrelation results from the `process.autocorr`
  function.

## Value

Nothing; this function produces a base-R plot for visual inspection.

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
batch <- process.autocorr(neurons)
test.sigma.assumption(batch)
```
