# Plot an autocorrelation summary table

`plot` method for the data frame returned by
[`process.autocorr`](https://michaelbarkasi.github.io/neuronsDG/reference/process.autocorr.md).
Checks the assumption behind the sigma-fitting equation used to convert
spiking autocorrelation to a dichotomized-Gaussian sigma: the approach
is valid if autocorrelation (red lines) stays below mean firing rate
(blue line).

## Usage

``` r
# S3 method for class 'neuronsDG_autocorr_table'
plot(x, ...)
```

## Arguments

- x:

  A `neuronsDG_autocorr_table` object, i.e. the output of
  [`process.autocorr`](https://michaelbarkasi.github.io/neuronsDG/reference/process.autocorr.md).

- ...:

  Unused; present for S3 consistency.

## Value

`x`, invisibly. Produces a base-R plot as a side effect.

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
plot(batch)
```
