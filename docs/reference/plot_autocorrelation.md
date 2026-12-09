# Plot autocorrelation of a neuron

Fetches and plots autocorrelation information from a neuron object.
Assumes the autocorrelation has already been computed. Called by
`plot.neuron(nrn, type = "autocorrelation")`.

## Usage

``` r
plot_autocorrelation(
  nrn,
  plot_title = "Est. autocorr",
  bias_term = NULL,
  plot_time_cutoff = Inf,
  return_plot = FALSE
)
```

## Arguments

- nrn:

  Neuron object for which to plot autocorrelation.

- plot_title:

  Title for the plot (default: "Est. autocorr").

- bias_term:

  Bias term to plot as a horizontal line (default: NULL).

- plot_time_cutoff:

  Maximum lag (in bins) to display on the x-axis (default: Inf).

- return_plot:

  Logical indicating whether to return the ggplot object (TRUE) or print
  it (FALSE) (default: FALSE).

## Value

A ggplot object showing the estimated and fitted autocorrelation.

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
plot_autocorrelation(nrn)
```
