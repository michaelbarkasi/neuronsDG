
# Intro ################################################################################################################

# NeuronsDG: A framework for neuron modelling, simulation, and analysis

# By Mike Barkasi
# GNU GPLv3: https://www.gnu.org/licenses/gpl-3.0.en.html
#   Copyright (c) 2026

#' @useDynLib neuronsDG, .registration = TRUE
#' @import Rcpp
NULL

.onLoad <- function(libname, pkgname) {
    Rcpp::loadModule("neuron", TRUE)
    # Our compiled code calls NLopt only through nloptr's registered C routines
    # (nloptrAPI.h, resolved via R_GetCCallable()), not a system libnlopt. Those routines are
    # only registered once nloptr's own namespace has actually been loaded, which merely
    # listing nloptr in Imports does not by itself trigger -- so force it here with a real
    # (harmless) call, which R CMD check also recognizes as actually using the Import.
    invisible(nloptr::is.nloptr(NULL))
  }

# neuron objects: hiding the underlying Rcpp Modules class ############################################################
#
# Every neuron object returned to a user is a plain S3 list wrapping the real Rcpp Modules
# reference object (class "Rcpp_neuron") in a single .ptr element, never the raw Rcpp object
# itself. An earlier version of this package exposed the raw "Rcpp_neuron" object directly;
# that design was abandoned specifically because `class(x) <- c("neuron", class(x))` on an S4
# Rcpp Modules object silently strips its S4-ness (R's own class<- warns "result will no longer
# be an S4 object"), breaking the $ accessor Rcpp Modules relies on for method dispatch -- so
# the wrapper here is a fresh S3 list holding a reference to the real object, never a relabeled
# copy of the object itself. Because the wrapped .ptr is still the same underlying reference
# object, mutating methods called through it (e.g. compute.autocorr()) still mutate in place
# exactly as before; only the outer wrapper is a plain (non-reference) R list.
#
# .neuron_ptr() is the single place that unwraps a neuron argument to the real Rcpp_neuron
# object for a $method() call; every other function in this file goes through it rather than
# reaching into $.ptr directly, so there is exactly one place that validates the input and one
# place to change if the wrapper's internal representation ever changes.

new_neuron_wrapper <- function(ptr) {
  structure(list(.ptr = ptr), class = "neuron")
}

.neuron_ptr <- function(nrn, arg = "nrn") {
  if (!inherits(nrn, "neuron")) {
    stop(
      "'", arg, "' must be a neuron object (see new.neuron()/load.rasters.as.neurons()), not ",
      "an object of class ", paste(class(nrn), collapse = "/"), ".",
      call. = FALSE
    )
  }
  nrn$.ptr
}

# Initialization for C++ object classes ################################################################################

#' Initialize neuron
#' 
#' This function initializes a new neuron object with specified parameters. The neuron objects are the main tools for running correlation analyses of spike data.
#' 
#' @param id_num Numeric identifier for the neuron (default: 0).
#' @param recording_name Recording (if any) on which this neuron is based (default: "not_provided").
#' @param type Modeled electrophysiology of neuron, e.g. "generic", "blackbox" "LIF", "McCullochPitts", "excitatory", "inhibitory", etc. (default: "generic").
#' @param genotype Genotype of animal, e.g. "WT", "KO", "MECP2", "transgenic", etc. (default: "not_provided").
#' @param sex Sex of animal (default: "not_provided").
#' @param hemi Hemisphere of neuron in which neuron is located, e.g. "left", "right" (default: "not_provided").
#' @param region Brain region in which neuron is located, e.g. "V1", "M1", "CA1", "PFC", etc. (default: "not_provided").
#' @param age Age of animal, e.g. "P0", "P7", "P14", "adult", etc. (default: "not_provided").
#' @param sim Logical indicating if neuron is simulated (TRUE) or recorded (FALSE) (default: FALSE).
#' @param unit_time Unit of time for spike raster or other recording data, e.g. "ms", "s", etc. (default: "ms").
#' @param unit_sample_rate Unit of sample rate for spike raster or other recording data, e.g. "Hz", "kHz", etc. (default: "Hz").
#' @param unit_data Unit of data for spike raster or other recording data, e.g. "mV", "spike", etc. (default: "mV").
#' @param t_per_bin Time (in above units) per bin, e.g., 1 ms per bin (default: 10.0).
#' @param sample_rate Sample rate (in above units), e.g., 1e4 Hz (default: 1e4).
#' @return A new neuron object (class \code{"neuron"}; see \code{\link{print.neuron}}, \code{\link{summary.neuron}}, and \code{\link{plot.neuron}} for its methods).
#' @export
#' @examples
#' nrn <- new.neuron(id_num = 1, recording_name = "demo")
#' print(nrn)
new.neuron <- function(
    id_num = 0, 
    recording_name = "not_provided", 
    type = "generic", 
    genotype = "not_provided",
    sex = "not_provided",
    hemi = "not_provided",
    region = "not_provided",
    age = "not_provided", 
    sim = FALSE, 
    unit_time = "ms", 
    unit_sample_rate = "Hz", 
    unit_data = "mV", 
    t_per_bin = 10.0, 
    sample_rate = 1e4
  ) {
    nrn <- new(
      neuron,
      id_num, recording_name, type, genotype, sex, hemi, region, age, sim, unit_time, unit_sample_rate, unit_data, t_per_bin, sample_rate
    )
    return(new_neuron_wrapper(nrn))
  }

# Functions for neuron analysis ########################################################################################

#' Load neuron data from raster file
#' 
#' This function loads spike raster data from a data frame or CSV file and converts each unique cell into a neuron object. The raster data frame must contain columns for cell identifier, spike time in milliseconds, and trial number. Optional metadata columns can also be included.
#' 
#' @param raster_df Data frame (or file name to csv importable as such), each row a spike; must have columns: cell, time_in_ms, trial; optional columns: recording_name, hemisphere, genotype, sex, region, age.
#' @param bin_size Size of time bins in milliseconds (default: 10).
#' @param min_duration Minimum trial duration in milliseconds (default: 0).
#' @param max_displacement Max displacement of trial center in milliseconds (default: 1e9, i.e., "infinity").
#' @param sample_rt Sample rate in the default unit for neuron objects, Hz (default: 1e4).
#' @param time_cutoff Maximum time (in ms) to include spikes; spikes occurring after this time will be excluded (default: Inf).
#' @return A list of neuron objects (class \code{"neuron"}; see \code{\link{print.neuron}}, \code{\link{summary.neuron}}, and \code{\link{plot.neuron}}), one per unique cell in the raster data.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 2, 2, 2, 2),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 1, 1, 1, 1)
#' )
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#' names(neurons)
load.rasters.as.neurons <- function(
    raster_df,
    bin_size = 10.0, 
    min_duration = 0,
    max_displacement = 1e9,
    sample_rt = 1e4,
    time_cutoff = Inf
  ) {
    
    # Load data
    if (is.character(raster_df)) {
      raster_df <- as.data.frame(read.csv(raster_df))
    }
    
    # Initiate list to hold neurons
    neuron_list <- list()
    
    cell_nums <- unique(raster_df$cell)
    for (c in cell_nums) {
      
      # Make name for new neuron
      new_name <- paste0("neuron_", c)
      # Grab raster
      c_mask <- raster_df$cell == c
      raster <- raster_df[c_mask, c("time_in_ms", "trial")]
      colnames(raster) <- c("time", "trial")
      raster <- raster[raster$time <= time_cutoff,]
      # Extract meta data
      recording_name <- "not_provided"
      if ("recording_name" %in% colnames(raster_df)) {
        recording_name <- unique(raster_df$recording_name[c_mask])
        if (length(recording_name) != 1) recording_name <- "not_provided"
      } 
      hemi <- "not_provided"
      if ("hemi" %in% colnames(raster_df)) {
        hemi <- unique(raster_df$hemi[c_mask])
        if (length(hemi) != 1) hemi <- "not_provided"
      }
      genotype <- "not_provided"
      if ("genotype" %in% colnames(raster_df)) {
        genotype <- unique(raster_df$genotype[c_mask])
        if (length(genotype) != 1) genotype <- "not_provided"
      }
      sex <- "not_provided"
      if ("sex" %in% colnames(raster_df)) {
        sex <- unique(raster_df$sex[c_mask])
        if (length(sex) != 1) sex <- "not_provided"
      }
      region <- "not_provided"
      if ("region" %in% colnames(raster_df)) {
        region <- unique(raster_df$region[c_mask])
        if (length(region) != 1) region <- "not_provided"
      }
      age <- "not_provided"
      if ("age" %in% colnames(raster_df)) {
        age <- unique(raster_df$age[c_mask])
        if (length(age) != 1) age <- "not_provided"
      }
      
      # Make new neuron object
      new_neuron <- new.neuron(
        id_num = c,
        recording_name = recording_name,
        genotype = genotype,
        sex = sex,
        hemi = hemi,
        region = region,
        age = age,
        unit_time = "ms",
        unit_data = "spike",
        t_per_bin = bin_size,
        sample_rate = sample_rt
      )
      raster <- as.matrix(raster)
      .neuron_ptr(new_neuron)$load_spike_raster_R(raster, min_duration, max_displacement)
      
      # Save in list
      neuron_list[[new_name]] <- new_neuron
      
    }
    
    return(neuron_list)
    
  }

# Accessor functions for neuron objects #################################################################################

#' Fetch a neuron's trial data matrix
#'
#' @param nrn A neuron object.
#' @return A numeric matrix of trial data, rows as time bins and columns as trials.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' fetch.trial.data(nrn)
fetch.trial.data <- function(nrn) {
  .neuron_ptr(nrn)$fetch_trial_data_R()
}

#' Load a trial data matrix into a neuron object
#'
#' Loads a trial data matrix directly into a neuron object, bypassing raster parsing. Mainly
#' useful for constructing a neuron that shares another neuron's already-loaded trial data.
#'
#' @param nrn A neuron object.
#' @param trial_data A numeric matrix of trial data, rows as time bins and columns as trials
#'   (e.g. from \code{\link{fetch.trial.data}}).
#' @return \code{nrn}, invisibly. Modifies \code{nrn} in place.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' nrn_copy <- new.neuron(t_per_bin = fetch.id.data(nrn)$t_per_bin)
#' load.trial.data(nrn_copy, fetch.trial.data(nrn))
load.trial.data <- function(nrn, trial_data) {
  .neuron_ptr(nrn)$load_trial_data_R(trial_data)
  invisible(nrn)
}

#' Fetch a neuron's spike raster
#'
#' @param nrn A neuron object.
#' @return A numeric matrix giving the neuron's spike raster (assumes it has already been
#'   loaded).
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' fetch.spike.raster(nrn)
fetch.spike.raster <- function(nrn) {
  .neuron_ptr(nrn)$fetch_spike_raster_R()
}

#' Fetch a neuron's computed empirical autocorrelation
#'
#' @param nrn A neuron object.
#' @return A numeric vector of autocorrelation values by lag (assumes autocorrelation has
#'   already been computed with \code{\link{compute.autocorr}}).
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' compute.autocorr(nrn)
#' fetch.autocorr(nrn)
fetch.autocorr <- function(nrn) {
  .neuron_ptr(nrn)$fetch_autocorr_R()
}

#' Fetch a neuron's fitted exponential-decay parameters
#'
#' @param nrn A neuron object.
#' @return A named numeric vector with elements \code{A}, \code{tau}, and \code{bias_term}
#'   (assumes a fit has already been run with \code{\link{fit.edf.autocorr}}).
#' @export
#' @examples
#' # Synthetic spikes: 20 one-second trials in 10 ms bins, with spiking probability
#' # following a slowly varying AR(1) drive (autocorrelation time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:20, function(trial) {
#'   drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'   p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'   data.frame(cell = 1, time_in_ms = 10 * which(stats::runif(100) < p_spike), trial = trial)
#' }))
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' compute.autocorr(nrn)
#' fit.edf.autocorr(nrn)
#' fetch.edf.parameters(nrn)
fetch.edf.parameters <- function(nrn) {
  .neuron_ptr(nrn)$fetch_EDF_parameters()
}

#' Fetch a neuron's identifying metadata
#'
#' @param nrn A neuron object.
#' @return A list of the neuron's identifying fields and metadata (id number, recording name,
#'   type, genotype, sex, hemisphere, region, age, whether simulated, units, bin size, and
#'   sample rate).
#' @export
#' @examples
#' nrn <- new.neuron(id_num = 1, recording_name = "demo_recording", genotype = "WT")
#' fetch.id.data(nrn)
fetch.id.data <- function(nrn) {
  .neuron_ptr(nrn)$fetch_id_data()
}

#' Fetch a neuron's mean spike rate
#'
#' @param nrn A neuron object (assumes trial data has already been loaded).
#' @return A named numeric vector with elements \code{lambda} (mean spike rate per raw time
#'   unit) and \code{lambda_bin} (mean spike rate per bin).
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' fetch.lambda(nrn)
fetch.lambda <- function(nrn) {
  .neuron_ptr(nrn)$fetch_lambda()
}

#' Compute cross-correlation between two neurons
#'
#' Computes the cross-correlation (raw or Pearson) between a reference neuron's spike train and
#' a lagged copy of a comparison neuron's spike train. It's a wrapper around the
#' \code{compute_crosscorrelation_R} method of the neuron class.
#'
#' @param nrn Reference neuron object.
#' @param nrn_compare Comparison neuron object; must have trial length at least as long as
#'   \code{nrn}'s.
#' @param bin_count_action Method for counting spikes in each bin; one of "boolean", "mean", or
#'   "sum" (default: "sum").
#' @param max_lag Maximum lag (in units of the trial data) to compute cross-correlation for.
#' @param use_raw Logical indicating whether to use raw cross-correlation (true) or standard
#'   centered and normalized correlation (false) (default: TRUE).
#' @param verbose Logical indicating whether to print progress information (default: FALSE).
#' @return A numeric vector of cross-correlation values at lags from zero to \code{max_lag}.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 2, 2, 2, 2),
#'   time_in_ms = c(10, 20, 30, 40, 12, 22, 32, 42),
#'   trial      = c(1, 1, 1, 1, 1, 1, 1, 1)
#' )
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 1)
#' compute.crosscorr(neurons[["neuron_1"]], neurons[["neuron_2"]], max_lag = 5)
compute.crosscorr <- function(
    nrn,
    nrn_compare,
    bin_count_action = "sum",
    max_lag,
    use_raw = TRUE,
    verbose = FALSE
  ) {
    .neuron_ptr(nrn)$compute_crosscorrelation_R(
      .neuron_ptr(nrn_compare, "nrn_compare"), bin_count_action, max_lag, use_raw, verbose
    )
  }

# Helper function for plotting
make.plot.title <- function(
    neuron,                   # neuron object
    plot_title
  ) {
    
    # Grab neuron ID info
    id_data <- fetch.id.data(neuron)
    recording_name <- id_data$recording_name
    id_num <- id_data$id_num
    genotype <- id_data$genotype
    sex <- id_data$sex
    hemi <- id_data$hemi
    region <- id_data$region
    age <- id_data$age
    sim <- id_data$sim
    if (sim) id_num <- paste(id_num, "(sim)")
    
    # Make plot title 
    plot_title <- paste0(
      plot_title,
      ", neuron ", recording_name, ", #", id_num
    )
    # Add covariates
    for (var in c(genotype, sex, hemi, region, age)) {
      if (var != "not provided" && var != "not_provided") {
        plot_title <- paste0(plot_title, ", ", var)
      }
    }
    
    return(plot_title)
    
  }

#' Plot autocorrelation of a neuron
#'
#' Fetches and plots autocorrelation information from a neuron object. Assumes the autocorrelation has already been computed. Called by \code{plot.neuron(nrn, type = "autocorrelation")}.
#'
#' @param nrn Neuron object for which to plot autocorrelation.
#' @param plot_title Title for the plot (default: "Est. autocorr").
#' @param bias_term Bias term to plot as a horizontal line (default: NULL).
#' @param plot_time_cutoff Maximum lag (in bins) to display on the x-axis (default: Inf).
#' @param return_plot Logical indicating whether to return the ggplot object (TRUE) or print it (FALSE) (default: FALSE).
#' @return A ggplot object showing the estimated and fitted autocorrelation.
#' @export
#' @examples
#' # Synthetic spikes: 20 one-second trials in 10 ms bins, with spiking probability
#' # following a slowly varying AR(1) drive (autocorrelation time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:20, function(trial) {
#'   drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'   p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'   data.frame(cell = 1, time_in_ms = 10 * which(stats::runif(100) < p_spike), trial = trial)
#' }))
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' compute.autocorr(nrn)
#' fit.edf.autocorr(nrn)
#' plot_autocorrelation(nrn)
plot_autocorrelation <- function(
    nrn,
    plot_title = "Est. autocorr",
    bias_term = NULL,
    plot_time_cutoff = Inf,
    return_plot = FALSE
  ) {
    
    # Make title
    plot_title <- make.plot.title(nrn, plot_title)
    
    # Fetch estimated and fitted autocorrelation
    autocorr <- fetch.autocorr(nrn)
    autocorr_edf <- .neuron_ptr(nrn)$fetch_autocorr_edf_R()
    
    # Make data frame for plotting 
    df_temp <- data.frame(
      autocorrelation = autocorr[2:length(autocorr)],
      bin = seq(from = 1, to = length(autocorr) - 1, by = 1)
    )
    if (length(autocorr_edf) > 1) {
      df_temp$autocorrelation_fitted <- autocorr_edf[2:length(autocorr_edf)]
    }
    df_temp <- df_temp[df_temp$bin <= plot_time_cutoff,]
    
    # Make plot
    title_size <- 14 
    axis_size <- 12 
    legend_size <- 10
    plt <- ggplot2::ggplot(df_temp) +
      ggplot2::geom_line(ggplot2::aes(x = .data$bin, y = .data$autocorrelation), color = "blue") +
      ggplot2::labs(
        title = plot_title,
        x = "Lag (bins)",
        y = "Autocorrelation"
      ) + 
      ggplot2::theme_minimal() + 
      ggplot2::theme(
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
        plot.title = ggplot2::element_text(hjust = 0.5, size = title_size),
        axis.title = ggplot2::element_text(size = axis_size),
        axis.text = ggplot2::element_text(size = axis_size),
        legend.title = ggplot2::element_text(size = legend_size),
        legend.text = ggplot2::element_text(size = legend_size),
        legend.position = "bottom"
      )
    if (!is.null(bias_term)) {
      plt <- plt + ggplot2::geom_hline(yintercept = bias_term, linewidth = 2, linetype = "dotted", color = "darkgray")
    }
    if (length(autocorr_edf) > 1) {
      plt <- plt + ggplot2::geom_line(ggplot2::aes(x = .data$bin, y = .data$autocorrelation_fitted), color = "red")
    }
    if (return_plot) {
      return(plt)
    } else {
      print(plt)
      return(invisible(NULL))
    }
    
  }

#' Plot spike raster of a neuron
#'
#' Fetches and plots the spike raster from a neuron object. Assumes the spike raster has already been loaded. Called by \code{plot.neuron(nrn, type = "raster")} (the default plot for a neuron).
#'
#' @param nrn Neuron object for which to plot spike raster.
#' @param plot_title Title for the plot (default: "Spike raster").
#' @param zero_as_onset Logical indicating whether to plot a vertical line at time zero to indicate stimulus onset (default: TRUE).
#' @param return_plot Logical indicating whether to return the ggplot object (TRUE) or print it (FALSE) (default: FALSE).
#' @return A ggplot object showing the spike raster.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' plot_raster(nrn)
plot_raster <- function(
    nrn,
    plot_title = "Spike raster",
    zero_as_onset = TRUE,
    return_plot = FALSE
  ) {
    
    # Grab raster and time bounds
    spike.raster <- as.data.frame(fetch.spike.raster(nrn))
    total_time <- max(spike.raster$time) - min(spike.raster$time)
    dx <- total_time * 0.0025
    
    # Make plot
    title_size <- 14 
    axis_size <- 12 
    legend_size <- 10
    plt <- ggplot2::ggplot(spike.raster) +
      ggplot2::geom_segment(
        ggplot2::aes(x = .data$time - dx, xend = .data$time + dx, y = .data$trial, yend = .data$trial),
        color = "black",
        linewidth = 0.5
      ) +
      ggplot2::labs(
        title = make.plot.title(nrn, plot_title),
        x = "Time (ms)",
        y = "Trial"
      ) + 
      ggplot2::theme_minimal()
    if (zero_as_onset && min(spike.raster$time) <= 0) plt <- plt + 
      ggplot2::geom_vline(xintercept = 0, linetype = "solid", linewidth = 1, color = "darkblue") 
    plt <- plt + 
      ggplot2::theme(
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
        plot.title = ggplot2::element_text(hjust = 0.5, size = title_size),
        axis.title = ggplot2::element_text(size = axis_size),
        axis.text = ggplot2::element_text(size = axis_size),
        legend.title = ggplot2::element_text(size = legend_size),
        legend.text = ggplot2::element_text(size = legend_size),
        legend.position = "bottom"
      )
    
    if (return_plot) {
      return(plt)
    } else {
      print(plt)
      return(invisible(NULL))
    }

  }

# S3 methods for neuron objects ##########################################################################################
#
# These target the "neuron" wrapper class (see new_neuron_wrapper()/.neuron_ptr() above), a
# plain S3 list, not the underlying Rcpp Modules object -- so, unlike when neuron objects
# exposed that object directly, auto-printing a neuron at the console (typing nrn by itself)
# already goes through ordinary S3 print() dispatch; no S4 show() method is needed.

#' Print a neuron object
#'
#' Terse console summary of a neuron object (class \code{"neuron"}, as created by \code{\link{new.neuron}}/\code{\link{load.rasters.as.neurons}}): its identifying metadata, whether trial data has been loaded, and whether autocorrelation has been computed. A neuron object is a plain S3 wrapper around the package's internal C++ representation, so auto-printing it at the console (typing it by itself, rather than calling \code{print()} explicitly) already goes through ordinary S3 dispatch to this method, with no special handling needed.
#'
#' @param x A neuron object.
#' @param ... Unused; present for S3 consistency.
#' @return \code{x}, invisibly.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' print(nrn) # or just: nrn
print.neuron <- function(x, ...) {

    id_data <- fetch.id.data(x)
    has_trial_data <- nrow(fetch.trial.data(x)) > 0
    has_autocorr <- length(fetch.autocorr(x)) > 0

    header <- paste0("<neuron> #", id_data$id_num, " (", id_data$recording_name, ")")
    if (id_data$sim) header <- paste0(header, " [simulated]")
    cat(header, "\n")
    cat("  type:", id_data$type, "\n")
    for (field in c("genotype", "sex", "hemi", "region", "age")) {
      val <- id_data[[field]]
      if (!(val %in% c("not_provided", "not provided"))) cat("  ", field, ": ", val, "\n", sep = "")
    }
    cat("  trial data loaded:", has_trial_data, "\n")
    if (has_trial_data) {
      lambda <- fetch.lambda(x)
      cat("    lambda:    ", signif(unname(lambda["lambda"]), 4), id_data$unit_data, "per", id_data$unit_time, "\n")
      cat("    lambda_bin:", signif(unname(lambda["lambda_bin"]), 4), id_data$unit_data, "per bin\n")
    }
    cat("  autocorrelation computed:", has_autocorr, "\n")

    invisible(x)

  }

#' Summarize a neuron object
#'
#' Builds a fuller summary of a neuron object (class \code{"neuron"}, as created by \code{\link{new.neuron}}/\code{\link{load.rasters.as.neurons}}) than \code{\link{print.neuron}} gives: identifying metadata, whether trial data is loaded (and, if so, its mean spike rate), whether autocorrelation has been computed, and whether an exponential-decay fit (and its parameters) is available.
#'
#' @param object A neuron object.
#' @param ... Unused; present for S3 consistency.
#' @return A \code{summary.neuron} object, printed by its own \code{\link{print.summary.neuron}} method.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' summary(nrn)
summary.neuron <- function(object, ...) {

    id_data <- fetch.id.data(object)
    has_trial_data <- nrow(fetch.trial.data(object)) > 0
    has_autocorr <- length(fetch.autocorr(object)) > 0
    has_fit <- length(.neuron_ptr(object)$fetch_autocorr_edf_R()) > 0

    out <- list(
      id_data = id_data,
      has_trial_data = has_trial_data,
      has_autocorr = has_autocorr,
      has_fit = has_fit,
      lambda = if (has_trial_data) fetch.lambda(object) else NULL,
      edf_parameters = if (has_fit) fetch.edf.parameters(object) else NULL
    )
    class(out) <- "summary.neuron"
    out

  }

#' Print a neuron summary
#'
#' Formats a \code{summary.neuron} object (as returned by \code{\link{summary.neuron}}) for console display.
#'
#' @param x A \code{summary.neuron} object, from \code{\link{summary.neuron}}.
#' @param ... Unused; present for S3 consistency.
#' @return \code{x}, invisibly.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' print(summary(nrn)) # print() dispatches to print.summary.neuron() automatically
print.summary.neuron <- function(x, ...) {

    id_data <- x$id_data
    cat("Neuron #", id_data$id_num, " (", id_data$recording_name, ")\n", sep = "")
    cat("  type:", id_data$type, "\n")
    cat("  simulated:", id_data$sim, "\n")
    for (field in c("genotype", "sex", "hemi", "region", "age")) {
      val <- id_data[[field]]
      if (!(val %in% c("not_provided", "not provided"))) cat("  ", field, ": ", val, "\n", sep = "")
    }
    cat("  unit_time:", id_data$unit_time, "\n")
    cat("  t_per_bin:", id_data$t_per_bin, id_data$unit_time, "\n")
    cat("  sample_rate:", id_data$sample_rate, id_data$unit_sample_rate, "\n")
    cat("  trial data loaded:", x$has_trial_data, "\n")
    if (x$has_trial_data) {
      cat("    lambda:    ", signif(unname(x$lambda["lambda"]), 4), id_data$unit_data, "per", id_data$unit_time, "\n")
      cat("    lambda_bin:", signif(unname(x$lambda["lambda_bin"]), 4), id_data$unit_data, "per bin\n")
    }
    cat("  autocorrelation computed:", x$has_autocorr, "\n")
    cat("  exponential decay fit:", x$has_fit, "\n")
    if (x$has_fit) {
      edf <- x$edf_parameters
      cat("    A:        ", signif(unname(edf["A"]), 4), "\n")
      cat("    tau:      ", signif(unname(edf["tau"]), 4), id_data$unit_time, "\n")
      cat("    bias_term:", signif(unname(edf["bias_term"]), 4), "\n")
    }

    invisible(x)

  }

#' Plot a neuron object
#'
#' Default \code{plot} method for neuron objects (class \code{"neuron"}, as created by \code{\link{new.neuron}}/\code{\link{load.rasters.as.neurons}}). Dispatches to \code{\link{plot_raster}} or \code{\link{plot_autocorrelation}} depending on \code{type}, defaulting to the raster view.
#'
#' @param x A neuron object.
#' @param type One of "raster" (default) or "autocorrelation", specifying which view of the neuron to plot.
#' @param ... Additional arguments passed on to \code{\link{plot_raster}} or \code{\link{plot_autocorrelation}}.
#' @return Whatever \code{\link{plot_raster}}/\code{\link{plot_autocorrelation}} returns (a ggplot object if \code{return_plot = TRUE}, otherwise \code{NULL}, invisibly).
#' @export
#' @examples
#' # Synthetic spikes: 20 one-second trials in 10 ms bins, with spiking probability
#' # following a slowly varying AR(1) drive (autocorrelation time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:20, function(trial) {
#'   drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'   p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'   data.frame(cell = 1, time_in_ms = 10 * which(stats::runif(100) < p_spike), trial = trial)
#' }))
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' compute.autocorr(nrn)
#' fit.edf.autocorr(nrn)
#'
#' plot(nrn) # raster view (the default)
#' plot(nrn, type = "autocorrelation")
plot.neuron <- function(x, type = c("raster", "autocorrelation"), ...) {
    type <- match.arg(type)
    if (type == "raster") {
      plot_raster(x, ...)
    } else {
      plot_autocorrelation(x, ...)
    }
  }

#' Helper function for testing assumption of autocorrelation processing
#'
#' The approach we're using is valid if autocorr (red lines) is below mean firing rate (blue line). If so, then the equation we're using to convert spiking autocorr to guassian sigma should work. Thin wrapper around \code{\link{plot.neuronsDG_autocorr_table}}, which does the actual plotting.
#'
#' @param autocor_results Data frame of autocorrelation results from the \code{process.autocorr} function.
#' @return Nothing; this function produces a base-R plot for visual inspection.
#' @export
#' @examples
#' # Synthetic spikes for two cells: 20 one-second trials each in 10 ms bins, with
#' # spiking probability following a slowly varying AR(1) drive (time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:2, function(cell) {
#'   do.call(rbind, lapply(1:20, function(trial) {
#'     drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'     p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'     spikes <- 10 * which(stats::runif(100) < p_spike)
#'     data.frame(cell = cell, time_in_ms = spikes, trial = trial)
#'   }))
#' }))
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#' batch <- process.autocorr(neurons)
#' test.sigma.assumption(batch)
test.sigma.assumption <- function(
    autocor_results
  ) {
    if (!inherits(autocor_results, "neuronsDG_autocorr_table")) {
      class(autocor_results) <- c("neuronsDG_autocorr_table", class(autocor_results))
    }
    plot(autocor_results)
  }

#' Plot an autocorrelation summary table
#'
#' \code{plot} method for the data frame returned by \code{\link{process.autocorr}}. Checks the assumption behind the sigma-fitting equation used to convert spiking autocorrelation to a dichotomized-Gaussian sigma: the approach is valid if autocorrelation (red lines) stays below mean firing rate (blue line).
#'
#' @param x A \code{neuronsDG_autocorr_table} object, i.e. the output of \code{\link{process.autocorr}}.
#' @param ... Unused; present for S3 consistency.
#' @return \code{x}, invisibly. Produces a base-R plot as a side effect.
#' @export
#' @examples
#' # Synthetic spikes for two cells: 20 one-second trials each in 10 ms bins, with
#' # spiking probability following a slowly varying AR(1) drive (time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:2, function(cell) {
#'   do.call(rbind, lapply(1:20, function(trial) {
#'     drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'     p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'     spikes <- 10 * which(stats::runif(100) < p_spike)
#'     data.frame(cell = cell, time_in_ms = spikes, trial = trial)
#'   }))
#' }))
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#' batch <- process.autocorr(neurons)
#' plot(batch)
plot.neuronsDG_autocorr_table <- function(x, ...) {

    x <- x[order(x$lambda_bin),]
    these_cols <- c(
      "lambda_bin",
      "max_autocorr",
      "mean_autocorr",
      "min_autocorr"
    )
    plot(
      x[,2],
      ylim = c(0, max(x[,these_cols])*1.1),
      type = "l",
      ylab = "value",
      xlab = "neuron (sorted by lambda_bin)",
      col = "blue"
    )
    lines(x$max_autocorr, col = "red4")
    lines(x$mean_autocorr, col = "red3")
    lines(x$min_autocorr, col = "red")

    invisible(x)

  }

#' Function to process autocorrelation of neuron list
#' 
#' First estimates autocorrelation of each neuron in the list, then fits an exponential decay function to the estimated autocorrelation, and finally collects and returns summary statistics for each neuron.
#' 
#' @param neuron_list An R list of neuron objects.
#' @param bin_count_action Method for counting spikes in each bin when computing autocorrelation; one of "boolean", "mean", or "sum" (default: "sum").
#' @param max_lag Maximum lag (in units of the trial data) to compute autocorrelation; if 0, uses the number of time bins in the neuron's trial data (default: 0).
#' @param A0 Initial guess for amplitude parameter of exponential decay function (default: 0.001).
#' @param tau0 Initial guess for time constant parameter of exponential decay function (default: 1.0).
#' @param ctol Convergence tolerance for fitting exponential decay function (default: 1e-8).
#' @param max_evals Maximum number of evaluations for fitting exponential decay function (default: 500).
#' @param check_autofiring_ratio Logical indicating whether to check the assumption that autocorrelation values are below the mean firing rate with \code{test.sigma.assumption} function (default: FALSE).
#' @param print_plots Logical indicating whether to print autocorrelation plots for each neuron (default: FALSE).
#' @param plot_time_cutoff Maximum lag (in bins) to display on the x-axis of plots (default: Inf).
#' @param use_raw Logical indicating whether to use raw autocorrelation (true) or standard centered and normalized correlation (false) (default: TRUE).
#' @return A \code{neuronsDG_autocorr_table} object: a data frame with one row per neuron and columns for lambda (mean spike rate per ms and per bin), amplitude (A), time constant (tau), bias term, first autocorrelation value, maximum autocorrelation value, mean autocorrelation value, and minimum autocorrelation value. See \code{\link{plot.neuronsDG_autocorr_table}}.
#' @export
#' @examples
#' # Synthetic spikes for two cells: 20 one-second trials each in 10 ms bins, with
#' # spiking probability following a slowly varying AR(1) drive (time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:2, function(cell) {
#'   do.call(rbind, lapply(1:20, function(trial) {
#'     drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'     p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'     spikes <- 10 * which(stats::runif(100) < p_spike)
#'     data.frame(cell = cell, time_in_ms = spikes, trial = trial)
#'   }))
#' }))
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#' process.autocorr(neurons)
process.autocorr <- function(
    neuron_list,
    bin_count_action = "sum", 
    max_lag = 0,
    A0 = 0.001,
    tau0 = 1.0,
    ctol = 1e-8,
    max_evals = 500,
    check_autofiring_ratio = FALSE,
    print_plots = FALSE,
    plot_time_cutoff = Inf,
    use_raw = TRUE
  ) {
    
    # Array to hold results
    autocor_results <- c()
    
    # Find max lag if needed
    if (max_lag == 0) {
      trial_lengths <- rep(Inf, length(neuron_list))
      for (i in seq_along(neuron_list)) {
        nrn <- neuron_list[[i]]
        trial_lengths[i] <- nrow(fetch.trial.data(nrn))
      }
      max_lag <- min(trial_lengths)
    }

    # Loop through neurons in the list
    for (i in seq_along(neuron_list)) {

      # Grab neuron
      nrn <- neuron_list[[i]]

      # Set exponential decay function (EDF) parameters
      .neuron_ptr(nrn)$set_edf_initials(A0, tau0)
      .neuron_ptr(nrn)$set_edf_termination(ctol, max_evals)

      # Compute autocorrelation
      .neuron_ptr(nrn)$compute_autocorrelation(bin_count_action, max_lag, use_raw)

      # Fit autocorrelation
      .neuron_ptr(nrn)$fit_autocorrelation()

      # Fetch results
      edf_results <- fetch.edf.parameters(nrn)
      # ... get amplitude
      A <- edf_results["A"]
      # ... get time constant
      tau <- edf_results["tau"]
      # ... get bias term
      bias_term <- edf_results["bias_term"]
      # ... get lambda (mean spike rate, per ms and per bin)
      lambda <- fetch.lambda(nrn)
      # ... get series of EDF-fitted autocorrelation values
      autocorr_edf <- .neuron_ptr(nrn)$fetch_autocorr_edf_R()
      
      # Collect results and separate out the first predicted autocorrelation value
      autocor_results_r <- c(
        lambda, # vector of length two
        A,
        tau,
        bias_term,
        autocorr_edf[1],
        max(autocorr_edf[2:length(autocorr_edf)]),
        mean(autocorr_edf[2:length(autocorr_edf)]), 
        min(autocorr_edf[2:length(autocorr_edf)])
      )
      
      # Save results with those from other neurons
      autocor_results <- rbind(autocor_results, autocor_results_r)
      
      # Print plots 
      if (print_plots) {
        
        # Grab neuron ID info
        id_data <- fetch.id.data(nrn)
        recording_name <- id_data$recording_name
        sim <- id_data$sim
        if (sim) recording_name <- paste(recording_name, "(sim)")
        
        print(plot_autocorrelation(nrn, "Est. autocorr", bias_term, plot_time_cutoff))
        
      }
      
    }
    
    autocor_results <- data.frame(names(neuron_list), autocor_results)
    
    rownames(autocor_results) <- NULL
    colnames(autocor_results) <- c(
      "cell",
      "lambda_ms",
      "lambda_bin",
      "A", 
      "tau", 
      "bias_term",
      "autocorr1",
      "max_autocorr",
      "mean_autocorr",
      "min_autocorr"
    )
    class(autocor_results) <- c("neuronsDG_autocorr_table", class(autocor_results))

    # Convert to data frame
    if (check_autofiring_ratio) {
      test.sigma.assumption(autocor_results)
    }

    return(autocor_results)

  }

#' Function to estimate autocorrelation parameters using dichotomized Gaussian simulations
#' 
#' This function performs the same estimate-and-fit procedure as \code{process.autocorr}, but does so multiple times for each neuron using simulated spike rasters generated from a dichotomized Gaussian model of that neuron. 
#' 
#' @param neuron_list An R list of neuron objects.
#' @param n_trials_per_sim Number of trials to simulate for each simulation (default: 300).
#' @param n_sims_per_neurons Number of simulations to run for each neuron (default: 100).
#' @param bin_count_action Method for counting spikes in each bin when computing autocorrelation; one of "boolean", "mean", or "sum" (default: "sum").
#' @param max_lag Maximum lag (in raw, unbinned units of each neuron's own trial data) to compute autocorrelation for both the original and each dichotomized-Gaussian-simulated spike raster; if 0, uses the shortest raw trial length across \code{neuron_list} (default: 0).
#' @param A0 Initial guess for amplitude parameter of exponential decay function (default: 0.001).
#' @param tau0 Initial guess for time constant parameter of exponential decay function (default: 1.0).
#' @param ctol Convergence tolerance for fitting exponential decay function (default: 1e-8).
#' @param max_evals Maximum number of evaluations for fitting exponential decay function (default: 500).
#' @param use_raw Logical indicating whether to use raw autocorrelation (true) or standard centered and normalized correlation (false) (default: TRUE).
#' @param seed Integer seed for the dichotomized-Gaussian simulation draws (default: 12345). These draws are made by a self-contained C++ random number generator, not R's own, so \code{set.seed()} has no effect on them -- reproducibility is controlled entirely by this argument. Each neuron in \code{neuron_list} gets its own seed, offset from this one so that neurons don't share a draw sequence.
#' @return A \code{neuronsDG_estimates} object: a list containing a data frame of autocorrelation parameter estimates (one row per simulation), a data frame of neuron identifiers (one row per neuron), and the number of simulations run per neuron. See \code{\link{print.neuronsDG_estimates}}.
#' @export
#' @examples
#' # A well-conditioned example needs more trials/spikes than process.autocorr()'s
#' # minimal examples, so the dichotomized-Gaussian fit underneath isn't degenerate.
#' set.seed(42)
#' make_cell <- function(cell_id, hemi, n_trials = 20, trial_dur = 100, n_spikes = 10) {
#'   times <- unlist(lapply(
#'     seq_len(n_trials), function(tr) sort(sample(seq_len(trial_dur), n_spikes))
#'   ))
#'   data.frame(
#'     cell = cell_id, time_in_ms = times,
#'     trial = rep(seq_len(n_trials), each = n_spikes), hemi = hemi
#'   )
#' }
#' raster_df <- rbind(make_cell(1, "left"), make_cell(2, "right"))
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#'
#' ests <- estimate.autocorr.params(
#'   neuron_list = neurons, n_trials_per_sim = 10, n_sims_per_neurons = 2, seed = 1
#' )
#' ests
estimate.autocorr.params <- function(
    neuron_list,
    n_trials_per_sim = 300,
    n_sims_per_neurons = 100,
    bin_count_action = "sum", # "boolean", "mean", or "sum"
    max_lag = 0,
    A0 = 0.001,
    tau0 = 1.0,
    ctol = 1e-8,
    max_evals = 500,
    use_raw = TRUE,
    seed = 12345
  ) {
    
    # Find max lag if needed
    # ... max_lag must be in the same (raw, unbinned) time units as each neuron's
    #      trial data, matching what compute_autocorrelation() expects for the
    #      original (non-simulated) neuron; see neuron::estimate_autocorr_params,
    #      which separately converts to bin units for the simulated neurons.
    if (max_lag == 0) {
      trial_lengths <- rep(Inf, length(neuron_list))
      for (i in seq_along(neuron_list)) {
        nrn <- neuron_list[[i]]
        trial_lengths[i] <- nrow(fetch.trial.data(nrn))
      }
      max_lag <- min(trial_lengths)
    }

    # Pre-allocate matrix
    n_neurons <- length(neuron_list)
    dg_estimates <- matrix(NA_real_, nrow = n_sims_per_neurons * n_neurons, ncol = 9)
    
    # Initialize neuron id df
    neuron_id <- data.frame()
    
    # Loop through neurons in the list
    for (i in seq_along(neuron_list)) {
      
      # Get neuron 
      nrn <- neuron_list[[i]]
      
      # Get neuron id
      nrn_id <- as.data.frame(lapply(fetch.id.data(nrn), rep, times = 1))
      neuron_id <- rbind(neuron_id, nrn_id)

      # Run simulations to estimate value for this neuron and load into matrix
      row_idx_initial <- (i - 1) * n_sims_per_neurons + 1
      row_idx_final <- i * n_sims_per_neurons
      row_idx <- row_idx_initial:row_idx_final
      dg_estimates[row_idx,] <- .neuron_ptr(nrn)$estimate_autocorr_params(
        n_trials_per_sim,
        n_sims_per_neurons,
        max_lag,
        bin_count_action,
        A0,
        tau0,
        ctol,
        max_evals,
        use_raw,
        FALSE,
        as.integer(seed) + i # distinct, deterministic seed per neuron
      )
      
    }
    
    dg_estimates <- as.data.frame(dg_estimates)
    colnames(dg_estimates) <- c(
      "lambda_ms",
      "lambda_bin",
      "A", 
      "tau", 
      "bias_term",
      "autocorr1",
      "max_autocorr",
      "mean_autocorr",
      "min_autocorr"
    )
    
    result <- list(
      estimates = dg_estimates,
      neuron_id = neuron_id,
      n_sims_per_neurons = n_sims_per_neurons
    )
    class(result) <- c("neuronsDG_estimates", class(result))
    return(result)

  }

#' Print an autocorrelation-parameter estimate set
#'
#' Print method for the list returned by \code{\link{estimate.autocorr.params}}.
#'
#' @param x A \code{neuronsDG_estimates} object, from \code{\link{estimate.autocorr.params}}.
#' @param ... Unused; present for S3 consistency.
#' @return \code{x}, invisibly.
#' @export
#' @examples
#' set.seed(42)
#' times <- unlist(lapply(1:20, function(tr) sort(sample(1:100, 10))))
#' raster_df <- data.frame(cell = 1, time_in_ms = times, trial = rep(1:20, each = 10))
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#'
#' ests <- estimate.autocorr.params(
#'   neuron_list = list(nrn), n_trials_per_sim = 10, n_sims_per_neurons = 2, seed = 1
#' )
#' print(ests)
print.neuronsDG_estimates <- function(x, ...) {

    cat("<neuronsDG_estimates>\n")
    cat("  neurons:          ", nrow(x$neuron_id), "\n")
    cat("  sims per neuron:  ", x$n_sims_per_neurons, "\n")
    cat("  total simulations:", nrow(x$estimates), "\n")
    cat("  mean tau:         ", signif(mean(x$estimates$tau), 4), "\n")
    cat("  mean A:           ", signif(mean(x$estimates$A), 4), "\n")

    invisible(x)

  }

#' Function to analyze autocorrelation estimates with bootstrapping
#'
#' This function takes the output from \code{estimate.autocorr.params} and performs a bootstrap analysis to estimate the distribution of the mean time constant (tau) for different levels of specified covariates.
#'
#' @param ests A \code{neuronsDG_estimates} object (the output of \code{estimate.autocorr.params}), or a list of such objects.
#' @param covariate Character string or vector of character strings specifying the covariate(s) to analyze (e.g., "hemi").
#' @param n_bs Number of bootstrap resamples to perform (default: 1e4).
#' @return A \code{neuronsDG_analysis} object: a list with two elements:
#'  \describe{
#'    \item{resamples}{data frame with bootstrap resamples of the mean tau for each combination of covariate levels}
#'    \item{distribution_plot}{ggplot object showing the distribution of mean tau for each combination of covariate levels}
#'  }
#' See \code{\link{neuronsDG_analysis-methods}} for its \code{print}/\code{plot} methods.
#' @export
#' @examples
#' set.seed(42)
#' make_cell <- function(cell_id, hemi, n_trials = 20, trial_dur = 100, n_spikes = 10) {
#'   times <- unlist(lapply(
#'     seq_len(n_trials), function(tr) sort(sample(seq_len(trial_dur), n_spikes))
#'   ))
#'   data.frame(
#'     cell = cell_id, time_in_ms = times,
#'     trial = rep(seq_len(n_trials), each = n_spikes), hemi = hemi
#'   )
#' }
#' raster_df <- rbind(make_cell(1, "left"), make_cell(2, "right"))
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#'
#' ests <- estimate.autocorr.params(
#'   neuron_list = neurons, n_trials_per_sim = 10, n_sims_per_neurons = 2, seed = 1
#' )
#' result <- analyze.autocorr(ests, covariate = "hemi", n_bs = 50)
#' result
#' plot(result)
analyze.autocorr <- function(
    ests,
    covariate,
    n_bs = 1e4
  ) {
    
    # Check input types
    error_message <- "Input is not a valid estimate.autocorr.params output or list of such output."
    if (inherits(ests, "neuronsDG_estimates")) {
      if (!(all(covariate %in% names(ests$neuron_id)))) {
        stop("Covariate not found in neuron_id.")
      }
      # ... this is single input, wrap in list
      ests <- list(ests)
    } else if (is.list(ests) && !is.data.frame(ests)) {
      # ... check if list of proper inputs
      for (i in seq_along(ests)) {
        if (!inherits(ests[[i]], "neuronsDG_estimates")) {
          stop(error_message)
        }
        if (!(all(covariate %in% names(ests[[i]]$neuron_id)))) {
          stop("Covariate not found in neuron_id.")
        }
      }
    } else {
      stop(error_message)
    }
    
    # Combine batches into big data frame
    ests_all <- data.frame()
    for (i in seq_along(ests)) {
      
      # Grab estimate list 
      est <- ests[[i]]
      
      # Expand neuron_id 
      est$neuron_id <- est$neuron_id[rep(1:nrow(est$neuron_id), each = est$n_sims_per_neurons), ]
      
      # Combine with estimates 
      estimates_id <- cbind(est$estimates, est$neuron_id)
      
      # Add to big data frame
      ests_all <- rbind(ests_all, estimates_id)
      
    }
    
    # Get covariate levels and their interactions
    est_covariates <- list() 
    est_covariate_levels <- list()
    for (c in c(covariate)) {
      est_covariates[[c]] <- ests_all[,c]
      est_covariate_levels[[c]] <- unique(ests_all[,c])
    }
    cov_X <- do.call(expand.grid, list(est_covariate_levels, stringsAsFactors = FALSE))
    n_interX <- nrow(cov_X)
    
    # Run bootstraps 
    resamples <- matrix(NA, nrow = n_bs, ncol = n_interX)
    n_est <- nrow(ests_all)
    interX_names <- c()
    for (i in 1:n_interX) {
      
      lvl <- cov_X[i,]
      interX_names <- c(interX_names, paste0(lvl, collapse = "_"))
      lvl_mask <- rep(TRUE, n_est)
      
      if (length(lvl) == 1) {
        lvl_mask <- lvl_mask & ests_all[,c] == lvl
      } else {
        for (c in c(covariate)) {
          lvl_mask <- lvl_mask & ests_all[,c] == cov_X[i,c]
        }
      }
      
      if (any(lvl_mask)) {
        n_cells <- length(unique(ests_all$id_num))
        for (j in 1:n_bs) {
          # Net effect is to resample from each neuron's estimates in a way that 
          #   accounts for the uncertainty estimated by the DG. E.g., if there are n neurons, 
          #   each resample has a 1/n chance of drawing from a given neuron N; but, as N
          #   is represented by n_sims values from the DG simulations, the probability of a given value
          #   being drawn to represent N is determined by the simulations. 
          these_samples <- sample(ests_all[lvl_mask, "tau"], n_cells, replace = TRUE)
          resamples[j,i] <- mean(these_samples)
        }
      }
      
    }
    resamples <- as.data.frame(resamples)
    colnames(resamples) <- interX_names
    
    resamples <- resamples[, colSums(!is.na(resamples)) > 0]
    
    # Plot
    df <- data.frame(
      value = unlist(resamples, use.names = FALSE),
      group = rep(names(resamples), each = nrow(resamples))
    )
    
    # Plot
    title_size <- 14 
    axis_size <- 12 
    legend_size <- 10
    distribution_plot <- ggplot2::ggplot(df, ggplot2::aes(x = .data$value, fill = .data$group)) +
      ggplot2::geom_density(alpha = 0.6) +
      #scale_y_continuous(transform = "log1p") +
      ggplot2::labs(title = "Expected Time Constant", x = "ms", y = "Density") +
      ggplot2::theme_minimal() + 
      ggplot2::theme(
        panel.background = ggplot2::element_rect(fill = "white", colour = NA),
        plot.background  = ggplot2::element_rect(fill = "white", colour = NA),
        plot.title = ggplot2::element_text(hjust = 0.5, size = title_size),
        axis.title = ggplot2::element_text(size = axis_size),
        axis.text = ggplot2::element_text(size = axis_size),
        legend.title = ggplot2::element_text(size = legend_size),
        legend.text = ggplot2::element_text(size = legend_size),
        legend.position = "bottom"
      ) 
    
    result <- list(
      resamples = resamples,
      distribution_plot = distribution_plot
    )
    class(result) <- c("neuronsDG_analysis", class(result))
    return(result)

  }

#' Methods for autocorrelation bootstrap analyses
#'
#' \code{print} and \code{plot} methods for the list returned by \code{\link{analyze.autocorr}}. \code{plot.neuronsDG_analysis} simply displays the stored distribution plot.
#'
#' @param x A \code{neuronsDG_analysis} object, from \code{\link{analyze.autocorr}}.
#' @param ... Unused; present for S3 consistency.
#' @return \code{x}, invisibly. \code{plot.neuronsDG_analysis} prints \code{x$distribution_plot} as a side effect.
#' @name neuronsDG_analysis-methods
#' @examples
#' set.seed(42)
#' make_cell <- function(cell_id, hemi, n_trials = 20, trial_dur = 100, n_spikes = 10) {
#'   times <- unlist(lapply(
#'     seq_len(n_trials), function(tr) sort(sample(seq_len(trial_dur), n_spikes))
#'   ))
#'   data.frame(
#'     cell = cell_id, time_in_ms = times,
#'     trial = rep(seq_len(n_trials), each = n_spikes), hemi = hemi
#'   )
#' }
#' raster_df <- rbind(make_cell(1, "left"), make_cell(2, "right"))
#' neurons <- load.rasters.as.neurons(raster_df, bin_size = 10)
#'
#' ests <- estimate.autocorr.params(
#'   neuron_list = neurons, n_trials_per_sim = 10, n_sims_per_neurons = 2, seed = 1
#' )
#' result <- analyze.autocorr(ests, covariate = "hemi", n_bs = 50)
#' print(result)
#' plot(result)
NULL

#' @rdname neuronsDG_analysis-methods
#' @export
print.neuronsDG_analysis <- function(x, ...) {

    cat("<neuronsDG_analysis>\n")
    cat("  bootstrap resamples:", nrow(x$resamples), "\n")
    cat("  covariate groups:   ", paste(colnames(x$resamples), collapse = ", "), "\n")
    for (g in colnames(x$resamples)) {
      cat(sprintf("    %-20s mean tau = %s\n", g, signif(mean(x$resamples[[g]], na.rm = TRUE), 4)))
    }

    invisible(x)

  }

#' @rdname neuronsDG_analysis-methods
#' @export
plot.neuronsDG_analysis <- function(x, ...) {
    print(x$distribution_plot)
    invisible(x)
  }

#' Compute autocorrelation of single neuron object
#' 
#' This function computes the autocorrelation of a single neuron object using specified parameters. It's a wrapper around the \code{compute_autocorrelation} method of the neuron class.
#' 
#' @param nrn Neuron object for which to compute autocorrelation.
#' @param bin_count_action Method for counting spikes in each bin when computing autocorrelation; one of "boolean", "mean", or "sum" (default: "sum").
#' @param max_lag Maximum lag (in units of the trial data) to compute autocorrelation; if 0, uses the number of time bins in the neuron's trial data (default: 0).
#' @param use_raw Logical indicating whether to use raw autocorrelation (true) or standard centered and normalized correlation (false) (default: TRUE).
#' @return None. Modifies neuron in place.
#' @export
#' @examples
#' raster_df <- data.frame(
#'   cell       = c(1, 1, 1, 1, 1, 1, 1, 1),
#'   time_in_ms = c(10, 20, 30, 40, 15, 25, 35, 45),
#'   trial      = c(1, 1, 1, 1, 2, 2, 2, 2)
#' )
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' compute.autocorr(nrn)
#' fetch.autocorr(nrn)
compute.autocorr <- function(
    nrn,
    bin_count_action = "sum",
    max_lag = 0,
    use_raw = TRUE
  ) {
    if (max_lag == 0) {
      max_lag <- nrow(fetch.trial.data(nrn))
    }
    .neuron_ptr(nrn)$compute_autocorrelation(bin_count_action, max_lag, use_raw)
    invisible(NULL)
  }

#' Fit exponential decay function to autocorrelation of single neuron object
#' 
#' This function fits an exponential decay function to the autocorrelation of a single neuron object using specified parameters. It's a wrapper around the \code{fit_autocorrelation} method of the neuron class.
#'
#' @param nrn Neuron object for which to fit autocorrelation.
#' @param A0 Initial guess for amplitude parameter of exponential decay function (default: 0.001).
#' @param tau0 Initial guess for time constant parameter of exponential decay function (default: 1.0).
#' @param ctol Convergence tolerance for fitting exponential decay function (default: 1e-8).
#' @param max_evals Maximum number of evaluations for fitting exponential decay function (default: 500).
#' @return None. Modifies neuron in place.
#' @export
#' @examples
#' # Synthetic spikes: 20 one-second trials in 10 ms bins, with spiking probability
#' # following a slowly varying AR(1) drive (autocorrelation time constant ~45 ms)
#' set.seed(1)
#' raster_df <- do.call(rbind, lapply(1:20, function(trial) {
#'   drive <- stats::filter(stats::rnorm(100), 0.8, method = "recursive")
#'   p_spike <- 0.1 * exp(0.5 * as.numeric(drive))
#'   data.frame(cell = 1, time_in_ms = 10 * which(stats::runif(100) < p_spike), trial = trial)
#' }))
#' nrn <- load.rasters.as.neurons(raster_df, bin_size = 10)[["neuron_1"]]
#' compute.autocorr(nrn)
#' fit.edf.autocorr(nrn)
#' fetch.edf.parameters(nrn)
fit.edf.autocorr <- function(
    nrn,
    A0 = 0.001,
    tau0 = 1.0,
    ctol = 1e-8,
    max_evals = 500
  ) {
    .neuron_ptr(nrn)$set_edf_initials(A0, tau0)
    .neuron_ptr(nrn)$set_edf_termination(ctol, max_evals)
    .neuron_ptr(nrn)$fit_autocorrelation()
    invisible(NULL)
  }

