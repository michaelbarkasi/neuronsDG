## Resubmission (1.0.2)

This update fixes the 'Additional issues' (OpenBLAS and valgrind) reported
for 1.0.1 on the CRAN check results page.

Both had the same cause: `neuron::fit_autocorrelation()` in src/neuron.cpp
read the member `bias_term` (to set the optimizer's penalty scale) before
assigning it, and the `neuron` constructor left it uninitialised. On a freshly
constructed object the model fit therefore depended on whatever happened to be
in that memory. That is what valgrind reported (the uninitialised value
created in the Rcpp-exposed `neuron` constructor and propagating into NLopt),
and it is why the OpenBLAS check run got a different, degenerate fit that
later failed in a test with "matrix seems negative semi-definite". `bias_term`
is now assigned before use, and all scalar members of `neuron` are
default-initialised.

The examples for seven functions that fit this model now use richer
synthetic spike data, since the previous few-spike examples were too small
for a meaningful fit.

The remaining valgrind reports in the logs do not involve this package's code
(R's own lazy-load decompression, and long-double arithmetic inside Boost.Math).

## R CMD check results

0 errors | 1 warning | 2 notes

* The warning is a local toolchain artifact, not related to this package's
  code:

    Found the following significant warnings:
      Boolean.h:62:36: warning: unknown warning group '-Wfixed-enum-extension',
      ignored [-Wunknown-warning-option]

  This comes from Apple clang's own system header (R_ext/Boolean.h) on the
  local check machine's compiler version.

* One note is because `pandoc` is not installed on the local check machine
  ("Files 'README.md' or 'NEWS.md' cannot be checked without 'pandoc' being
  installed.").

* The other note ("Days since last update") is expected: this is a prompt
  fix requested by the CRAN team, due by 2027-01-11.

## Test environments

* local macOS (aarch64-apple-darwin), R 4.5.2, RcppEigen 0.5.0.1-1 (Eigen 5.0.1)

## Downstream dependencies

There are no reverse dependencies.
