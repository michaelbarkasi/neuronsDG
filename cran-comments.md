## Resubmission (1.0.1)

This update fixes the installation failure reported on the CRAN check
results page (r-devel-linux-x86_64-fedora-clang, r-devel-linux-x86_64-fedora-gcc,
r-release-macos-x86_64, r-oldrel-macos-x86_64, and the M1mac additional
issue). RcppEigen 0.5.x ships Eigen 5, which removed `Eigen::all`; the six
uses in src/neuron.cpp now use `Eigen::indexing::all`, which compiles under
both Eigen 5 and Eigen 3.4 (contributed by Dirk Eddelbuettel). The redundant
`#include <Rcpp.h>` before `#include <RcppEigen.h>` was also removed, and an
out-of-bounds row index in an internal helper was corrected.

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

* local macOS (aarch64-apple-darwin), R 4.5.2, checked against RcppEigen
  0.5.0.1-1 (Eigen 5.0.1); also compiled against RcppEigen 0.3.4.0.2
  (Eigen 3.4.0)

## Downstream dependencies

There are no reverse dependencies.
