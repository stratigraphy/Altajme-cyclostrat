# Altajme core (Gotland, Silurian): joint U-Pb and astrochronological age model, complete workflow ####
# Supplementary file 1 to Arts et al., "Age and astronomical pacing of the Silurian Ireviken and Mulde events in the
# Altajme core, Gotland" (version 12).
# XRF input: reprocessed Itrax data (full-spectrum fit, ppm calibrated on 31 standards, box-anchored depths; points with
# point_class ok or flagged_ok); hiatus (Upper Visby-Hogklint contact) at 271.7 m.
# Ash beds: the XRF and gamma-ray points within each ash bed and up to ASH_HALO (2.5 cm) on both sides are removed before
# all tracking, screening, weighting and spectral steps (section 3.0; bed list: ash_inventory.csv).
#
# The file reproduces the age model from the raw data:
#   step 1  tracking of the 405-kyr eccentricity cycle with WaverideR on the 0.5-cm records (8 proxies x 2 segments),
#           by hand and then with the automatic ridge follower; proxies kept when their floating duration lies within 25% of
#           the segment median and the mean relative ridge power is >= 0.40; one connected track per segment: each kept
#           proxy track completed along the guide (completed_series), smoothed with astrochron::noLow in log period, and
#           combined as a geometric mean; 1,000 realisations from Dirichlet proxy weights and the Morlet resolution
#           (no U-Pb date used; single regional hiatus at 271.7 m);
#   step 2  proxy screening (405-kyr peak, 325-485 kyr, >= 5% above the background);
#   step 3  joint Bayesian model with astroMCBchron(..., method = "gp") (Supplementary file 3): continuous-time Matern-3/2
#           Gaussian Process rate-correction model separated across the 271.7 m hiatus in physical time; outlier-mixture
#           likelihood for the dates (old-tail outlier component for inherited zircon, beta(1, 99) prior on the outlier
#           probability); sd of over-dispersed weighted means inflated by sqrt(MSWD); bed positions to the nearest cm
#           (+/- 0.005 m); hiatus 296 +/- 61 kyr (2 sd) at 271.7 m; exact rank-1 Cholesky true leave-one-out predictions;
#           smooth monotone Matheron posterior curves; tracer and decay-constant envelopes; post-posterior two-tier Hilbert
#           amplitude-modulation and 405-kyr stationarity importance weighting (amc_apply_orbital_weighting()), plus
#           uninformative-hiatus contraction and 2000-surrogate non-circularity controls (step_astro_weighting());
#   step 4  model ensemble (altajme_models.rds);
#   step 5  d13C rates of change, phase of the proxies relative to eccentricity, Fig. 3 and Fig. B.1 (and the same
#           figure for every tracked proxy), Table 1;
#   step 6  405-kyr checks of the final model.
# U-Pb: weighted means of Cramer et al. (2026, Table 1; 1 sd = 2 sd / 2) of all eight dated bentonites.
#
# Use: set ALTAJME_DIR (and, if the files sit elsewhere, the file paths) in section 0 and run the file from top to
# bottom, or step through section 3. Sections 1 and 2 only define functions. All outputs are written to WORK_DIR:
#   retrack_auto/, retrack_auto_1.rds, retrack_auto_2.rds   tracking
#   joint_v8/                                              joint model (posterior, leave-one-out, age-depth, reweighting)
#   v8/out/                                                models, tables, checks
#   v8/out/figures_ms/                                     figures (PDF and PNG)
# Runtime: several hours (300,000 iterations of the joint model plus eight leave-one-out chains and the rigid model of
# the reweighting). QUICK_TEST <- TRUE gives a fast run-through with small settings (results not for publication).
#
# Packages (CRAN): WaverideR, astrochron, multitaper, readxl, magick, scico; base R (parallel, stats, utils, graphics,
# grDevices). The analyses of Appendices C, F and G and the other figures are in Supplementary file 4.
# 0. Settings and packages ####
ALTAJME_DIR    <- "D:/Phd/documents/Altajme"
XRF_FILE       <- file.path(ALTAJME_DIR, "XRF data/XRF_processing/output/xrf_proxies_depth.csv")   # reprocessed ITRAX XRF (full-spectrum fit, ppm, depth_m; XRF_processing)
GR_DEPTH_SHIFT <- 0.32       # gamma-ray log depth -> core depth (core = log + 0.32 m; global shift of the XRF-gamma-ray tie, XRF_processing)
UPB_CORE_DEPTH  <- c(56.85, 62.83, 134.00, 194.28, 230.07, 268.30, 280.75, 313.13)
AMC_FILE <- file.path(ALTAJME_DIR, "WaverideR_astroMCBchron/R")                   # astroMCBchron() version 3 + upb_grain_loglik() (Supplementary file 3)
TRACK_SRC_DIR  <- file.path(ALTAJME_DIR, "XRF data/Results")                         # <proxy>_1/2_wt_track.csv (hand-made WaverideR tracks; folder hand_tracks of Supplementary file 5)
GR_FILE        <- file.path(ALTAJME_DIR, "Well_logs/well_logs_1.csv")                # borehole log run 1 (DEPTH, NGAM)
ASH_FILE       <- file.path(ALTAJME_DIR, "XRF data/XRF_processing/ash_inventory.csv") # ash beds: depth, top_m, base_m (core depth, m)
ASH_HALO       <- 0.025      # margin removed on both sides of each ash bed (m); 0.01 was run as a sensitivity test
D13C_CARB_FILE <- file.path(ALTAJME_DIR, "Altajme Core d13c only corr.csv")          # Meter, d13Ccarb (depth-corrected)
ISO_XLSX       <- file.path(ALTAJME_DIR, "carbon_isotopes_filtered.xlsx")            # d13Corg, d13Ccarb, D13C, d18O
WORK_DIR       <- file.path(ALTAJME_DIR, "Altajme_V12_run")
QUICK_TEST <- FALSE          # TRUE: tiny settings for a fast run-through (not for publication)
SET <- if (!QUICK_TEST) { list(N_TRACKS = 1000, N_ITER = 300000, N_ASTRO = 200, N_PHASE = 300) } else
    { list(N_TRACKS = 20, N_ITER = 3000, N_ASTRO = 5, N_PHASE = 5) }
pkgs <- c("WaverideR", "astrochron", "multitaper", "readxl", "magick", "scico")
.ok_pkgs <- logical(length(pkgs))
names(.ok_pkgs) <- pkgs
for (.i_pkg in seq_along(pkgs)) {
  .ok_pkgs[.i_pkg] <- requireNamespace(pkgs[.i_pkg], quietly = TRUE)
}
miss <- pkgs[!.ok_pkgs]
rm(.ok_pkgs, .i_pkg)
if (length(miss)) {
  install.packages(miss, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(WaverideR)
  library(multitaper)
  library(magick)
    })
# soft hyphens for pdf(): a word hyphen after a letter, digit, ")" or "~" is set as a hyphen, not as a minus sign
soft_hyphen <- function(v) {
  if (inherits(v, "NativeSymbolInfo")) {
    return(v)
  }
  if (is.character(v)) {
    return(gsub("(?<=[[:alnum:])~])-", "\u00ad", v, perl = TRUE))
  }
  if (is.list(v) || is.call(v) || is.expression(v)) {
    for (i in seq_along(v)) {
      if (!is.null(v[[i]]) && !is.symbol(v[[i]])) {
        v[[i]] <- soft_hyphen(v[[i]])
      }
    }
  }
  v
}
# 1. Function library ####
# Only the functions the V8 chain calls (dependency closure), copied verbatim.
# 1.1 modifiedBChron core, floating-time model and spectral filter (bchron_cyclostrat_combined.R, parts 1-3 = core_stripped.R) ####
# modifiedBChron + cyclostratigraphic extensions -- SINGLE-FILE combined
#
# Everything needed to run this project's Bayesian age-depth model with
# cyclostratigraphic integration, in ONE file, in the order it's meant to be
# read/run:
#
#   PART 1 -- modifiedBChron.R        the core age-depth model (ageModel(),
#                                      bchron_model(), plotting/extraction
#                                      helpers). Includes the mu0/psi0 warm-
#                                      start extension AND a fix for a
#                                      pre-existing MCMC bug (see below).
#   PART 2 -- floating_time_model.R   cyclostratigraphic floating-time
#                                      reparametrization (build_floating_time_axis(),
#                                      floating_time_ageModel())
#   PART 3 -- spectral_filter.R       peaks-only spectral rejection-sampling
#                                      QC filter with the batch-restart /
#                                      warm-start loop (spectral_filter_run_until_n()).
#                                      TWO peak-test flavours are implemented:
#                                        - check_orbital_peaks(): periodogram +
#                                          local-prominence test (no extra deps)
#                                        - check_orbital_peaks_wavelet(): average
#                                          wavelet power spectrum test, following
#                                          the WaverideR curve2time_unc_anchor()
#                                          acceptance logic you supplied. Requires
#                                          the WaverideR package.
#   PART 4 -- EXAMPLE                 a fully synthetic, runnable, self-
#                                      contained worked example exercising
#                                      all of the above together and producing
#                                      a comparison plot -- 4 panels if
#                                      WaverideR is installed, 3 if not (the
#                                      wavelet panel is skipped, not faked).
#
# This file is a straight concatenation of the three source files (each
# still separately maintained/delivered) plus the example script -- nothing
# about the logic changed in merging them, only the `source()` calls between
# them were removed since everything now lives in one script.
#
# A NEWLY-FIXED PRE-EXISTING BUG (PART 1): frozen dated horizons near a
# truncation boundary
#
# A date whose likelihood peaks very close to truncateUp/truncateDown (the
# overwhelmingly common case: a "present day" date at age 0 with the
# default truncateUp = 0) could get an INITIAL theta guess landing just
# outside that boundary, purely from ageGrid's finite resolution. Once
# that happened, the Metropolis-Hastings truncated-proposal correction
# ratio (.truncatedRatC()) computed from an already-invalid "old" value
# collapses to ~1e-6, so essentially every subsequent proposal for that
# date was rejected -- FOREVER. That date's fitted age got stuck at its
# (invalid) initial value for the entire chain, silently understating its
# posterior uncertainty, and -- if it was the very top or bottom date --
# showing up as the misleadingly unrelated warning "Unable to find
# suitable chronologies for top/bottom of section" firing on literally
# every MCMC iteration. Fixed by clipping the initial theta guesses into
# [truncateUp, truncateDown] before the chain starts, in both ageModel()
# and bchron_model(). Verified directly: on the 2-sparse-date synthetic
# example in PART 4 (dateB at age 0, truncateUp = 0 -- exactly the
# vulnerable case), this dropped warnings from 1000+ per run to 0, and
# fixed dateB's posterior from a single frozen value to properly mixing
# across 900+ unique values spanning its real uncertainty. A separate,
# unrelated, and genuinely benign "collapsing to unique 'x' values" note
# (an ordinary base-R approx() note about duplicate x-coordinates) can
# still appear occasionally -- that one is harmless.
#
# NOTES ON THE WAVELET-BASED PEAK TEST (PART 3, check_orbital_peaks_wavelet())
#
# This environment has no network access to install the real WaverideR
# package, so the wavelet code path was verified here only against a small
# local stand-in package exposing the same two function names/signatures
# (analyze_wavelet(), max_detect()) -- that confirms the calling
# conventions, argument shapes, and the restart-loop plumbing all work
# correctly, but it does NOT confirm the real WaverideR wavelet transform's
# actual noise/signal discrimination. Do what this project has done with
# every other peak test here: run a pure random walk through it and confirm
# it correctly rejects before trusting it on real data (see the caveats
# inside PART 3, right above check_orbital_peaks_wavelet()).
#
# HOW TO RUN
#
#   Rscript bchron_cyclostrat_combined.R
# or, inside an R session:
#   source("bchron_cyclostrat_combined.R")
#
# Runtime: the example section runs a handful of MCMC fits (a few thousand
# iterations each) and one or two small batch-restart loops; expect on the
# order of a few minutes total on a normal laptop (longer if WaverideR is
# installed and panel (D) runs too, since wavelet transforms are slower
# than periodograms).
#
# PART 1 of 4 -- modifiedBChron.R (core age-depth model)
#' =============================================================================
#' modifiedBChron -- consolidated, pure-R single-file version
#' =============================================================================
#'
#' HOW THIS FILE CAME TO BE
#'
#' The original "modifiedBChron" code was spread across ~13 separate .R/.r
#' files plus one compiled C file (BchronModified.c, built into
#' BchronModified.o / modifiedBChron.dll and loaded with useDynLib +
#' .C(..., PACKAGE = 'modifiedBChron')). That meant every change to the
#' Bayesian age-depth model required re-compiling the C code with
#' `R CMD SHLIB` before it would take effect, which made iterating slow and
#' error-prone (and meant the compiled binaries had to travel with the
#' source, out of sync with .gitignore rules for *.o/*.dll).
#'
#' This file merges everything into ONE plain-R script. The six C routines
#' that used to live in BchronModified.c (truncatedWalk, truncatedRat,
#' dtweediep1, predictInterp, predictExtrapUp, predictExtrapDown, plus their
#' internal helpers rtruncn, dtweedielogwsmallp, dtweedieseriessmallp and
#' linInterp) have been translated line-by-line into pure R functions,
#' prefixed with a leading dot (e.g. `.truncatedWalkC()`) so they read as
#' "internal engine" functions rather than user-facing ones.
#'
#' VALIDATION
#'
#' Every one of these translations was checked against the original compiled
#' C code (R CMD SHLIB BchronModified.c) before being included here:
#'   - truncatedWalk/truncatedRat: identical single-draw ratios, and matching
#'     mean/sd/range over 20,000 draws from the same seed.
#'   - dtweediep1: matches the C output to ~1e-7 across a grid of y/mu/phi
#'     values (the tiny residual is ordinary floating-point summation-order
#'     noise in the log-sum-exp trick, not a translation error).
#'   - predictInterp / predictExtrapUp / predictExtrapDown: because these
#'     call R's own random number generator (runif/rgamma/rpois/rexp) from
#'     both the C code and this R code, seeding both identically reproduces
#'     BIT-IDENTICAL output (0 difference over thousands of replicate draws)
#'     -- this is about as strong a confirmation of a faithful translation
#'     as is possible for stochastic code.
#'
#' Because the internal engines are now pure R, the local wrapper closures
#' inside ageModel() and bchron_model() that used to call `.C(...)` were
#' updated to call the pure-R engines instead -- their names, arguments, and
#' behaviour inside the MCMC loop are otherwise untouched, so the modelling
#' logic itself was not altered.
#'
#' WHAT YOU NO LONGER NEED
#'
#' BchronModified.c, BchronModified.o and modifiedBChron.dll (and the
#' `@useDynLib modifiedBChron` roxygen tags that pointed at them) are no
#' longer needed -- there is nothing left to compile. If this becomes an R
#' package again, you can delete src/BchronModified.c and drop the
#' useDynLib line from NAMESPACE.
#'
#' A NOTE ON DUPLICATION IN THE ORIGINAL CODE
#'
#' The uploaded files included two near-identical implementations of the
#' same Bayesian age-depth algorithm: `ageModel()` (older; txtProgressBar,
#' adapt = TRUE/FALSE switch) and `bchron_model()` (newer; uses the
#' `progress` package, tidyverse-style tibble outputs, always-adaptive
#' proposal SDs). Both are kept below, unmodified in behaviour, since it
#' wasn't clear which one you still rely on -- but they are genuinely
#' redundant and a good first candidate for you to consolidate down the
#' line.
#'
#' A NOTE ON A PRE-EXISTING BUG
#'
#' `input_HDI()` takes a parameter called `ageModel` but its body refers to
#' an object called `model`, which does not exist inside the function. That
#' bug was already present in the uploaded file (input_HDI.R) and has been
#' left exactly as-is here -- it is unrelated to the C-to-R conversion, but
#' flagged so you notice it before relying on this function. It probably
#' just needs every `model$...` reference renamed to `ageModel$...`.
#'
#' =============================================================================
# SECTION 0 -- internal engines
# (pure-R translations of what used to be BchronModified.c)
#' @keywords internal
#' @noRd
.rtruncn <- function(a, b) {
  # Rejection sampler for a standard normal truncated to [a, b], translated
  # from rtruncn() in BchronModified.c.
  A <- atan(a)
  B <- atan(b)
  maxA <- exp(-a^2 / 4) / cos(A)
  maxB <- exp(-b^2 / 4) / cos(B)
  maxR <- max(maxA, maxB)
  if (a < 1 && b > -1) {
    maxR <- exp(-0.25) * sqrt(2.0)
  }
  repeat {
    r2 <- runif(1, 0, 1)
    r <- sqrt(r2) * maxR
    th <- runif(1, A, B)
    u <- r * cos(th)
    x <- tan(th)
    if ((x^2) < (log(u) * -4)) {
      break
    }
  }
  return(x)
}
#' @keywords internal
#' @noRd
.truncatedWalkC <- function(old, sd, low, high) {
  # translated from truncatedWalk() in BchronModified.c
  lowlimold <- (low - old) / sd
  upplimold <- (high - old) / sd
  y <- .rtruncn(lowlimold, upplimold)
  old + sd * y
}
#' @keywords internal
#' @noRd
.truncatedRatC <- function(old, sd, low, high, newvalue) {
  # translated from truncatedRat() in BchronModified.c
  lowlimold <- (low - old) / sd
  upplimold <- (high - old) / sd
  lowlimnew <- (low - newvalue) / sd
  upplimnew <- (high - newvalue) / sd
  plowold <- pnorm(lowlimold, 0, 1)
  puppold <- pnorm(upplimold, 0, 1)
  plownew <- pnorm(lowlimnew, 0, 1)
  puppnew <- pnorm(upplimnew, 0, 1)
  (puppold - plowold) / (puppnew - plownew)
}
#' @keywords internal
#' @noRd
.dtweedielogwsmallp <- function(y, phi, power) {
  # translated from dtweedielogwsmallp() in BchronModified.c
  drop <- 37
  if (power < 1) {
    stop("Error - power<1!")
  }
  if (power > 2) {
    stop("Error - power>2!")
  }
  if (phi <= 0) {
    stop("Error - phi<=0!")
  }
  if (y <= 0) {
    stop("Error - y<=0!")
  }
  p <- power
  a <- (2 - p) / (1 - p)
  a1 <- 1 - a
  r <- -a * log(y) + a * log(p - 1) - a1 * log(phi) - log(2 - p)
  logz <- r
  jmax <- (y^(2 - p)) / (phi * (2 - p))
  j <- max(1, jmax)
  cc <- logz + a1 + a * log(-a)
  wmax <- a1 * jmax
  estlogw <- wmax
  while (estlogw > (wmax - drop)) {
    j <- j + 2
    estlogw <- j * (cc - a1 * log(j))
  }
  hij <- as.integer(ceiling(j))
  logz <- r
  jmax <- y^(2 - power) / (phi * (2 - power))
  j <- max(1, jmax)
  wmax <- a1 * jmax
  estlogw <- wmax
  while ((estlogw > (wmax - drop)) && (j >= 2)) {
    j <- max(1, j - 2)
    estlogw <- j * (cc - a1 * log(j))
  }
  lowj <- as.integer(max(1, floor(j)))
  newj <- lowj:hij
  g <- lgamma(newj + 1) + lgamma(-a * newj)
  A <- r * newj - g
  count <- length(newj) # == hij - lowj + 1
  # NB: the original C computes this "max" as fmax2(A[k], count) inside a
  # loop, i.e. it compares each log-weight against the *element count*
  # rather than finding the true max of A -- this is almost certainly an
  # upstream bug (a proper log-sum-exp shift should just be max(A)), but it
  # is preserved here exactly so behaviour matches the compiled version.
  m <- max(pmax(A, count))
  we <- exp(A - m)
  sumwe <- sum(we)
  log(sumwe) + m
}
#' @keywords internal
#' @noRd
.dtweedieseriessmallp <- function(power, y, mu, phi) {
  # translated from dtweedieseriessmallp() in BchronModified.c
  logw <- .dtweedielogwsmallp(y, phi, power)
  tau <- phi * (power - 1) * mu^(power - 1)
  lambda <- mu^(2 - power) / (phi * (2 - power))
  logf <- -y / tau - lambda - log(y) + logw
  exp(logf)
}
#' @keywords internal
#' @noRd
.dtweediep1C <- function(y, power, mu, phi) {
  # translated from dtweediep1() in BchronModified.c (scalar version; the
  # user-facing `dtweediep1` closures inside ageModel()/bchron_model() wrap
  # this with Vectorize(), exactly as the original .C()-based closures did)
  if (!is.finite(y) || !is.finite(mu) || !is.finite(phi) || y <= 0 || mu <= 0 || phi <= 0) {
    return(0)
  }
  eps <- 0.00000001
  lambda2 <- mu^(2 - power) / (phi * (2 - power)) - eps
  if (!is.finite(lambda2) || lambda2 <= 0) {
    return(0)
  }
  alpha <- (2 - power) / (power - 1)
  beta <- 1 / (phi * (power - 1) * mu^(power - 1))
  mu2 <- alpha * lambda2 / beta
  phi2 <- (alpha + 1) / ((lambda2 * alpha)^(1 / (alpha + 1)) * beta^(alpha / (alpha + 1)))
  if (!is.finite(phi2) || phi2 <= 0 || !is.finite(mu2) || mu2 <= 0) {
    return(0)
  }
  fTplus1 <- .dtweedieseriessmallp(power, y, mu, phi)
  fTplus3 <- .dtweedieseriessmallp(power, y, mu2, phi2)
  max(0, fTplus1 + (1 / eps) * (fTplus1 - fTplus3))
}
#' @keywords internal
#' @noRd
.predictInterpC <- function(alpha, lambda, beta, predictPositions,
    diffPositionj, currPositionsj, currPositionsjp1,
    thetaj, thetajp1) {
  # translated from predictInterp() in BchronModified.c
  Nd <- rpois(1, lambda * diffPositionj)
  if (Nd > 0) {
    depthEvents <- sort(runif(Nd, currPositionsj, currPositionsjp1))
  } else {
    depthEvents <- numeric(0)
  }
  timeEventsUnsc <- rgamma(Nd + 1, shape = alpha, rate = beta)
  timeEventsSum <- sum(timeEventsUnsc)
  timeEvents <- (thetajp1 - thetaj) * timeEventsUnsc / timeEventsSum
  timeEventsCumsum <- numeric(Nd + 1)
  timeEventsCumsum[1] <- 0
  if (Nd >= 1) {
    for (i in 2:(Nd + 1)) {
      timeEventsCumsum[i] <- timeEventsCumsum[i - 1] + timeEvents[i]
    }
  }
  allTimeEvents <- numeric(Nd + 2)
  allTimeEvents[1:(Nd + 1)] <- timeEventsCumsum + thetaj
  allTimeEvents[Nd + 2] <- thetajp1
  allDepthEvents <- numeric(Nd + 2)
  allDepthEvents[1] <- currPositionsj
  allDepthEvents[Nd + 2] <- currPositionsjp1
  if (Nd > 0) {
    allDepthEvents[2:(Nd + 1)] <- depthEvents
  }
  # NOTE (performance): the original C code (and an earlier draft of this
  # translation) evaluated .linInterp() once per predictPosition in an R
  # loop, which is fine in compiled C but is a serious bottleneck in pure R
  # when Nd is large (long segments between dates => large Nd => this
  # linear scan dominates runtime). approx() does the identical linear
  # interpolation (allDepthEvents/allTimeEvents are constructed monotonic
  # increasing here) via R's compiled internals, all predictPositions at
  # once -- same numeric result, dramatically faster. rule=2 (nearest
  # endpoint) is used defensively for the edge case where a query falls
  # just outside the constructed range; in normal use every predictPosition
  # passed in here is already guaranteed within [currPositionsj,
  # currPositionsjp1] by the caller.
  approx(allDepthEvents, allTimeEvents, xout = predictPositions, rule = 2)$y
}
#' @keywords internal
#' @noRd
.predictExtrapUpC <- function(alpha, lambda, beta, predictPositions,
    currPositions1, theta1, maxExtrap, extractDate) {
  # translated from predictExtrapUp() in BchronModified.c
  NpredictPositions <- length(predictPositions)
  bad <- TRUE
  count <- 0
  predvals <- numeric(NpredictPositions)
  while (bad) {
    # PERFORMANCE NOTE: the original C (and an earlier draft of this
    # translation) drew one rexp()/rgamma() pair per step in a maxExtrap-
    # length loop -- fine in compiled C, but R's per-call function overhead
    # makes that loop the dominant cost of the whole MCMC when this runs
    # every iteration (which it does whenever a predictPosition sits at or
    # beyond the outermost date, a common case). depthEvents/timeEvents are
    # just a running sum of i.i.d. increments, so drawing all maxExtrap-1
    # increments at once with cumsum() is statistically identical (same
    # distributions, same independence) and dramatically faster; it just
    # consumes the random stream in a different order than one-at-a-time
    # draws would; validated against the compiled C by distribution
    # (mean/sd/range over many replicate calls), not by matching individual
    # random draws.
    depthEvents <- c(currPositions1, currPositions1 + cumsum(rexp(maxExtrap - 1, rate = lambda)))
    timeEvents  <- c(theta1, theta1 - cumsum(rgamma(maxExtrap - 1, shape = alpha, rate = beta)))
    predvals <- approx(depthEvents, timeEvents, xout = predictPositions, rule = 2)$y
    count <- count + 1
    bad <- FALSE
    if (any(predvals < extractDate)) {
      bad <- TRUE
    }
    if (count == 50) {
      predvals[predvals < extractDate] <- extractDate
      bad <- FALSE
      warning("Unable to find suitable chronologies for top of section - truncated to upper truncation date")
    }
  }
  predvals
}
#' @keywords internal
#' @noRd
.predictExtrapDownC <- function(alpha, lambda, beta, predictPositions,
    currPositions1, theta1, maxExtrap, extractDate) {
  # translated from predictExtrapDown() in BchronModified.c
  NpredictPositions <- length(predictPositions)
  bad <- TRUE
  count <- 0
  predvals <- numeric(NpredictPositions)
  while (bad) {
    # see the performance note in .predictExtrapUpC() -- vectorized draws,
    # validated by distribution rather than matching individual draws
    depthEvents <- c(currPositions1, currPositions1 - cumsum(rexp(maxExtrap - 1, rate = lambda)))
    timeEvents  <- c(theta1, theta1 + cumsum(rgamma(maxExtrap - 1, shape = alpha, rate = beta)))
    predvals <- approx(depthEvents, timeEvents, xout = predictPositions, rule = 2)$y
    count <- count + 1
    bad <- FALSE
    if (any(predvals > extractDate)) {
      bad <- TRUE
    }
    if (count == 50) {
      predvals[predvals > extractDate] <- extractDate
      bad <- FALSE
      warning("Unable to find suitable chronologies for bottom of section - truncated to lower truncation date")
    }
  }
  predvals
}
# SECTION 3 -- ageModel.r
# (originally used .C('truncatedWalk'/'truncatedRat'/'dtweediep1'/
#  'predictInterp'/'predictExtrapUp'/'predictExtrapDown', PACKAGE =
#  'modifiedBChron'); those calls now go to the pure-R engines in SECTION 0)
#' Run a modified version of the Bchronology algorithm from the R package "Bchron" (Haslett and Parnell, 2008)
#'
#' @param ages Vector of ages
#' @param ageSds Vector of 1-sigma values for ages. Must be the same length and given in the same order as \code{ages}
#' @param positions Vector of stratigraphic positions for ages. Must be the same length and given in the same order as \code{ages}. Must be input as distance above base of section.
#' @param positionThicknesses Vector of stratigraphic uncertainties for each age. Specified as half thicknesses. Must be the same length and given in the same order as \code{ages}
#' @param ids Vector of sample names for each age. All samples with the same ids will be combined into a single age PDF. Must be the same length and given in the same order as \code{ages}
#' @param distTypes c('G','U') Vector of distribution types to model each age as. Choices are 'G' for Gaussian, and 'U' uniform. Must be the same length and given in the same order as \code{ages}
#' @param MC Number of MCMC iteration to run for. Defaults to 10000
#' @param burn Number of initial iterations to discard. Defaults to 2000
#' @param prob Desired confidence to return. Defaults to 95 percent HDI
#' @param adapt Should the proposal standard deviation for model parameters be determined using the adaptive proposal algorithm of Haario et al., 1998. Defaults to TRUE
#' @param mhSD Metropolis-Hastings proposal standard deviation for the age parameters. If adapt = TRUE it will be determined by the model run. Otherwise a vector of standard deviations must be specified with length = \code{unique(ids)}
#' @param psiSD Metropolis-Hastings proposal standard deviation for the Compound Poisson-Gamma scale parameter. If adapt = TRUE it will be determined by the model run.
#' @param muSD Metropolis-Hastings proposal standard deviation for the Compound Poisson-Gamma mean parameter. If adapt = TRUE it will be determined by the model run.
#' @param mu0 Optional warm-start centre for the initial Compound Poisson-Gamma mean parameter mu. If NULL (default), mu is initialised the original way, from the raw date/position spacing. If given, the chain instead starts at \code{abs(rnorm(1, mean = mu0, sd = muSD))} -- lets you restart the chain near a previously-known-good region of parameter space (e.g. in a rejection-sampling/restart scheme) instead of re-exploring from scratch every time. Does not change the Metropolis-Hastings acceptance ratio at all, only where the chain begins.
#' @param psi0 Optional warm-start centre for the initial Compound Poisson-Gamma scale parameter psi, analogous to \code{mu0}. If NULL (default), psi is initialised the original way (\code{abs(rnorm(1, 1, sd = psiSD))}).
#' @param thetas0 Optional warm-start vector of starting ages for the dated horizons (one per unique
#'   id, in the same order as \code{unique(ids)}). If NULL (default) each is initialised from its own
#'   likelihood peak, as before. This matters most in a batch-RESTART scheme: the adaptive proposal
#'   SDs start at their \code{mhSD} default of 0.001 and grow by only about a factor of 10 per
#'   200-iteration adaptation window, so they need roughly 1000 iterations to reach the right scale
#'   (measured on a 7500 +/- 15 date: mhSD goes 0.001 -> 0.012 at iter 200 -> 0.157 at iter 400 ->
#'   ~34 at iter 1000). A chain restarted COLD inside a short batch never gets there: its dated
#'   horizons stay pinned within a fraction of a kyr of their starting values, so the run silently
#'   reports near-ZERO age uncertainty at the dated horizons. Passing \code{thetas0} together with
#'   the previous run's adapted \code{mhSD}/\code{psiSD}/\code{muSD} lets a restarted chain resume
#'   properly mixed instead of paying that burn-in again. Values are still clipped into
#'   [truncateUp, truncateDown].
#' @param mu_fixed,psi_fixed Optionally HOLD the Compound Poisson-Gamma mean/scale parameters at a
#'   supplied value, skipping their Metropolis-Hastings updates entirely. NULL (default) estimates
#'   them as before.
#'
#'   WHY THIS EXISTS. mu and psi are estimated from the gaps BETWEEN dated horizons, so n dates give
#'   only n-1 numbers to estimate both. With a handful of dates psi is effectively UNIDENTIFIED: on a
#'   3-date section its posterior spanned a factor of 489 (95% range 28.9 to 14100). That matters
#'   enormously, because psi controls the Poisson event rate of the age-depth bridge,
#'   lambda = mu^(2-p)/(psi*(2-p)). At the posterior median psi of ~3450 that works out at about ONE
#'   event across a whole 3750-kyr interval -- the age path between two dates is then essentially a
#'   single random gamma jump, and the interior uncertainty balloons to several hundred kyr regardless
#'   of how precise the dates are. Left "free", psi is not being estimated so much as allowed to
#'   wander somewhere unhelpful.
#'
#'   WHAT PINNING IT BUYS (measured, floating-time model, 3 dates at +/-30 kyr, 3 replicates each):
#'     psi free  : interior SD 458 kyr, RMSE of the median vs the true curve 15.8 kyr
#'     psi = 100 : interior SD 245 kyr, RMSE 20.3 kyr
#'     psi = 10  : interior SD  82 kyr, RMSE 15.4 kyr
#'     psi = 1   : interior SD  35 kyr, RMSE 15.4 kyr
#'   So a 13-fold tightening with NO loss of accuracy -- the free-psi width was not information, it
#'   was an unidentified nuisance parameter wandering.
#'
#'   THE PRICE, AND IT IS REAL. psi encodes how much you trust the timescale you are fitting against.
#'   Pinning it small asserts that the cyclostratigraphic axis is right. Repeating the test with a
#'   deliberately WRONG axis (cycle misidentified as 25 kyr instead of 21, plus a spurious trend):
#'     psi free    : interior SD 451 kyr, RMSE 94 kyr, 95% coverage 1.00
#'     psi = 1     : interior SD  35 kyr, RMSE 94 kyr, 95% coverage 0.49
#'   Both are equally WRONG, but the wide free-psi band still contained the truth while the pinned one
#'   did not -- at half of all depths the true age fell outside the model's own 95% interval. The
#'   sprawling free-psi uncertainty was acting as an accidental safety net.
#'
#'   SO: pin psi only alongside the independent astronomical controls in spectral_filter.R (the
#'   spectral peak test and the cycle-count test). Those are what establish that the axis is right,
#'   and once psi is pinned they are no longer a refinement -- they are the thing standing between you
#'   and a confidently wrong answer. Report a sensitivity range over psi rather than a single value.
#' @param predictPositions Vector of stratigraphic positions to evaluate the model at. Defaults to 500 evenly spaced points from the bottom to top of the section
#' @param truncateUp Truncation age for extrapolating above the top of the section. Defaults to 0.
#'   IMPORTANT: this is a HARD lower bound on the age of the TOPMOST DATED HORIZON as well, not
#'   just on extrapolated points above it -- it is used directly as the `low` limit of that
#'   horizon's Metropolis-Hastings proposal. So if your top date's own likelihood sits close to
#'   this bound (the common case being a "present day" date of 0 +/- sd with the default
#'   truncateUp = 0), roughly the lower half of that date's likelihood is excluded by the bound,
#'   and its posterior comes out correspondingly narrower and skewed. For a date of 0 +/- 15 with
#'   truncateUp = 0 the posterior is a half-normal: sd ~9.0 instead of 15, and a 95% width of
#'   ~33 kyr instead of ~59 kyr -- verified against both the model output and the closed-form
#'   half-normal. That is the model correctly doing what you told it, NOT uncertainty being lost;
#'   the age-depth model's uncertainty at a dated horizon equals that date's POSTERIOR, which for
#'   any date far from a bound comes back essentially equal to the input (e.g. 7500 +/- 15 at the
#'   base returns a 95% width of ~58.6 kyr against the input's 58.8 kyr). If you did not intend the
#'   bound to bite, set truncateUp below the youngest age you want to permit (e.g. -1000) and the
#'   full date uncertainty is recovered. The same reasoning applies to \code{truncateDown} and the
#'   bottommost date.
#' @param truncateDown Truncation age for extrapolation below the bottom of the section. Defaults to 1e10 (a really big number). See the note on \code{truncateUp}: this is likewise a hard upper bound on the bottommost dated horizon's age, not only on extrapolated points.
#' @param extrapUp Number of extrapolations to perform above the top of the section. defaults to 100
#' @param extrapDown Number of extrapolations to perform below the bottom of the section. defaults to 100
#' @return HDI = specified probability highest density interval for the model run
#' @return model = Raw model predictions for each MCMC iteration
#' @return thetas = The posterior values for each dated horizon from each MCMC run. burn is not removed.
#' @return predictPositions = Stratigraphic positions where the model was evaluated. Same as \code{predictPositions}
#' @return mu, psi = The posterior values for the Compound Poisson-Gamma mean and scale parameters. burn is not removed.
#' @return ageGrid = Grid that age PDFs were evaluated over. Useful for plotting
#' @return likelihoods = Age PDFs for each set of dated samples. Useful for plotting
#' @return nAges = Number of ages that were combined into each sample. Useful for plotting
#' @return masterPositions = Stratigraphic positions for each set of combined ages. Useful for plotting
#' @return ids = Vector of unique sample names. Useful for plotting
#'
#' @export
ageModel <- function(ages,
    ageSds,
    positions,
    positionThicknesses = rep(0, length(positions)),
    ids,
    distTypes = rep('G',length(ages)),
    MC = 10000,
    burn = 2000,
    probability = 0.95,
    adapt = TRUE,
    mhSD = rep(0.001,length(unique(ids))),
    psiSD = 0.001,
    muSD = 0.001,
    mu0 = NULL,
    psi0 = NULL,
    thetas0 = NULL,
    mu_fixed = NULL,
    psi_fixed = NULL,
    predictPositions = seq(min(positions),max(positions),length = 500),
    truncateUp = 0,
    extrapUp = 100,
    truncateDown = 1e10,
    extrapDown = 100){
  #
  # truncated random walk (was compiled C in BchronModified.c; now pure R --
  # see .truncatedWalkC()/.truncatedRatC() in SECTION 0)
  truncatedWalk = function(old,sd,low,high) {
    if(isTRUE(all.equal(low, high, tolerance = 1e-10))) {
      return(list(new=low,rat=1))
    }
    new <- .truncatedWalkC(old, sd, low, high)
    rat <- .truncatedRatC(old, sd, low, high, new)
    #if(is.nan(rat)) rat=1 # Useful for when proposed value and new value are identical
    return(list(new=new,rat=rat))
  }
  #
  # tweedie density (was compiled C; now pure R -- see .dtweediep1C())
  dtweediep1 = Vectorize(function(y,p,mu,phi) {
    .dtweediep1C(y = y, power = p, mu = mu, phi = phi)
      })
  #
  # prediction and interpolation (was compiled C; now pure R -- see
  # .predictInterpC()/.predictExtrapUpC()/.predictExtrapDownC())
  predictInterp = function(alpha,
      lambda,
      beta,
      predictPositions,
      diffPositionj,
      currPositionsj,
      currPositionsjp1,
      thetaj,
      thetajp1) {
    .predictInterpC(alpha = alpha, lambda = lambda, beta = beta,
        predictPositions = predictPositions,
        diffPositionj = diffPositionj,
        currPositionsj = currPositionsj,
        currPositionsjp1 = currPositionsjp1,
        thetaj = thetaj, thetajp1 = thetajp1)
  }
  predictExtrapUp = function(alpha,
      lambda,
      beta,
      predictPositions,
      currPositions1,
      theta1,
      maxExtrap,
      extractDate) {
    .predictExtrapUpC(alpha = alpha, lambda = lambda, beta = beta,
        predictPositions = predictPositions,
        currPositions1 = currPositions1, theta1 = theta1,
        maxExtrap = maxExtrap, extractDate = extractDate)
  }
  predictExtrapDown = function(alpha,
      lambda,
      beta,
      predictPositions,
      currPositions1,
      theta1,
      maxExtrap,
      extractDate) {
    .predictExtrapDownC(alpha = alpha, lambda = lambda, beta = beta,
        predictPositions = predictPositions,
        currPositions1 = currPositions1, theta1 = theta1,
        maxExtrap = maxExtrap, extractDate = extractDate)
  }
  #
  # function for creating a summed PDF of ages
  compoundProb <- function(ages, sigs, distType, x){
    interval <- matrix(0,nrow = length(x), ncol=length(ages))
    for (i in 1:length(ages)) {
      if(distType[i] == 'G') {
        interval[,i] <- dnorm(x,ages[i],sigs[i])/length(ages)*mean(diff(x))
      } else if(distType[i] == 'U') {
        interval[,i] <- dunif(x,ages[i]-sigs[i],ages[i]+sigs[i])/length(ages)*mean(diff(x))
      }
    }
    G <- numeric(nrow(interval))
    for (.r in seq_len(nrow(interval))) {
      G[.r] <- sum(interval[.r, ])
    }
    return(G)
  }
  #
  # INPUT VALIDATION: every per-date vector must describe the SAME set of dates.
  # Without this check R silently RECYCLES a short vector, and the failure is
  # both invisible and badly misleading. The classic case is passing 3 dates but
  # only 2 ids: `ids = c("dateA","dateB")` recycles to c("dateA","dateB","dateA"),
  # so date 3 is silently MERGED into date 1 -- the model then sees 2 horizons
  # instead of 3, gives horizon 1 a bimodal likelihood spanning both merged ages,
  # and treats the merged date's position as the top of the section, so everything
  # above it becomes wild extrapolation. Nothing errors; you just get a nonsense
  # age-depth model. Fail loudly instead.
  .dateLens <- c(ages = length(ages), ageSds = length(ageSds),
      positions = length(positions), ids = length(ids),
      distTypes = length(distTypes),
      positionThicknesses = length(positionThicknesses))
  if (length(unique(.dateLens)) != 1L) {
    stop("ages, ageSds, positions, ids, distTypes and positionThicknesses must all have ",
        "one entry per date, but their lengths are: ",
        paste(sprintf("%s=%d", names(.dateLens), .dateLens), collapse = ", "),
        ".\n  (R would otherwise silently recycle the short one -- e.g. 3 ages with ",
        "2 ids merges the 3rd date into the 1st. Give every date its own id.)")
  }
  #
  o = order(positions)
  if(any(positions[o]!=positions)) {
    warning("positions not given in order - re-ordering")
    ages <- ages[o]
    ageSds <- ageSds[o]
    positions <- positions[o]
    distTypes <- distTypes[o]
    positionThicknesses <- positionThicknesses[o]
    ids = ids[o]
  }
  #
  # sort the data
  nSamples <- length(unique(ids)) # get the number of unique date layers
  masterPositions <- vector()
  nNames <- unique(ids) # get a list of each unique sample name
  for(i in 1:nSamples) {
    masterPositions[i] <- positions[ids == nNames[i]][1]
  }
  #
  nThicknesses <- vector(length = nSamples)
  for(i in 1:nSamples){
    nThicknesses[i] <- unique(positionThicknesses[positions == masterPositions[i]])
  }
  #
  # count the number of ages at each unique stratigraphic position
  # this is used for scaling the plots later
  nAges <- rep(NA,length(nSamples))
  for(i in 1:nSamples){
    nAges[i] <- length(ids[ids == nNames[i]])
  }
  #
  # generate the summed probability distributions at each unique depth position
  prob <-matrix(0,nrow=100000,ncol=nSamples) # create an empty matrix to store the probabilities
  ageGrid <- seq(min(ages-ageSds*10),max(ages+ageSds*10),length.out=100000) # Grid of ages to evaluate over
  for(j in 1:nSamples){
    prob[, j] <- compoundProb(ages[ids == nNames[j]],
        ageSds[ids == nNames[j]],
        distType = distTypes[ids == nNames[j]],
        x = ageGrid)
  }
  rm(j)
  #
  # prealocate some storage
  thetaStore <- matrix(NA,nrow=MC,ncol=nSamples)
  muStore <- vector(length=MC)
  psiStore <- muStore
  modelStore <- matrix(NA,ncol=MC,nrow=length(predictPositions))
  positionStore <- matrix(NA,nrow=MC,ncol=nSamples)
  predictStore <-  matrix(NA,ncol=MC,nrow=length(predictPositions))
  psiSDStore <- psiStore
  muSDStore <- psiStore
  mhSDStore <- thetaStore
  #
  # get some starting guesses for MH sampling and make sure they conform to superposition
  thetas <- vector(length = nSamples) # create a vector to store current thetas
  for(i in 1:nSamples){
    thetas[i] <- ageGrid[which.max(prob[, i])] + rnorm(1, 0, 0.00001)
  }
  # optional warm start: resume from a configuration a previous run reached,
  # instead of starting cold at the likelihood peak (see the thetas0 docs --
  # this is what stops a short restarted batch from reporting near-zero age
  # uncertainty at the dated horizons)
  if (!is.null(thetas0)) {
    if (length(thetas0) != nSamples) {
      stop("thetas0 must have one value per unique id (expected length ", nSamples,
          ", got ", length(thetas0), ")")
    }
    thetas <- as.numeric(thetas0)
  }
  # PRE-EXISTING BUG FIX: clip the initial guesses into the model's own
  # hard truncation bounds [truncateUp, truncateDown]. Without this, a
  # date whose likelihood peaks very close to a truncation boundary (e.g.
  # a "present day" date at age 0 with truncateUp = 0, the default) can
  # get an initial guess that lands JUST OUTSIDE that boundary -- not from
  # the tiny rnorm(1,0,0.00001) jitter, but from ageGrid's own finite
  # resolution (ageGrid has 100000 points across the full likelihood
  # range, so its nearest point to the true peak can be a small but
  # nonzero distance away, in either direction). Once that happens, this
  # parameter is caught in a genuine trap: .truncatedRatC()'s asymmetric-
  # proposal Hastings correction is computed from how much of a truncated
  # normal's mass sits inside [low, high] around the OLD value, and if
  # the old value already lies outside [low, high], that window's mass is
  # computed as if it were deep in an excluded tail -- a correction
  # factor on the order of 1e-6, verified directly:
  #   .truncatedRatC(old = -0.0045, sd = 0.001, low = 0, high = 1e10, newvalue = 0.0002)
  #   # ~5.9e-06 -- log() of that alone makes essentially every proposal
  #   # reject, regardless of what the priors/likelihood say
  # The parameter then NEVER updates again for the rest of the chain (its
  # "old" value stays invalid forever, so the same near-zero correction
  # recurs every iteration) -- silently understating that date's
  # posterior uncertainty, and, if it's the very top or bottom date,
  # showing up as the unrelated-looking warning "Unable to find suitable
  # chronologies for top/bottom of section" firing on every single MCMC
  # iteration (that date's fitted age sits fractionally beyond the
  # extrapolation truncation floor/ceiling forever). Clipping the initial
  # guess here guarantees every theta starts inside its own valid range,
  # so this trap can never be entered in the first place.
  thetas <- pmin(pmax(thetas, truncateUp), truncateDown)
  #
  # calculate some initial parameters
  # based on Haslett and Parnell (2008)
  currPositions <- masterPositions
  # if mu0/psi0 are supplied (warm start), centre the initial draw there
  # instead of the original blind guess -- everything downstream (the
  # M-H acceptance ratios for mu, psi, and every theta) is completely
  # unchanged; this only moves where the chain begins.
  mu <- if (is.null(mu0)) { abs(rnorm(1,mean=mean(diff(thetas))/mean(diff(currPositions)),sd=muSD)) } else { abs(rnorm(1, mean = mu0, sd = muSD)) }
  psi <- if (is.null(psi0)) { abs(rnorm(1,1,sd=psiSD)) } else { abs(rnorm(1, mean = psi0, sd = psiSD)) }
  # mu_fixed / psi_fixed: hold the parameter at a supplied value and skip its
  # Metropolis-Hastings update entirely (see their @param notes). Everything
  # else -- the thetas, the bridge, the acceptance ratios -- is untouched.
  if (!is.null(mu_fixed))  {
    mu  <- mu_fixed
  }
  if (!is.null(psi_fixed)) {
    psi <- psi_fixed
  }
  p = 1.2
  alpha <- (2-p) / (p-1) # Haslett and Parnell (2008)
  #
  # PRE-EXISTING BUG FIX: safety floors for the adaptive proposal SDs
  # (psiSD/muSD/mhSD). If an adaptive SD is ever computed from a window
  # with EXACTLY zero observed variance, the "get rid of zeroes" fallback
  # a few lines below (in the `if(adapt==T)` block) re-estimates it from
  # that parameter's whole-chain sd so far -- but if the ENTIRE chain to
  # that point has itself been perfectly constant (e.g. a dated horizon
  # sitting right at a truncateUp/truncateDown boundary can get unlucky
  # and never accept a single proposal in the first h=200-iteration
  # adaptation window), that whole-chain sd is ALSO exactly zero, and
  # mhSD[q] silently becomes 0. With sd=0, truncatedWalk() always returns
  # the current value unchanged, so that parameter is now PERMANENTLY
  # FROZEN for the rest of the run (once its own step size is exactly 0,
  # it can never recover). This was invisible in every run so far except
  # as an unrelated-looking warning ("Unable to find suitable
  # chronologies for top/bottom of section", firing on every single
  # iteration) -- the actual symptom is a dated horizon's theta showing
  # ZERO unique values across the whole chain (check with
  # length(unique(model$thetas[, i]))), which silently understates that
  # date's posterior uncertainty. Flooring every adaptive SD at a small,
  # scale-aware fraction of its OWN starting value guarantees it can
  # never go perfectly to zero, restoring ergodicity without changing the
  # adaptive algorithm's behaviour in any normal (non-degenerate) run.
  mhSD_floor <- pmax(mhSD, 1e-10) * 1e-3
  psiSD_floor <- max(psiSD, 1e-10) * 1e-3
  muSD_floor <- max(muSD, 1e-10) * 1e-3
  pb <- utils::txtProgressBar(min = 1,
      max = MC,
      style = 3,
      width=40,
      char = '<>') # create a progress bar
  for(n in 1:MC){
    utils::setTxtProgressBar(pb, n) # set the progress bar
    #
    # calculate some secondary model parameters
    # based on Haslett and Parnell (2008)
    lambda <- (mu ^ (2 - p)) / (psi * (2 - p))
    beta <- 1 / (psi * (p - 1) * mu ^ (p - 1))
    #
    # choose some random positions from a uniform distribution for each dated horizon.
    currPositions <- runif(nSamples,
        masterPositions - nThicknesses,
        masterPositions + nThicknesses)
    do <- order(currPositions)
    diffPositions <- diff(currPositions[do])
    thetas[do] <- sort(thetas, decreasing = T)
    positionStore[n, ] <- currPositions
    #
    # Interpolate between the current thetas
    for(j in 1:(nSamples - 1)){
      inRange <- predictPositions >= currPositions[do[j]] & predictPositions <= currPositions[do[j+1]]
      predval <- predictInterp(alpha = alpha,
          lambda = lambda,
          beta = beta,
          predictPositions = predictPositions[inRange],
          diffPositionj = diffPositions[j],
          currPositionsj = currPositions[do[j]],
          currPositionsjp1 = currPositions[do[j+1]],
          thetaj = thetas[do[j]],
          thetajp1 = thetas[do[j+1]])
      modelStore[inRange,n] <- predval
    }
    #
    # Extrapolate up
    if(any(predictPositions >= currPositions[do[nSamples]])){
      inRange <- predictPositions >= currPositions[do[nSamples]]
      predval <- predictExtrapUp(alpha = alpha,
          lambda = lambda,
          beta = beta,
          predictPositions = predictPositions[inRange],
          theta1 = thetas[do[nSamples]],
          currPositions1 = currPositions[do[nSamples]],
          maxExtrap = extrapUp,
          extractDate = truncateUp)
      modelStore[inRange,n] <- predval
    }
    # extrapolate down
    if(any(predictPositions <= currPositions[do[1]])){
      inRange <- predictPositions <= currPositions[do[1]]
      predval <- predictExtrapDown(alpha = alpha,
          lambda = lambda,
          beta = beta,
          predictPositions = predictPositions[inRange],
          theta1 = thetas[do[1]],
          currPositions1 = currPositions[do[1]],
          maxExtrap = extrapDown,
          extractDate = truncateDown)
      modelStore[inRange,n] <- predval
    }
    #
    # Update thetas
    for(i in 1:nSamples){
      thetaCurrent <- thetas[do[i]]
      # choose a new theta from a truncated normal where truncation are the surrounding thetas
      thetaProposed <- truncatedWalk(old = thetaCurrent,
          sd = mhSD[do[i]],
          low = ifelse(i == nSamples,
          truncateUp,
          thetas[do[i+1]]-1e-10), # if we're at the top truncate at a really small number
          high = ifelse(i == 1, 1e10, thetas[do[i-1]] + 1e-10)) # if we're at the bottom, truncate at a really big number
      pProposed <- log(prob[, do[i]][which.min(abs(ageGrid - thetaProposed$new))])
      pProposed <-  max(pProposed, -1000000, na.rm = T) # just in case things get really small
      pCurrent <- log(prob[, do[i]][which.min(abs(ageGrid - thetaCurrent))])
      pCurrent <-  max(pCurrent, -1000000, na.rm = T) # just in case things get really small
      priorProposed <-  ifelse(i == 1,
          0,
          log(dtweediep1(thetas[do[i - 1]] - thetaProposed$new,
          p = p,
          mu = mu * (diffPositions[i - 1]),
          phi = psi * (diffPositions[i - 1]) ^ (p - 1)))) +
          ifelse(i == nSamples,
          0,
          log(dtweediep1(thetaProposed$new - thetas[do[i + 1]],
          p = p,
          mu = mu*(diffPositions[i]),
          phi = psi*(diffPositions[i]) ^ (p - 1))))
      priorCurrent <-  ifelse(i == 1,0,
          log(dtweediep1(thetas[do[i - 1]] - thetaCurrent,
          p = p,
          mu = mu * (diffPositions[i - 1]),
          phi = psi * (diffPositions[i - 1])^(p - 1)))) +
          ifelse(i == nSamples,
          0,
          log(dtweediep1(thetaCurrent - thetas[do[i + 1]],
          p = p,
          mu = mu*(diffPositions[i]),
          phi = psi*(diffPositions[i]) ^ (p - 1))))
      # clean up the probabilities if they get really really small
      priorCurrent <- max(priorCurrent, -1000000, na.rm = T)
      priorProposed <- max(priorProposed, -1000000, na.rm = T)
      # calculate the joint probability
      logRtheta <- priorProposed - priorCurrent + pProposed - pCurrent + log(thetaProposed$rat)
      # keep the probability to go to -Inf
      logRtheta <- max(logRtheta, -1000000, na.rm = T)
      if(runif(1, 0, 1) < min(1, exp(logRtheta))) {
        thetas[do[i]] <- thetaProposed$new
      }
    }
    thetaStore[n, ] <- thetas
    #
    # Update mu
    muCurrent <- mu
    muProposed <- truncatedWalk(old = mu,
        sd = muSD,
        low = 1e-10,
        high = 1e10)
    priorMu <- sum(log(dtweediep1(abs(diff(thetas[do])),
        p = p,
        mu = muProposed$new * diffPositions,
        phi = psi / diffPositions^(p-1)))) -
        sum(log(dtweediep1(abs(diff(thetas[do])),
        p = p,
        mu = mu * diffPositions,
        phi = psi / diffPositions^(p - 1)))) + log(muProposed$rat)
    mu <- if (is.null(mu_fixed)) {
      ifelse(runif(1, 0, 1) < min(1, exp(priorMu)), muProposed$new, muCurrent)
    } else { mu_fixed }
    muStore[n] <- mu
    #
    # Update psi
    psiCurrent <- psi
    psiProposed <- truncatedWalk(old = psi,
        sd = psiSD,
        low = 1e-10,
        high = 1e10)
    priorPsi <- sum(log(dtweediep1(abs(diff(thetas[do])),
        p = p,
        mu = mu * diffPositions,
        phi = psiProposed$new / diffPositions ^ (p - 1)))) -
        sum(log(dtweediep1(abs(diff(thetas[do])),
        p = p,
        mu = mu * diffPositions,
        phi = psi / (diffPositions ^ (p - 1))))) + log(psiProposed$rat)
    psi <- if (is.null(psi_fixed)) {
      ifelse(runif(1, 0, 1) < min(1, exp(priorPsi)), psiProposed$new, psiCurrent)
    } else { psi_fixed }
    psiStore[n] <- psi
    #
    # Update SDs
    if(adapt == T){
      h = 200
      if(n%%h == 0){
        cd <- 2.4 / sqrt(1) # Gelman et al. (1996)
        psiK <- psiStore[(n - h + 1): n] - mean(psiStore[(n - h + 1): n])
        psiRt <- var(psiK) # calculate the variance
        psiSD <- sqrt((cd ^ 2) * psiRt) # calculate the standard deviation
        psiSD <- ifelse(is.na(psiSD),cd * sd(psiStore, na.rm = T), psiSD) # get rid of NAs
        psiSD <- ifelse(psiSD == 0,cd * sd(psiStore, na.rm = T), psiSD) # get rid of zeroes
        psiSD <- max(psiSD, psiSD_floor, na.rm = TRUE) # safety floor -- see note above the main loop
        muK <-  muStore[(n - h + 1): n] - mean(muStore[(n - h + 1): n]) # calculate K
        muRt <- var(muK) # calculate the variance
        muSD <- sqrt(cd ^ 2 * muRt)
        muSD <- ifelse(is.na(muSD), cd * sd(muStore, na.rm = T), muSD)
        muSD <- ifelse(muSD == 0, cd * sd(muStore, na.rm = T), muSD)
        muSD <- max(muSD, muSD_floor, na.rm = TRUE) # safety floor
        for(q in 1:nSamples){ # proposal SD adjustment for thetas
          thetaK <- thetaStore[(n - h + 1): n, q] - mean(thetaStore[( n - h + 1): n, q])
          thetaRt <- var(thetaK)
          mhSD[q] <- ifelse(is.na(sqrt(cd ^ 2 * thetaRt)),
              cd * sd(thetaStore[, q], na.rm = T),
              sqrt(cd ^ 2 * thetaRt))
          mhSD[q] <- max(mhSD[q], mhSD_floor[q], na.rm = TRUE) # safety floor -- see note above the main loop
        }
      }
      # Store the results
      psiSDStore[n]  <- psiSD
      muSDStore[n]   <- muSD
      mhSDStore[n, ] <- mhSD
    }
  }
  #
  # check to see if posterior and likelihood distributions overlap at the specified confidence
  # if they don't flag them for the user to review
  isOutlier <- function(probability){
    outlier <- vector(length = ncol(thetaStore))
    for(i in 1:ncol(thetaStore)){
      f <- approxfun(x = cumsum(prob[, i]),
          y = ageGrid)
      likelihood <- f(c((1 - probability) / 2, 0.5, (1 + probability) / 2))
      posterior <- as.numeric(quantile(thetaStore[burn:MC, i],
          prob = c((1 - probability) / 2, 0.5, (1 + probability) / 2)))
      outlier[i] <- !(any(posterior > likelihood[1]) & any(posterior < likelihood[3]))
    }
    return(outlier)
  }
  outliers <- isOutlier(probability = probability)
  #
  # print a warning if any of the input ages do not overlap the model posterior at the specified probability
  if(any(outliers)){
    for(i in 1:length(ids[outliers])){
      warning(paste('sample', ids[outliers][i],'posterior distribution', probability*100,'% HDI', 'does not overlap the input likelihood. Consider screening for outliers.'))
    }
  }
  #
  # HDI and SD are two different summaries of the SAME post-burn-in ensemble.
  # The HDI bounds are QUANTILES, estimated from the tails, so they move
  # around a lot between runs at modest ensemble sizes -- an outlying curve
  # can shift the 2.5%/97.5% points directly. The SD is a moment, computed
  # from every curve at once, so it is markedly steadier (measured: see
  # ensemble_stability() below, which quantifies exactly how much steadier
  # and how many curves you need for a target precision). Both are reported
  # so you can quote the HDI and MONITOR with the SD.
  .post <- modelStore[, burn:MC, drop = FALSE]
  .probs <- c((1 - probability) / 2, 0.5 , (1 + probability) / 2)
  .hdi <- matrix(NA_real_, length(.probs), nrow(.post))
  .qnames <- NULL
  for (.r in seq_len(nrow(.post))) {
    .q <- quantile(.post[.r, ], .probs)
    .hdi[, .r] <- .q
    if (.r == 1) {
      .qnames <- names(.q)
    }
  }
  dimnames(.hdi) <- list(.qnames, rownames(.post))
  .sdr <- numeric(nrow(.post))
  for (.r in seq_len(nrow(.post))) {
    .sdr[.r] <- sd(.post[.r, ], na.rm = TRUE)
  }
  names(.sdr) <- rownames(.post)
  output <- list(HDI = .hdi,
      sd = .sdr,
      mean = rowMeans(.post, na.rm = TRUE),
      model = modelStore,
      thetas = thetaStore,
      positionStore = positionStore,
      psi = psiStore,
      mu = muStore,
      predictPositions = predictPositions,
      ageGrid = ageGrid,
      likelihoods = prob,
      nAges = nAges,
      masterPositions = masterPositions,
      ids = nNames,
      psiSDStore = psiSDStore,
      muSDStore = muSDStore,
      mhSDStore = mhSDStore,
      burn = burn,
      MC = MC,
      outliers = outliers,
      probability = probability,
      positionThicknesses = positionThicknesses)
  class(output) <- "mod_bchron_model_run"
  return(output)
}
# PART 3 of 4 -- spectral_filter.R (spectral peak QC + cycle-count control)
# Spectral rejection-filtering of a modifiedBChron age-model ensemble
#
# THE IDEA
#
# ageModel()/bchron_model() don't return one age-depth curve -- they return
# a whole ensemble of them: model$model is a (predictPositions x MC) matrix
# where EVERY COLUMN is one complete, internally-consistent candidate
# age-depth timeline drawn by the MCMC. Right now every post-burn-in column
# is treated as an equally valid posterior draw, using only the radiometric
# dates as evidence.
#
# But there's a second, independent source of evidence: if a proxy record
# genuinely contains orbital forcing, then a candidate timeline that gets
# the accumulation-rate history right will convert that proxy into a time
# series with visible power at the Milankovitch periods; a candidate that
# gets it wrong will stretch/compress/smear that cyclicity until the peaks
# aren't there anymore. That's a rejection-sampling scheme: keep a
# candidate draw iff its implied tuned proxy shows spectral peaks at the
# periods you expect.
#
# For each MCMC iteration n:
#   1. depth_curve_to_time_domain() -- use model$model[, n] (that draw's
#      age at each model$predictPositions) to convert the depth-domain
#      proxy record into an evenly-spaced time series.
#   2. proxy_spectrum() -- a lightly-smoothed periodogram of that series
#      (smoothing only so "peak" means something more than one noisy
#      frequency bin -- this is NOT a significance/red-noise test).
#   3. check_orbital_peaks() -- is there a local maximum of the spectrum
#      within the window around each target period?
#   4. keep the draw if enough of the target cycles show a peak.
#
# BECAUSE REJECTING DRAWS SHRINKS THE ENSEMBLE, this doesn't run ageModel()
# once and filter what comes out -- spectral_filter_run_until_n() keeps
# running fresh batches of ageModel() (a "restart" each time, since
# ageModel() reinitializes its own thetas/mu/psi at the start of every
# call) and accumulating passing draws until a target ensemble size is
# reached. The final pooled ensemble is repackaged into an object with
# exactly the fields ageModel()/bchron_model() already produce, so
# modelPlot(), ageExtract() and agePredict() all work on it unchanged.
#
# WARM-STARTED RESTARTS (not blind restarts)
#
# A first, simpler version of this restarted every batch completely blind:
# ageModel() re-drew mu/psi from its own uninformed starting guess every
# time, so every batch had to independently re-discover, by chance, the
# region of (mu, psi) space where the stochastic compound Poisson-Gamma
# bridge process has enough "room" to reproduce the target cyclicity. That
# wastes almost the whole batch every time -- with a real, discriminating
# peak test, accept rates around 1% are typical, so reaching a few hundred
# accepted draws took ~30 batches (tens of thousands of MCMC iterations)
# even though later batches were rediscovering the SAME region batch 1
# already found.
#
# Fixed by warm-starting: once a batch has produced any accepted draws,
# every later batch seeds ageModel()'s starting mu/psi (via its mu0/psi0
# args -- see modifiedBChron.R) from a pair resampled out of everything
# accepted SO FAR, instead of starting blind. This does not touch the
# Metropolis-Hastings acceptance ratio anywhere -- mu, psi and every theta
# are still updated and accepted/rejected by exactly the same math as
# before, and every draw is still individually tested against
# check_orbital_peaks() with no exception. All warm-starting changes is
# WHERE the chain begins, so later batches spend their iterations near a
# region already known to work instead of re-searching from scratch --
# which is exactly what makes later batches' accept rates climb well
# above the first (blind) batch's rate. See spectral_filter_run_until_n's
# `warm_start` argument.
#
# CAVEATS (read before trusting the output)
#
# - "Peak" here means a local maximum of a lightly-smoothed periodogram --
#   deliberately simple, per your request, with no AR(1)/red-noise
#   significance test behind it. That means it's a fairly permissive filter
#   (real proxy series have all sorts of local bumps), so treat "passed"
#   as "didn't obviously fail," not as a statistical claim of significance.
#   A natural next step, once this scaffolding is validated, is swapping
#   check_orbital_peaks() for a proper red-noise/multitaper test.
# - Rejection sampling only works if SOME candidate draws are close to
#   correct. If the compound Poisson-Gamma prior can't produce anything
#   resembling the true accumulation history, batches will keep running
#   with a near-zero accept rate and never reach n_target -- that's a real
#   result (the data/model can't get there), not a bug. max_batches guards
#   against looping forever; you'll get a warning if it's hit.
# - Treat target_unc generously: depth-time conversion under a
#   wrong-but-plausible timeline stretches/compresses cycles rather than
#   erasing them, so windows that are too tight reject good draws for the
#   wrong reason.
# - A real (discriminating) peak test rejects almost everything for a
#   sparsely-dated section on the FIRST (necessarily blind) batch --
#   single-digit-percent accept rates are normal there, not a bug. With
#   warm_start = TRUE (the default), later batches should accept at a much
#   higher rate once batch 1 has found even a few passing draws to seed
#   from; if accept rate ISN'T climbing batch over batch, that's a sign
#   the accepted region is small/fragmented (or the model genuinely can't
#   reproduce the target cyclicity), not that warm-starting has failed.
#   max_batches still guards against looping forever either way; you'll
#   get a warning if it's hit before n_target is reached.
# - ageModel()'s own MCMC has a rare pre-existing numerical edge case
#   (an extreme psi/mu draw can occasionally make a segment's Poisson
#   process rate undefined) that becomes more likely to be hit at least
#   once when running the many thousands of extra iterations a full
#   restart loop needs. spectral_filter_run_until_n() catches this per
#   batch, logs it, and just starts a fresh batch rather than aborting the
#   whole run -- you'll see occasional "batch N failed ... discarding and
#   retrying" lines; that's expected, not a sign anything is wrong.
#
#
# 1. depth -> time conversion for one candidate timeline
#
#' @param proxy_position,proxy_value the depth-domain proxy record
#' @param curve_positions,curve_ages one candidate age-depth curve (e.g.
#'   model$predictPositions, model$model[, n])
#' @param dt desired (evenly spaced) time-step of the output series, kyr
#' @return list(time, value) on an evenly spaced time grid, or NULL if too
#'   few points survive to be worth analyzing
depth_curve_to_time_domain <- function(proxy_position, proxy_value,
    curve_positions, curve_ages, dt) {
  f_age <- approxfun(curve_positions, curve_ages)
  ages_at_samples <- f_age(proxy_position)
  ok <- !is.na(ages_at_samples) & !is.na(proxy_value)
  if (sum(ok) < 8) {
    return(NULL)
  }
  ages_ok <- ages_at_samples[ok]
  vals_ok <- proxy_value[ok]
  o <- order(ages_ok) # chronological order (ascending age = ascending time)
  ages_o <- ages_ok[o]
  vals_o <- vals_ok[o]
  # a monotonic age-depth draw can still have (near-)duplicate ages at the
  # sample spacing; approxfun needs strictly increasing x
  keep <- c(TRUE, diff(ages_o) > 0)
  ages_o <- ages_o[keep]
  vals_o <- vals_o[keep]
  if (length(ages_o) < 8) {
    return(NULL)
  }
  time_grid <- seq(min(ages_o), max(ages_o), by = dt)
  if (length(time_grid) < 16) {
    return(NULL)
  }
  f_val <- approxfun(ages_o, vals_o)
  list(time = time_grid, value = f_val(time_grid))
}
#
# 3d. SECOND, INDEPENDENT CONTROL: how many cycles fall BETWEEN the dates
#
#
# The peak tests above ask "does the tuned proxy show power at the target
# periods". They say nothing about WHERE those cycles sit. A timeline can
# put the right periods in the spectrum while packing the wrong NUMBER of
# cycles into the interval between two dated horizons -- and that count is
# a hard, countable quantity the dates themselves constrain: if 405-kyr
# cycles are being counted and two dates are 2000 kyr apart, there should
# be about 5 of them in between, whatever the spectrum says.
#
# So this adds the count criterion used in the ABC-SMC pipeline: bandpass
# the tuned proxy around the target period, detect the cycles, and count
# how many fall in each inter-anchor interval, against a reference count.
# Two failure modes it catches that a peak test cannot:
#   - a timeline that is uniformly stretched or compressed still shows
#     clean peaks (at shifted periods, which a generous target window may
#     still admit) but gets the count wrong
#   - a timeline that borrows duration from one interval and gives it to
#     another keeps the whole-record spectrum intact while moving cycles
#     across a date
#
# TOLERANCE. Real intervals rarely contain a whole number of cycles: an
# interval holding 3.75 cycles legitimately reads as 3 or 4 depending on
# where the band-passed extrema land, so demanding an exact match is a
# constraint the data cannot honour. `tol` is a per-interval dead zone,
# exactly as COUNT_TOL is in the ABC-SMC pipeline: a difference of `tol`
# or less costs nothing. tol = 0 demands an exact match.
#
# NO NEW DEPENDENCIES. The bandpass is a cosine-tapered FFT filter and the
# cycle detector is a `pts`-window local-extremum finder, both in base R,
# so this control works whether or not astrochron/WaverideR is installed.
#' Cosine-tapered FFT bandpass of an evenly-spaced series to a period band.
#' @param x evenly-spaced series
#' @param dt sample spacing (kyr)
#' @param period_lo,period_hi period band to keep (kyr)
#' @param taper_frac transition width as a fraction of the band width --
#'   a brick wall rings, this rolls the edges off
# smoother for the d13C rate of change: astrochron::noLow (loess, degree = 1, span = smooth), as in Arts et al. (2026a)
.nolow <- function(x, y, span) astrochron::noLow(data.frame(x, y), smooth = min(1, span), output = 2, genplot = FALSE, verbose = FALSE)[, 2]
.bandpass_series <- function(x, dt, period_lo, period_hi, taper_frac = 0.25) {
  n <- length(x)
  if (n < 8L) {
    return(rep(0, n))
  }
  x <- x - mean(x, na.rm = TRUE)
  x <- as.numeric(stats::residuals(stats::lm(x ~ seq_len(n)))) # detrend
  X <- stats::fft(x)
  # folded |frequency| of each FFT bin, in cycles per kyr
  k  <- 0:(n - 1L)
  af <- pmin(k, n - k) / (n * dt)
  f_lo <- 1 / period_hi
  f_hi <- 1 / period_lo
  bw <- f_hi - f_lo
  tw <- max(taper_frac * bw, .Machine$double.eps)
  w <- numeric(n)
  w[af >= f_lo & af <= f_hi] <- 1
  lo_t <- af < f_lo & af > (f_lo - tw)
  if (any(lo_t)) {
    w[lo_t] <- 0.5 * (1 - cos(pi * (af[lo_t] - (f_lo - tw)) / tw))
  }
  hi_t <- af > f_hi & af < (f_hi + tw)
  if (any(hi_t)) {
    w[hi_t] <- 0.5 * (1 + cos(pi * (af[hi_t] - f_hi) / tw))
  }
  Re(stats::fft(X * w, inverse = TRUE)) / n
}
# 1.2 floating time with hiatuses (floating_time_hiatus.R) ####
# floating_time_hiatus.R -- hiatus jumps + wavelet (analytical) tracking
# uncertainty for the floating-time axis
#
# Extends floating_time_model.R. Source it AFTER modifiedBChron.R /
# floating_time_model.R (or after PARTS 1-3 of bchron_cyclostrat_combined.R).
# Nothing in the existing project code is changed; this file only ADDS
# functions. build_floating_time_axis_hiatus() returns an object with the same
# fields as build_floating_time_axis(), so floating_time_ageModel(),
# to_floating_positions(), build_cycle_count_reference() and
# spectral_filter_run_until_n() all take it unchanged.
#
# WHAT IS ADDED
#   1. build_floating_time_axis_hiatus(): same trapezoidal integration of
#      (cycle_period / tracked thickness) as build_floating_time_axis(), plus a
#      step of `duration_kyr` in floating time at each hiatus position. In the
#      floating-time domain a hiatus is simply a stretch of the "position"
#      axis where no sediment exists, so ageModel() needs no change at all:
#      the compound Poisson-Gamma bridge just sees a larger floating-time gap
#      between the dates on either side.
#   2. morlet_sd_fraction(): the ANALYTICAL uncertainty of the tracked period
#      from the Morlet wavelet's own frequency resolution, exactly as
#      WaverideR::wavelet_uncertainty() computes it (Arts et al., 2024,
#      Front. Earth Sci. 12:1357751). It depends only on omega_nr:
#        a  = 8 ln2 / (2 pi)
#        k  = 2 * omega_nr / (8 ln2)
#        b  = 2 sqrt(2 ln2)            (FWHM -> 1 sd)
#        sd(frequency) / frequency = (a / k) / b
#      omega_nr = 8 (as used for the Altajme wavelets) -> 0.130, i.e. 13 % of
#      the tracked frequency as 1 sd -- the "0.13" quoted in Arts et al. 2024.
#   3. draw_floating_axis(): one Monte-Carlo realisation of the axis, drawn
#      the way WaverideR::curve2time_unc() does it -- ONE quantile is drawn per
#      realisation and applied at every depth (the tracking error is treated
#      as fully correlated along the curve), plus a random hiatus duration
#      and, optionally, a random astronomical period.
#   4. astro_vs_dates_table(): floating duration between each pair of dates
#      (with the hiatus included where it falls inside an interval), from an
#      ensemble of axis draws, next to the U-Pb age difference.
#
# A NOTE ON WHAT THE ANALYTICAL UNCERTAINTY DOES INSIDE THE BAYESIAN MODEL
#   Because the wavelet error is applied as one correlated quantile, a draw
#   stretches or shrinks the WHOLE axis by about the same factor. In the
#   floating-time model that global factor is exactly what mu (the clock
#   rate, real kyr per floating kyr) estimates from the dates. So running on
#   the mean curve loses very little: mu absorbs the correlated part. What mu
#   cannot absorb is the hiatus-duration uncertainty (a local offset, not a
#   scale) -- use run_axis_ensemble in the driver when you want that
#   propagated too.
#
# coordinate helper: core depth (increasing DOWN) -> height (increasing UP)
#
#' modifiedBChron requires positions as height above the base of the
#' section (ages get YOUNGER as position increases). Core depth runs the
#' other way. Everything in the Altajme driver is converted with this one
#' function and converted back with the same function (it is its own
#' inverse), so the two can never drift apart.
depth_to_height <- function(depth, ref_depth) ref_depth - depth
#
# analytical wavelet uncertainty (WaverideR::wavelet_uncertainty)
#
morlet_sd_fraction <- function(omega_nr) {
  a <- 8 * log(2) / (2 * pi)
  k <- (omega_nr / (8 * log(2))) * 2
  b <- 2 * sqrt(2 * log(2))
  (a / k) / b
}
#
# floating-time axis with hiatus steps
#
#' @param position,thickness tracked cycle-thickness curve (m), position in
#'   the model's convention (height, increasing upward)
#' @param cycle_period_kyr period of the tracked cycle (e.g. 405)
#' @param hiatuses NULL or data.frame(position, duration_kyr), position in
#'   the same (height) coordinate. Several hiatuses are allowed.
#' @param n_grid resolution of the integration grid
#' @return list with the same fields as build_floating_time_axis()
#'   (time_fn, position_from_time_fn, rate_fn, position_grid,
#'   floating_time_grid) plus $hiatuses. Floating time is 0 at the lowest
#'   position and increases upward, i.e. it runs in the same direction as
#'   "position" does for ageModel().
build_floating_time_axis_hiatus <- function(position, thickness, cycle_period_kyr,
    hiatuses = NULL, n_grid = 4000) {
  ok <- is.finite(position) & is.finite(thickness) & thickness > 0
  position <- position[ok]
  thickness <- thickness[ok]
  o <- order(position)
  position <- position[o]
  thickness <- thickness[o]
  rate_fn <- approxfun(position, cycle_period_kyr / thickness, rule = 2)
  eps <- 1e-6
  grid <- seq(min(position), max(position), length.out = n_grid)
  if (!is.null(hiatuses) && nrow(hiatuses) > 0) {
    hiatuses <- hiatuses[order(hiatuses$position), , drop = FALSE]
    if (any(hiatuses$position <= min(position) | hiatuses$position >= max(position))) {
      stop("every hiatus position must lie strictly inside the tracked interval")
    }
    if (any(!is.finite(hiatuses$duration_kyr) | hiatuses$duration_kyr < 0)) {
      stop("hiatus durations must be finite and >= 0 kyr")
    }
    # put a grid node an infinitesimal distance either side of each hiatus,
    # so the step is represented exactly and position stays strictly
    # increasing (approxfun() then works in both directions)
    grid <- sort(unique(c(grid, hiatuses$position - eps, hiatuses$position + eps)))
  }
  rate_grid <- rate_fn(grid)
  incr <- c(0, diff(grid) * (rate_grid[-1] + rate_grid[-length(rate_grid)]) / 2)
  if (!is.null(hiatuses) && nrow(hiatuses) > 0) {
    for (h in seq_len(nrow(hiatuses))) {
      j <- which(grid == hiatuses$position[h] + eps)
      incr[j] <- incr[j] + hiatuses$duration_kyr[h]
    }
  }
  ft <- cumsum(incr)
  list(
      time_fn = approxfun(grid, ft, rule = 2),
      position_from_time_fn = approxfun(ft, grid, rule = 2, ties = "ordered"),
      rate_fn = rate_fn,
      position_grid = grid,
      floating_time_grid = ft,
      hiatuses = hiatuses,
      cycle_period_kyr = cycle_period_kyr
  )
}
# 1.3 astronomical constraints (astro_constraints.R) ####
# astro_constraints.R -- use the imprint of the astronomical cycles themselves
# to accept/reject candidate age-depth curves
#
# Source AFTER PARTS 1-3 of bchron_cyclostrat_combined.R and
# floating_time_hiatus.R.
#
# WHY THIS EXISTS
#   Running ageModel() in floating time (floating_time_ageModel) only changes
#   the COORDINATE the compound Poisson-Gamma bridge walks along. When psi is
#   estimated freely from 8 dates it comes out large (~150 on Altajme), the
#   bridge then has only a handful of rate changes between two dates, and the
#   paths wander far from the floating axis. Measured on Altajme: the median
#   95 % width between dates was 462 kyr in plain depth, 449 kyr in floating
#   time, 435 kyr after the whole-record peak + count filter -- the axis was
#   barely constraining anything. Whole-record tests (a peak somewhere in a
#   band, an interval count with +/-1 slack) cannot see a curve that
#   compresses one 405-kyr cycle and stretches the next.
#
#   The constraints below test the astronomical imprint CYCLE BY CYCLE:
#
#   1. make_cycle_shape_check() -- "405-kyr cycles between the U-Pb beds keep
#      their astronomical durations". The 405-kyr minima (or maxima) of the
#      proxy are located in DEPTH once, from the proxy tuned with the mean
#      floating axis. For every candidate curve the ages of those depth
#      nodes are read off, and each node-to-node duration is divided by the
#      floating-axis duration of the same depth interval. Within each
#      interval between two dated beds these ratios must agree to within
#      `tol`: the curve may run at its own clock rate between two dates (so
#      the dates are never fought), but it may not squeeze one cycle and
#      stretch its neighbour. This is where the interior uncertainty comes
#      down.
#   2. make_phase_check() -- phase preservation: the 405-kyr component taken
#      directly from the tuned proxy and the 405-kyr component of the
#      amplitude envelope of the ~100-kyr (short-eccentricity) band must stay
#      coherent with the sign seen in the reference tuning. A curve that
#      scrambles time at the 100-kyr scale destroys the envelope and fails.
#   3. make_cycle_count_check() (project, spectral_filter.R) -- number of
#      405-kyr cycles between consecutive beds.
#   4. check_orbital_peaks_wavelet() (project) -- the ~110- and 405-kyr peaks
#      must appear in the average wavelet spectrum (presence only; no
#      significance test).
#
#   astro_filter_run_until_n() applies them in that order (cheapest first,
#   the wavelet transform last), keeps a per-criterion rejection budget, thins
#   the chain, and warm-starts later batches like spectral_filter_run_until_n().
#
# helpers
#
hilbert_envelope <- function(x) {
  n <- length(x)
  X <- stats::fft(x)
  h <- numeric(n)
  h[1] <- 1
  if (n %% 2 == 0) {
    h[2:(n / 2)] <- 2
    h[n / 2 + 1] <- 1
  } else {
    h[2:((n + 1) / 2)] <- 2
  }
  Mod(stats::fft(X * h, inverse = TRUE) / n)
}
# proxy tuned with the MEAN floating axis (oldest at the base)
axis_tuned_series <- function(proxy_position, proxy_value, floating_axis, dt) {
  ft <- floating_axis$floating_time_grid
  depth_curve_to_time_domain(proxy_position, proxy_value, floating_axis$position_grid,
      max(ft) - ft, dt = dt)
}
# 1.6 constrained ridge tracking (astro_retrack_constrained.R) ####
# astro_retrack_constrained.R -- ridge tracking in a (stacked) depth scalogram in
# which the U-Pb dates constrain only the INTEGRATED duration between them.
# Hidden Markov model on log-period (as hmm_track() in astro_retrack.R, the
# WaverideR-based re-tracking), with emission
#     e[t, k] = beta * relpower[t, k] * w_coi  -  lambda_j * dz * P / period_k
# where P is the astronomical period being tracked (e.g. 405 or 100 kyr) and
# dz * P / period_k is the time spent in depth step t if the cycle thickness is
# period_k. lambda_j (one per interval between dates) is a Lagrange multiplier
# found by bisection so that the posterior expected duration of interval j
# equals the U-Pb duration. There is no prior on the local period: inside an
# interval the path is free to follow the ridges, and the accumulation rate can
# change; the dates only fix how much time the interval contains.
# Functions:
#   ctrack(sc, P, nodes, ...)      -> lambda, posterior, expected durations
#   ctrack_sample(fit, n)          -> FFBS samples of the thickness path
#   path_rel_support(sc, depth, period) -> mean relative power along a path
fb_pass <- function(E, Tm) {                         # scaled forward-backward, E = exp(emission) [nT x K]
  nT <- nrow(E)
  K <- ncol(E)
  al <- matrix(0, nT, K)
  be <- matrix(1, nT, K)
  cs <- numeric(nT)
  a <- E[1, ] / K
  cs[1] <- sum(a)
  al[1, ] <- a / cs[1]
  for (t in 2:nT) {
    a <- as.numeric(al[t - 1, ] %*% Tm) * E[t, ]
    cs[t] <- sum(a)
    al[t, ] <- a / cs[t]
  }
  for (t in (nT - 1):1) {
    b <- as.numeric(Tm %*% (E[t + 1, ] * be[t + 1, ]))
    be[t, ] <- b / cs[t + 1]
  }
  post <- al * be
  post <- post / rowSums(post)
  list(alpha = al, post = post, loglik = sum(log(cs)))
}
make_Tm <- function(lp, dd, tau, eps) {
  K <- length(lp)
  D <- outer(lp, lp, "-")
  Tm <- (1 - eps) * dnorm(D, 0, tau * sqrt(dd)) * mean(diff(lp)) + eps / K
  Tm / rowSums(Tm)
}
rel_pow <- function(sc, whiten = TRUE) {
  S <- sc$S
  if (whiten) {
    S <- sweep(S, 2, colMeans(S), "/")
  }
  log(S) - log(rowMeans(S))
}
#' @param sc scalogram list(depth, period, S, coi)
#' @param P astronomical period tracked (kyr)
#' @param nodes data.frame(depth, age_kyr) of the dated levels inside the scalogram
#'   (sorted by depth); intervals between consecutive nodes are constrained
#' @param dur_target optional vector of target durations (default from the ages)
#' @param pmin,pmax period window (m) allowed for the path
ctrack <- function(sc, P, nodes, dur_target = NULL, beta = 1, tau = 0.03, eps = 1e-4, pmin = NULL, pmax = NULL,
    sigma = 0.5, win = 2.5, center = NULL, constrain = TRUE,
    coi_soft = TRUE, lam_range = c(-3, 3), tol = 0.01, sweeps = 4, verbose = TRUE) {
  keep <- rep(TRUE, length(sc$period))
  if (!is.null(pmin)) {
    keep <- keep & sc$period >= pmin
  }
  if (!is.null(pmax)) {
    keep <- keep & sc$period <= pmax
  }
  per <- sc$period[keep]
  lp <- log(per)
  K <- length(per)
  z <- sc$depth
  nT <- length(z)
  dz <- mean(diff(z))
  rel <- rel_pow(sc)[, keep, drop = FALSE]
  if (coi_soft) {
    rel <- rel * outer(sc$coi, per, function(c, p) pmin(1, (c / p)^2))
  }
  Tm <- make_Tm(lp, dz, tau, eps)
  cost <- matrix(dz * P / per, nT, K, byrow = TRUE)                   # kyr per step for each state
  nodes <- nodes[order(nodes$depth), ]
  iv <- findInterval(z, nodes$depth)                                   # 0 above first node, n below last
  nI <- nrow(nodes) - 1
  if (is.null(dur_target)) {
    dur_target <- abs(diff(nodes$age_kyr))
  }
  lam_of_t <- function(lam) {
    l <- c(lam[1], lam, lam[nI])[iv + 1]
    l
  }  # outer parts use neighbour lambda
  # weak prior around the U-Pb mean thickness of each interval (factor exp(sigma)) and a hard window (x/<U+00F7> win):
  # keeps the path on physically plausible rates without fixing the local period
  cen <- P * abs(diff(nodes$depth)) / dur_target
  cen_t <- c(cen[1], cen, cen[nI])[iv + 1]
  if (!is.null(center)) {
    cen_t <- center
  }                                # external prior centre (m), e.g. from an eccentricity-level axis
  pri <- -0.5 * ((matrix(lp, nT, K, byrow = TRUE) - log(cen_t)) / sigma)^2
  pri[abs(matrix(lp, nT, K, byrow = TRUE) - log(cen_t)) > log(win)] <- -Inf
  run <- function(lam) {
    e <- beta * rel + pri - lam_of_t(lam) * cost
    mx <- numeric(nrow(e))
    for (r in seq_len(nrow(e))) {
      mx[r] <- max(e[r, ])
    }
    names(mx) <- rownames(e)
    E <- exp(e - mx)
    fb_pass(E, Tm)
  }
  expdur <- function(fb) {
    ed <- numeric(nI)
    for (j in seq_len(nI)) {
      ed[j] <- sum(fb$post[iv == j, , drop = FALSE] * cost[iv == j, , drop = FALSE])
    }
    ed
  }
  lam <- rep(0, nI)
  if (!constrain) {
    sweeps <- 0
  }
  for (sw in seq_len(sweeps)) {
    for (j in seq_len(nI)) {
      f <- function(x) {
        l <- lam
        l[j] <- x
        expdur(run(l))[j] - dur_target[j]
      }
      lo <- lam_range[1]
      hi <- lam_range[2]
      flo <- f(lo)
      fhi <- f(hi)
      if (flo * fhi > 0) {
        lam[j] <- if (abs(flo) < abs(fhi)) { lo } else { hi }
        next
      }
      for (it in 1:30) {
        mid <- (lo + hi) / 2
        fm <- f(mid)
        if (abs(fm) / dur_target[j] < tol / 3) {
          break
        }
        if (flo * fm <= 0) {
          hi <- mid
          fhi <- fm
        } else {
          lo <- mid
          flo <- fm
        }
      }
      lam[j] <- mid
    }
    fb <- run(lam)
    ed <- expdur(fb)
    if (verbose) {
      cat(sprintf("  sweep %d: max rel. misfit %.3f\n", sw, max(abs(ed / dur_target - 1))))
    }
    if (max(abs(ed / dur_target - 1)) < tol) {
      break
    }
  }
  fb <- run(lam)
  list(depth = z, period = per, post = fb$post, alpha = fb$alpha, Tm = Tm, lam = lam, lam_t = lam_of_t(lam), cost = cost,
      nodes = nodes, iv = iv, dur_target = dur_target, center = cen_t, dur_expected = expdur(fb), P = P, rel = rel,
      mean_period = exp(rowSums(fb$post * matrix(lp, nT, K, byrow = TRUE))),
      map_period = per[max.col(fb$post)])
}
#' forward filtering / backward sampling of thickness paths
ctrack_sample <- function(fit, n = 200, seed = 1) {
  set.seed(seed)
  al <- fit$alpha
  Tm <- fit$Tm
  nT <- nrow(al)
  K <- ncol(al)
  S <- matrix(0L, nT, n)
  cs <- cumsum(al[nT, ])
  S[nT, ] <- findInterval(runif(n) * cs[K], cs) + 1L
  for (t in (nT - 1):1) {
    W <- al[t, ] * Tm[, S[t + 1, ], drop = FALSE]
    C <- W
    for (jc in seq_len(ncol(W))) {
      C[, jc] <- cumsum(W[, jc])
    }
    u <- runif(n) * C[K, ]
    S[t, ] <- pmin(colSums(sweep(C, 2, u, "<")) + 1L, K)
  }
  matrix(fit$period[S], nT)
}
path_rel_support <- function(sc, depth, period) {
  rel <- rel_pow(sc)
  pp <- approx(depth, period, sc$depth, rule = 2)$y
  ok <- pp <= sc$coi & pp >= min(sc$period) & pp <= max(sc$period)
  ppo <- pp[ok]
  im <- integer(length(ppo))
  for (q in seq_along(ppo)) {
    im[q] <- which.min(abs(sc$period - ppo[q]))
  }
  mean(rel[cbind(which(ok), im)])
}
# 1.8 multi-proxy amplitude-modulation scores (amtune_lib.R) ####
bp_fft <- function(y, dt, flow, fhigh, taper = 0.25) {
  n <- length(y)
  y <- y - mean(y)
  np <- 2^ceiling(log2(2 * n))
  Y <- fft(c(y, rep(0, np - n)))
  f <- abs(c(0:(np / 2), -((np / 2 - 1):1)) / (np * dt))
  bw <- (fhigh - flow) * taper
  H <- rep(0, np)
  H[f >= flow & f <= fhigh] <- 1
  lo <- f > flow - bw & f < flow
  H[lo] <- 0.5 * (1 - cos(pi * (f[lo] - (flow - bw)) / bw))
  hi <- f > fhigh & f < fhigh + bw
  H[hi] <- 0.5 * (1 + cos(pi * (f[hi] - fhigh) / bw))
  Re(fft(Y * H, inverse = TRUE) / np)[1:n]
}
env_fft <- function(y) {
  n <- length(y)
  np <- 2^ceiling(log2(2 * n))
  Y <- fft(c(y - mean(y), rep(0, np - n)))
  h <- rep(0, np)
  h[1] <- 1
  h[2:(np / 2)] <- 2
  h[np / 2 + 1] <- 1
  Mod(fft(Y * h, inverse = TRUE) / np)[1:n]
}
proxy_scores <- function(age, value, polarity, dt = 1, prec = c(1 / 26, 1 / 14), ecc110 = c(1 / 140, 1 / 85),
    am405 = c(1 / 485, 1 / 325), obl = c(1 / 40, 1 / 26), am173 = c(1 / 200, 1 / 150), edge = 250) {
  o <- order(age)
  age <- age[o]
  value <- value[o]
  k <- !duplicated(age)
  age <- age[k]
  value <- value[k]
  grid <- seq(ceiling(min(age)), floor(max(age)), by = dt)
  if (length(grid) < 2 * edge + 400) {
    return(c(r_int = NA, r_am = NA, obl173 = NA))
  }
  y <- approx(age, value, xout = grid)$y
  e110 <- bp_fft(y, dt, ecc110[1], ecc110[2])
  env110 <- bp_fft(env_fft(bp_fft(y, dt, prec[1], prec[2])), dt, ecc110[1], ecc110[2])
  am_of_110 <- bp_fft(env_fft(e110), dt, am405[1], am405[2])
  y405 <- bp_fft(y, dt, am405[1], am405[2])
  eo <- env_fft(bp_fft(y, dt, obl[1], obl[2]))
  o173 <- bp_fft(eo, dt, am173[1], am173[2])
  keep <- grid > min(grid) + edge & grid < max(grid) - edge
  c(r_int = polarity * cor(e110[keep], env110[keep]), r_am = polarity * cor(am_of_110[keep], y405[keep]),
      obl173 = sd(o173[keep]) / sd(eo[keep]))          # share of the obliquity envelope in the 173-kyr band (diagnostic)
}
# 1.9 Altajme input data (altajme_data.R) ####
# altajme_data.R -- input data for the Altajme age model (v5)
#   build_v5_proxies()   7 calibrated XRF proxies (V5) + natural gamma (Gr)
#   read_gr_log()        NGAM from the Robertson LAS export (log run 1, as in
#                        Altajme.R: well_logs_1, column 7)
#   read_isotopes()      d13Ccarb (corrected depths), d13Corg and D13C
#   read_upb_cramer()    U-Pb dates + position ranges (Cramer et al. 2026
#                        GitHub data/geochron.csv: positionThicknesses, i.e.
#                        +/- range of the sample position, 0.5 m, Djupvik 3.25 m)
# All depth series are returned with depth (m, core), value, position
# (= height above REF_DEPTH, increasing upward).
.smooth_resample <- function(depth, v, ref_depth, smooth_m, step_m = 0.05, trim = c(0.001, 0.999)) {
  px <- data.frame(depth = depth, v = v)
  px <- px[is.finite(px$depth) & is.finite(px$v) & px$depth >= 0 & px$depth <= ref_depth, ]
  q <- quantile(px$v, trim)
  px <- px[px$v >= q[1] & px$v <= q[2], ]
  px <- aggregate(v ~ depth, data = px, FUN = mean)
  g1 <- seq(max(0, min(px$depth)), min(ref_depth, max(px$depth)), by = 0.01)
  g5 <- seq(0, ref_depth, by = step_m)
  k <- round(smooth_m / 0.01)
  if (k %% 2 == 0) {
    k <- k + 1
  }
  v1 <- approx(px$depth, px$v, g1, rule = 2)$y
  v1 <- as.numeric(stats::filter(v1, rep(1 / k, k), sides = 2))
  v1[is.na(v1)] <- approx(g1[!is.na(v1)], v1[!is.na(v1)], g1[is.na(v1)], rule = 2)$y
  out <- data.frame(depth = g5, value = approx(g1, v1, g5, rule = 2)$y)
  out$position <- ref_depth - out$depth
  out[order(out$position), ]
}
# NB in Altajme.R the "Ti/K" block divides Al_ppm by K_ppm and takes the log
# twice; here Ti/K = Ti_ppm / K_ppm with the log taken once.
# XRF ppm per element and core depth. Reprocessed table (XRF_processing: point_class, depth_m, <El>_ppm; only points
# classed "ok" or "flagged_ok") or, for the old record, area/Rh-coherent ratios with the original quadratic calibrations.
.xrf_ppm <- function(xrf_file) {
  xrf <- read.csv(xrf_file, check.names = TRUE)
  if ("point_class" %in% names(xrf)) {
    xrf <- xrf[xrf$point_class %in% c("ok", "flagged_ok"), ]
    d <- xrf$depth_m
    o <- order(d)
    xrf <- xrf[o, ]
    d <- d[o]
    return(list(depth = d, ppm = function(el) xrf[[paste0(el, "_ppm")]]))
  }
  nrm <- xrf$Rhcoh
  cal <- list(Al = function(x) 157519 * x^2 + 148269 * x, Si = function(x) -8960.7 * x^2 + 125527 * x,
      K = function(x) -3.7097 * x^2 + 2293.7 * x, Ca = function(x) -1.6406 * x^2 + 1631 * x,
      Ti = function(x) -7.1005 * x^2 + 635.03 * x, Rb = function(x) -9.0004 * x^2 + 174.51 * x)
  list(depth = xrf$depth, ppm = function(el) cal[[el]](xrf[[el]] / nrm))
}
build_v5_proxies <- function(xrf_file, ref_depth, smooth_m, step_m = 0.05, gr = NULL) {
  X <- .xrf_ppm(xrf_file)
  ppm <- X$ppm
  xrf <- list(depth = X$depth)
  lg <- function(r, f = log) {
    r[!is.finite(r) | r <= 0] <- NA
    f(r)
  }
  raw <- list("Ti/Al" = ppm("Ti") / ppm("Al"), "Si/Al" = ppm("Si") / ppm("Al"),
      "log(Si/Ca)" = lg(ppm("Si") / ppm("Ca"), log10), "log(Al/K)" = lg(ppm("Al") / ppm("K")),
      "log(Ti/K)" = lg(ppm("Ti") / ppm("K")), "Rb/Al" = ppm("Rb") / ppm("Al"), "Ca" = ppm("Ca"))
  out <- vector("list", length(raw))
  names(out) <- names(raw)
  for (q in seq_along(raw)) {
    out[q] <- list(.smooth_resample(xrf$depth, raw[[q]], ref_depth, smooth_m, step_m))
  }
  if (!is.null(gr)) {
    out$Gr <- .smooth_resample(gr$depth, gr$value, ref_depth, smooth_m, step_m)
  }
  out
}
read_gr_log <- function(file) {
  d <- read.csv(file)
  d[d == -999.25] <- NA
  g <- data.frame(depth = d$DEPTH + if (exists("GR_DEPTH_SHIFT")) { GR_DEPTH_SHIFT } else { 0 }, value = d$NGAM)   # log depth -> core depth
  g$value[g$value < 0] <- NA
  g[is.finite(g$value), ]
}
read_isotopes <- function(carb_file, all_file) {
  cb <- read.csv(carb_file)
  names(cb)[1:2] <- c("depth", "d13Ccarb")
  cb <- cb[is.finite(cb$depth) & is.finite(cb$d13Ccarb), ]
  al <- read.csv(all_file, check.names = TRUE)
  # columns by position (same layout in carbon_isotopes_all and _filtered):
  # 1 Meter, 8 d13Corg, 9 d13Ccarb, 10 D13C, 11 d18O
  org <- data.frame(depth = al[[1]], d13Corg = al[[8]], d13Ccarb = al[[9]], D13C = al[[10]], d18O = al[[11]])
  org <- org[is.finite(org$depth) & is.finite(org$d13Corg), ]
  # two rows (275.5 m, 300.5 m) have d13Corg = +5.02 / +1.58 permil with d13Ccarb
  # -5.5 / -6.3 (columns apparently shifted); organic d13C must be ~ -25..-33
  bad <- org$d13Corg > -15
  if (any(bad)) {
    message("read_isotopes: dropped ", sum(bad), " d13Corg rows with implausible values at ",
        paste(org$depth[bad], collapse = ", "), " m")
  }
  org <- org[!bad, ]
  miss <- !is.finite(org$D13C) & is.finite(org$d13Ccarb)
  org$D13C[miss] <- org$d13Ccarb[miss] - org$d13Corg[miss]
  # isotope sample depths re-aligned to the XRF record between 291.75 and 298.25 m (offset -0.17 m; Appendix C)
  fix <- function(d) {
    d + approx(c(250, 291.5, 292.0, 297.75, 298.5, 400), c(0, 0, -0.17, -0.17, 0, 0), d, rule = 2)$y
  }
  cb$depth <- fix(cb$depth)
  org$depth <- fix(org$depth)
  list(carb = cb[order(cb$depth), ], org = org[order(org$depth), ])
}
# proxy screening guard: skip proxies without a 405-kyr peak in a segment
# PROXY_SCREEN = screening CSV from screen_proxies.R (columns segment, proxy, keep); unset = keep all.
# zr = depth range (m) of the window being analysed; it is assigned to the segment of its midpoint.
.proxy_screen_cache <- NULL
proxy_ok <- function(nm, zr, hd = 271.7) {
  f <- Sys.getenv("PROXY_SCREEN", "")
  if (f == "" || !file.exists(f)) {
    return(TRUE)
  }
  if (is.null(.proxy_screen_cache)) {
    .proxy_screen_cache <<- read.csv(f, check.names = FALSE)
  }
  s <- .proxy_screen_cache
  sg <- if (mean(zr) < hd) { "0-271.7 m" } else { "271.7-318 m" }
  r <- s[s$segment == sg & s$proxy == nm, ]
  if (!nrow(r)) {
    TRUE
  } else {
    isTRUE(as.logical(r$keep[1]))
  }
}
# 1.10 rebuilt helpers: raw_records(), p405_share(); spec() and peak_test() from screen_proxies.R ####
# rebuilt helpers (the original astro_jointtrack.R / astro_blockscale.R were not archived)
#' Raw (unsmoothed, 0.5-cm) Altajme records, core depth in m (increasing downward)
#' The seven calibrated XRF proxies of the V5 set (same calibration and ratios as
#' build_v5_proxies() in altajme_data.R) and natural gamma ray (log run 1, NGAM).
#' Duplicate depths are averaged and the 0.1 % tails of each record are trimmed,
#' as in .smooth_resample(); the records are then linearly interpolated onto a
#' regular 0.5-cm grid (no smoothing), as required by the wavelet transforms.
#' @return named list of data.frame(depth, value): Ti/Al, Si/Al, log(Si/Ca),
#'   log(Al/K), log(Ti/K), Rb/Al, Ca, Gr
raw_records <- function(xrf_file, gr_file, ref_depth = 318, trim = c(0.001, 0.999), step = 0.005) {
  X <- .xrf_ppm(xrf_file)
  ppm <- X$ppm
  xrf <- list(depth = X$depth)
  lg <- function(r, f = log) {
    r[!is.finite(r) | r <= 0] <- NA
    f(r)
  }
  raw <- list("Ti/Al" = ppm("Ti") / ppm("Al"), "Si/Al" = ppm("Si") / ppm("Al"),
      "log(Si/Ca)" = lg(ppm("Si") / ppm("Ca"), log10), "log(Al/K)" = lg(ppm("Al") / ppm("K")),
      "log(Ti/K)" = lg(ppm("Ti") / ppm("K")), "Rb/Al" = ppm("Rb") / ppm("Al"), "Ca" = ppm("Ca"))
  clean <- function(depth, v) {
    d <- data.frame(depth = depth, v = v)
    d <- d[is.finite(d$depth) & is.finite(d$v) & d$depth >= 0 & d$depth <= ref_depth, ]
    q <- quantile(d$v, trim)
    d <- d[d$v >= q[1] & d$v <= q[2], ]
    d <- aggregate(v ~ depth, data = d, FUN = mean)
    d <- d[order(d$depth), ]
    g <- seq(ceiling(min(d$depth) / step) * step, max(d$depth), by = step)
    data.frame(depth = round(g, 4), value = approx(d$depth, d$v, g)$y)
  }
  out <- vector("list", length(raw))
  names(out) <- names(raw)
  for (q in seq_along(raw)) {
    out[q] <- list(clean(xrf$depth, raw[[q]]))
  }
  gr <- read_gr_log(gr_file)
  out$Gr <- clean(gr$depth, gr$value)
  out
}
#' Share of spectral power in the 405-kyr band (325-485 kyr), weighted over records
#' Used as the "relative 405-kyr peak height" term of the astronomical score in
#' joint_model.R. Each record (list(t, v, w); t in kyr) is interpolated to 1 kyr,
#' linearly detrended and standardised; the periodogram power in 325-485 kyr is
#' divided by the power in 150-1200 kyr (the long-eccentricity neighbourhood).
p405_share <- function(pt, band = c(325, 485), ref = c(150, 1200)) {
  p405_one <- function(p) {
    o <- order(p$t)
    t <- p$t[o]
    v <- p$v[o]
    k <- !duplicated(t) & is.finite(v)
    t <- t[k]
    v <- v[k]
    if (length(t) < 50 || diff(range(t)) < 2 * band[2]) {
      return(NA_real_)
    }
    g <- seq(ceiling(min(t)), floor(max(t)), by = 1)
    y <- approx(t, v, g)$y
    y <- as.numeric(residuals(lm(y ~ g)))
    y <- y / sd(y)
    n <- length(y)
    P <- Mod(fft(y))^2 / n
    f <- (seq_len(n) - 1) / n
    P <- P[f > 0 & f <= 0.5]
    f <- f[f > 0 & f <= 0.5]
    per <- 1 / f
    sum(P[per >= band[1] & per <= band[2]]) / sum(P[per >= ref[1] & per <= ref[2]])
  }
  s <- numeric(length(pt))
  names(s) <- names(pt)
  for (q in seq_along(pt)) {
    s[q] <- p405_one(pt[[q]])
  }
  w <- numeric(length(pt))
  names(w) <- names(pt)
  for (q in seq_along(pt)) {
    if (is.null(pt[[q]]$w)) {
      w[q] <- 1
    } else {
      w[q] <- pt[[q]]$w
    }
  }
  ok <- is.finite(s)
  if (!any(ok)) {
    return(NA_real_)
  }
  sum(w[ok] * s[ok]) / sum(w[ok])
}
# spec(): average wavelet spectrum inside the cone of influence; peak_test(): peak vs running-median background (from screen_proxies.R)
spec <- function(t, v, lo = 5, hi) {
  o <- order(t)
  t <- t[o]
  v <- v[o]
  k <- !duplicated(t)
  t <- t[k]
  v <- v[k]
  g <- seq(ceiling(min(t)), floor(max(t)), by = 1)
  y <- approx(t, v, g)$y
  y <- residuals(lm(y ~ g))
  y <- y / sd(y)
  w <- analyze_wavelet(cbind(g, y), dj = 1 / 60, lowerPeriod = lo, upperPeriod = hi, verbose = FALSE, omega_nr = 8)
  coi <- approx(w$coi.1, w$coi.2, g, rule = 2)$y
  ins <- outer(log2(w$Period), rep(1, length(g))) <= matrix(rep(coi, each = length(w$Period)), length(w$Period))
  m <- rowSums(w$Power * ins) / pmax(rowSums(ins), 1)
  m[rowSums(ins) < 30] <- NA
  list(P = w$Period, pow = m)
}
peak_test <- function(s, band, minratio = 1.1) {
  lp <- log2(s$P)
  ok <- is.finite(s$pow)
  bg <- vector("list", length(lp))
  for (ib in seq_along(lp)) {
    kb <- abs(lp - lp[ib]) <= 1 & ok
    if (sum(kb) < 5) {
      bg[ib] <- list(NA)
    } else {
      bg[ib] <- list(median(s$pow[kb]))
    }
  }
  bg <- unlist(bg, recursive = FALSE)
  k <- which(s$P >= band[1] & s$P <= band[2] & ok)
  loc <- k[k > 1 & k < length(s$pow)]
  loc <- loc[s$pow[loc] >= s$pow[loc - 1] & s$pow[loc] >= s$pow[loc + 1]]
  if (!length(loc)) {
    return(c(period = NA, ratio = NA, pass = 0))
  }
  i <- loc[which.max(s$pow[loc] / bg[loc])]
  c(period = round(s$P[i]), ratio = round(s$pow[i] / bg[i], 2), pass = as.numeric(s$pow[i] / bg[i] >= minratio))
}
# 1.11 astronomical cycle bands for scalograms (semi-transparent boxes instead of thin lines) ####
#' Period bands (same units as v: kyr, or Myr if all v < 10) for the cycle reference values v
#' precession 16-22 kyr (or +/- 5 % around predicted values), obliquity 29-38 kyr (or +/- 5 %),
#' short eccentricity 85-140 kyr (g4-g5, g3-g5 ~95-99 kyr and g4-g2, g3-g2 ~124-131 kyr),
#' long eccentricity 365-445 kyr, very long eccentricity (g4-g3) 2.0-2.8 Myr
.cyc_bands <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) {
    return(list())
  }
  u <- if (max(v) < 10) { 1000 } else { 1 }
  k <- v * u
  B <- list()
  pr <- k[k >= 14 & k <= 26]
  if (length(pr)) {
    B$prec <- if (length(pr) == 1 && abs(pr - 20) < 1e-6) { c(16, 22) } else { c(min(pr) * 0.95, max(pr) * 1.05) }
  }
  ob <- k[k > 26 & k <= 46]
  if (length(ob)) {
    B$obl <- if (length(ob) == 1 && abs(ob - 35) < 1e-6) { c(29, 38) } else { c(min(ob) * 0.95, max(ob) * 1.05) }
  }
  if (any(k >= 80 & k <= 150)) {
    B$e100 <- c(85, 140)
  }
  if (any(k >= 360 & k <= 450)) {
    B$e405 <- c(365, 445)
  }
  if (any(k >= 1800 & k <= 3000)) {
    B$e2400 <- c(2000, 2800)
  }
  for (q in seq_along(B)) {
    B[[q]] <- B[[q]] / u
  }
  B
}
#' Draw the bands as horizontal semi-transparent boxes in the current panel
#' img = TRUE: on a scalogram (white, translucent); FALSE: on a line plot (grey, translucent)
#' tr: transformation of the period axis (log2 for scalograms drawn on a log2 axis; identity for log = "y" axes)
.draw_bands <- function(v, img = TRUE, tr = identity) {
  if (is.null(v)) {
    return(invisible(NULL))
  }
  u <- par("usr")
  for (b in .cyc_bands(v)) {
    y <- tr(b)
    if (img) {
      rect(u[1], y[1], u[2], y[2], col = adjustcolor("white", 0.35), border = adjustcolor("white", 0.55), lwd = 0.8)
    } else {
      rect(u[1], y[1], u[2], y[2], col = adjustcolor("grey45", 0.22), border = NA)
    }
  }
  invisible(NULL)
}
#' WaverideR::plot_wavelet with the add_abline_h reference lines drawn as cycle bands (horizontal layouts)
plot_wavelet_bands <- local({
  ns <- asNamespace("WaverideR")
  if (exists(".pw_draw", envir = ns, inherits = FALSE)) {
    env <- list2env(list(.draw_bands = .draw_bands, .cyc_bands = .cyc_bands), parent = ns)
    s_gws <- deparse(get(".pw_gws_h", envir = ns), width.cutoff = 500L)
    s_gws <- sub("abline(h = p$add_abline_h)", ".draw_bands(p$add_abline_h, img = FALSE, tr = identity)", s_gws, fixed = TRUE)
    env$.pw_gws_h <- eval(parse(text = s_gws), envir = env)
    environment(env$.pw_gws_h) <- env
    s_tail <- deparse(get(".pw_tail", envir = ns), width.cutoff = 500L)
    s_tail <- sub("abline(h = log2(p$add_abline_h))", ".draw_bands(p$add_abline_h, img = TRUE, tr = log2)", s_tail, fixed = TRUE)
    env$.pw_tail <- eval(parse(text = s_tail), envir = env)
    environment(env$.pw_tail) <- env
    env$.pw_draw <- get(".pw_draw", envir = ns)
    environment(env$.pw_draw) <- env
    f <- WaverideR::plot_wavelet
    environment(f) <- env
    f
  } else {
    src <- deparse(WaverideR::plot_wavelet, width.cutoff = 500L)
    hz <- grep("plot_horizontal == TRUE", src)[2]
    i <- seq_along(src) >= hz
    src[i] <- sub("abline(h = log2(add_abline_h))", ".draw_bands(add_abline_h, img = TRUE, tr = log2)", src[i], fixed = TRUE)
    src[i] <- sub("abline(h = add_abline_h)", ".draw_bands(add_abline_h, img = FALSE, tr = identity)", src[i], fixed = TRUE)
    f <- eval(parse(text = src))
    environment(f) <- list2env(list(.draw_bands = .draw_bands, .cyc_bands = .cyc_bands), parent = ns)
    f
  }
})

# 2. WORKFLOW STEPS (functions) -------------------------------------------------
# Each V8 chain script wrapped as a function; `args` replaces its Rscript arguments.
# All steps work in the current directory (WORK_DIR, set in section 4.0).
# 2.1 re-tracking ####
# retrack_auto.R -- automated re-tracking of the 405-kyr cycle with WaverideR,
# guided by the rough (hand-made) WaverideR tracks; data only, no dates
# For every proxy and segment (above / below the hiatus):
#  1. WaverideR Morlet scalogram (omega 8) of the raw 0.5-cm record in depth.
#  2. Ridge follower (hidden Markov model, forward filtering - backward sampling) on the
#     relative (whitened) log power, restricted to a window x/<U+00F7> 1.4 around a centre curve,
#     with a weak log-normal prior (sd 0.25) on that centre and smooth transitions.
#     Centre = the rough track x {0.8, 1, 1.25} (lets the follower lock onto the actual ridge
#     if the rough track sits between ridges).
#  3. Each candidate path converts the record to floating time; the average wavelet spectrum
#     must show a 405-kyr peak (325-485 kyr, >= 5 % above the local background).
#     Among passing candidates the one with the highest mean relative power along the path is kept.
#  4. 1,000 FFBS paths form the Monte Carlo ensemble of that proxy's track.
# Passing proxies are combined (equal weights) into new input tracks retrack_auto_1/2.rds.
# step 1: automatic re-tracking of the 405-kyr cycle (16 proxy/segment tracks)
step_retrack_auto <- function(args = character(0)) {
  UP <- WT_TRACK_DIR
  HD <- 271.7
  REF <- 318
  OUT <- "retrack_auto"
  dir.create(OUT, showWarnings = FALSE)
  MINR <- as.numeric(Sys.getenv("RA_MINR", "1.05"))
  BAND <- c(325, 485)
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  own <- c("Ti/Al" = "Ti_Al", "Si/Al" = "Si_Al", "log(Si/Ca)" = "Si_Ca", "log(Al/K)" = "Al_K", "log(Ti/K)" = "Ti_K", "Rb/Al" = "Rb_Al", "Ca" = "Ca", "Gr" = "Gr")
  tf <- function(z, th) c(0, cumsum(diff(z) * 405 / ((th[-1] + th[-length(th)]) / 2)))
  scalo <- function(d, v, zr, hi, dz = 0.1) {
    k <- d >= zr[1] & d <= zr[2] & is.finite(v)
    d <- d[k]
    v <- v[k]
    v <- as.numeric(residuals(lm(v ~ d)))
    w <- WaverideR::analyze_wavelet(cbind(d, v), dj = 1 / 40, lowerPeriod = 2, upperPeriod = hi, verbose = FALSE, omega_nr = 8)
    zg <- seq(ceiling(min(d) * 10) / 10, floor(max(d) * 10) / 10, by = dz)
    tp <- t(w$Power)
    S <- matrix(NA_real_, length(zg), ncol(tp))
    for (jp in seq_len(ncol(tp))) {
      S[, jp] <- approx(w$axis.1, tp[, jp], zg, rule = 2)$y
    }
    colnames(S) <- colnames(tp)
    list(depth = zg, period = w$Period, S = S, coi = 2^approx(w$coi.1, w$coi.2, zg, rule = 2)$y)
  }
  res <- list()
  keep <- list()
  for (sg in 1:2) {
    zr <- if (sg == 1) { c(0, HD) } else { c(HD, REF) }
    for (nm in names(recs)) {
      r <- recs[[nm]]
      f <- read.csv(grep(paste0("(^|[-/])", own[[nm]], "_", sg, "_wt_track\\.csv$"), list.files(UP, full.names = TRUE), value = TRUE)[1])
      f <- f[is.finite(f$V2), ]
      sc <- scalo(r$depth, r$value, zr, hi = if (sg == 1) { 220 } else { 60 })
      rough <- approx(f$V1, f$V2, sc$depth, rule = 2)$y
      nd <- data.frame(depth = range(sc$depth), age_kyr = c(0, 1))
      cand_one <- function(m) {
        fit <- ctrack(sc, 405, nd, center = pmin(pmax(rough * m, 2.2), max(sc$period) / 1.05), sigma = 0.25, win = 1.4, tau = 0.03, constrain = FALSE, verbose = FALSE)
        mp <- fit$mean_period
        sup <- path_rel_support(sc, sc$depth, mp)
        k <- r$depth >= min(sc$depth) & r$depth <= max(sc$depth) & is.finite(r$value)
        tt <- tf(sc$depth, mp)
        s <- spec(approx(sc$depth, tt, r$depth[k])$y, r$value[k], hi = if (sg == 1) { 2500 } else { 1200 })
        pt <- peak_test(s, BAND, MINR)
        pp <- peak_test(s, c(16, 24), MINR)
        list(m = m, fit = fit, mp = mp, sup = sup, p405 = pt, prec = pp, dur = max(tt))
      }
      cand_m <- c(0.8, 1, 1.25)
      cand <- vector("list", length(cand_m))
      for (ic in seq_along(cand_m)) {
        cand[ic] <- list(cand_one(cand_m[ic]))
      }
      ok <- logical(length(cand))
      for (ic in seq_along(cand)) {
        ok[ic] <- cand[[ic]]$p405[["pass"]] == 1
      }
      if (any(ok)) {
        iok <- which(ok)
        sup_ok <- numeric(length(iok))
        for (ic in seq_along(iok)) {
          sup_ok[ic] <- cand[[iok[ic]]][["sup"]]
        }
        best <- which(ok)[which.max(sup_ok)]
      } else {
        rat <- numeric(length(cand))
        for (ic in seq_along(cand)) {
          rat[ic] <- ifelse(is.na(cand[[ic]]$p405[["ratio"]]), 0, cand[[ic]]$p405[["ratio"]])
        }
        best <- which.max(rat)
      }
      b <- cand[[best]]
      # centring: rescale the path by (peak period / 405) and re-track in a narrow window around it until the peak is within 3 % of 405 kyr
      k <- r$depth >= min(sc$depth) & r$depth <= max(sc$depth) & is.finite(r$value)
      iters <- 0
      while (!is.na(b$p405[["period"]]) && abs(b$p405[["period"]] / 405 - 1) > 0.03 && iters < 4) {
        iters <- iters + 1
        cen <- b$mp * b$p405[["period"]] / 405
        fit <- ctrack(sc, 405, nd, center = pmin(pmax(cen, 2.2), max(sc$period) / 1.05), sigma = 0.12, win = 1.2, tau = 0.03, constrain = FALSE, verbose = FALSE)
        mp <- fit$mean_period
        tt <- tf(sc$depth, mp)
        s <- spec(approx(sc$depth, tt, r$depth[k])$y, r$value[k], hi = if (sg == 1) { 2500 } else { 1200 })
        b <- list(m = b$m, fit = fit, mp = mp, sup = path_rel_support(sc, sc$depth, mp), p405 = peak_test(s, BAND, MINR), prec = peak_test(s, c(16, 24), MINR), dur = max(tt))
      }
      ok <- ok | (!is.na(b$p405[["pass"]]) & b$p405[["pass"]] == 1)
      cand_txt <- character(length(cand))
      for (ic in seq_along(cand)) {
        cand_txt[ic] <- sprintf("x%.2f: %s(%s)", cand[[ic]]$m, cand[[ic]]$p405[["period"]], cand[[ic]]$p405[["ratio"]])
      }
      res[[length(res) + 1]] <- data.frame(segment = sg, proxy = nm, centre_factor = b$m, centring_iter = iters, path_support = round(b$sup, 3), floating_dur_kyr = round(b$dur),
          p405_period = b$p405[["period"]], p405_ratio = b$p405[["ratio"]], pass405 = !is.na(b$p405[["pass"]]) && b$p405[["pass"]] == 1, prec_period = b$prec[["period"]], prec_ratio = b$prec[["ratio"]],
          cand = paste(cand_txt, collapse = "; "))
      P <- ctrack_sample(b$fit, 1000, 11 + sg)
      saveRDS(list(depth = sc$depth, P = P, mean = b$mp, rough = rough, proxy = nm, segment = sg, pass = !is.na(b$p405[["pass"]]) && b$p405[["pass"]] == 1), file.path(OUT, sprintf("track_%d_%s.rds", sg, own[[nm]])))
      cat(sprintf("seg %d %-10s factor %.2f  405 peak %s (ratio %s)  pass=%s  prec %s (%s)\n", sg, nm, b$m, b$p405[["period"]], b$p405[["ratio"]], b$p405[["pass"]] == 1, b$prec[["period"]], b$prec[["ratio"]]))
    }
  }
  R <- do.call(rbind, res)
  write.csv(R, file.path(OUT, "retrack_auto_summary.csv"), row.names = FALSE)
  # combine passing proxies into new input tracks (retrack format: list(summary[depth, mean_freq, sd], period matrix))
  for (sg in 1:2) {
    pp <- R$proxy[R$segment == sg & R$pass405]
    if (!length(pp)) {
      cat("segment", sg, ": no passing proxy\n")
      next
    }
    tr <- vector("list", length(pp))
    for (it in seq_along(pp)) {
      tr[it] <- list(readRDS(file.path(OUT, sprintf("track_%d_%s.rds", sg, own[[pp[it]]]))))
    }
    zmin <- numeric(length(tr))
    zmax <- numeric(length(tr))
    for (it in seq_along(tr)) {
      zmin[it] <- min(tr[[it]]$depth)
      zmax[it] <- max(tr[[it]]$depth)
    }
    zg <- seq(max(zmin), min(zmax), by = 0.05)
    set.seed(5)
    src_i <- sample(rep(seq_along(tr), length.out = 1000))
    Pm <- matrix(NA_real_, length(zg), 1000)
    for (jm in seq_len(1000)) {
      xt <- tr[[src_i[jm]]]
      Pm[, jm] <- approx(xt$depth, xt$P[, sample.int(ncol(xt$P), 1)], zg, rule = 2)$y
    }
    fq <- 1 / Pm
    sdq <- numeric(nrow(fq))
    for (iq in seq_len(nrow(fq))) {
      sdq[iq] <- sd(fq[iq, ])
    }
    summ <- cbind(depth = zg, mean_freq = rowMeans(fq), sd = sdq)
    saveRDS(list(summ, Pm), sprintf("retrack_auto_%d.rds", sg))
    cat(sprintf("segment %d: new input track from %s (%d-m grid points)\n", sg, paste(pp, collapse = ", "), length(zg)))
  }
  print(R[, 1:11], row.names = FALSE)

  invisible(TRUE)
}
# 2.2 consensus track ####
# combine the centred proxy tracks into new input tracks, with a data-only consensus filter
# step 1b: consensus input tracks retrack_auto_1/2.rds
step_retrack_combine <- function(args = character(0)) {
  OUT <- "retrack_auto"
  MIN_SUP <- as.numeric(Sys.getenv("RA_MINSUP", "0.40"))
  R <- read.csv(file.path(OUT, "retrack_auto_summary.csv"))
  own <- c("Ti/Al" = "Ti_Al", "Si/Al" = "Si_Al", "log(Si/Ca)" = "Si_Ca", "log(Al/K)" = "Al_K", "log(Ti/K)" = "Ti_K", "Rb/Al" = "Rb_Al", "Ca" = "Ca", "Gr" = "Gr")
  R$consensus <- NA
  for (sg in 1:2) {
    i <- which(R$segment == sg & R$pass405)
    med <- median(R$floating_dur_kyr[i])
    R$consensus[R$segment == sg] <- abs(R$floating_dur_kyr[R$segment == sg] / med - 1) <= 0.25 &
      R$pass405[R$segment == sg] & R$path_support[R$segment == sg] >= MIN_SUP
    pp <- R$proxy[R$segment == sg & R$consensus]
    tr <- vector("list", length(pp))
    for (it in seq_along(pp)) {
      tr[it] <- list(readRDS(file.path(OUT, sprintf("track_%d_%s.rds", sg, own[[pp[it]]]))))
    }
    zg <- if (sg == 1) { seq(0, 271.7, by = 0.05) } else { seq(271.7, 318, by = 0.05) }   # full segment: tracks extended to the segment ends (constant period beyond the scalogram edge)
    set.seed(5)   # each realisation = geometric mean of one Monte Carlo path from every consensus proxy (multi-proxy mean track)
    Pm <- matrix(NA_real_, length(zg), 1000)
    for (jm in seq_len(1000)) {
      lg_m <- matrix(NA_real_, length(zg), length(tr))
      for (it in seq_along(tr)) {
        xt <- tr[[it]]
        lg_m[, it] <- log(approx(xt$depth, xt$P[, sample.int(ncol(xt$P), 1)], zg, rule = 2)$y)
      }
      Pm[, jm] <- exp(rowMeans(lg_m))
    }
    fq <- 1 / Pm
    sdq <- numeric(nrow(fq))
    for (iq in seq_len(nrow(fq))) {
      sdq[iq] <- sd(fq[iq, ])
    }
    saveRDS(list(cbind(depth = zg, mean_freq = rowMeans(fq), sd = sdq), Pm), sprintf("retrack_auto_%d.rds", sg))
    cat(sprintf("segment %d: median floating span %.0f kyr (min path_support %.2f); input track from %s\n", sg, med, MIN_SUP, paste(pp, collapse = ", ")))
  }
  write.csv(R, file.path(OUT, "retrack_auto_summary.csv"), row.names = FALSE)
  print(R[, c("segment", "proxy", "path_support", "floating_dur_kyr", "p405_period", "p405_ratio", "pass405", "consensus")], row.names = FALSE)

  invisible(TRUE)
}
# 2.2b 405-kyr input track: completed_series + facies-isolated log-period astrochron::noLow per proxy, geometric mean with uncertainty ####
# Above the 271.7 m hiatus (Segment 1), the sharp Hangvar Limestone -> Slite Marl reef-to-marl contact (230.72 m) jumps in
# 405-kyr wavelength from ~30 m (Hogklint-Hangvar) to ~11 m (lower Slite Marl). To prevent Morlet (omega = 8) wavelet leakage
# and LOESS smoothing from smearing the 30-m Hangvar wavelength into the basal Slite Marl (zero U-Pb inputs used), the
# Slite-Frojel marl scalogram (135.50-230.72 m) is computed in isolation, guided in its lower COI shadow (198-230.72 m, cosine
# taper 186-198 m) by its COI-valid short-eccentricity ridge (1.8-6.8 m) scaled by the Slite eccentricity ratio, blended smoothly
# across the flat 142-154 m plateau into the upper sequence, and smoothed in log-period space separately above and below 230.72 m
# (preventing linear-metre LOESS endpoint undershoot across the Mulde-Frojel ramp). Segment 2 (271.7-318 m) is uniform marl.
step_retrack_cs_nolow <- function(nsim = 1000, dz = 0.05, smooth = 0.1) {
  HD <- 271.7
  REF <- 318
  Z_TOP_MARL <- 135.50
  Z_BOT_MARL <- 230.72
  dir.create("retrack_cs", showWarnings = FALSE)
  own <- c("Ti/Al" = "Ti_Al", "Si/Al" = "Si_Al", "log(Si/Ca)" = "Si_Ca", "log(Al/K)" = "Al_K", "log(Ti/K)" = "Ti_K", "Rb/Al" = "Rb_Al", "Ca" = "Ca", "Gr" = "Gr")
  R <- read.csv("retrack_auto/retrack_auto_summary.csv")
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  sdf <- morlet_sd_fraction(8)
  out <- list()

  scalo_seg <- function(df, lo_p, hi_p, dz_s = 0.1) {
    d <- df$depth
    v <- as.numeric(stats::residuals(stats::lm(df$value ~ d)))
    w <- WaverideR::analyze_wavelet(cbind(d, v), dj = 1 / 40, lowerPeriod = lo_p, upperPeriod = hi_p, verbose = FALSE, omega_nr = 8)
    zg <- seq(ceiling(min(d) * 10) / 10, floor(max(d) * 10) / 10, by = dz_s)
    tp <- t(w$Power)
    S <- sapply(seq_len(ncol(tp)), function(jp) approx(w$axis.1, tp[, jp], zg, rule = 2, ties = mean)$y)
    list(w = w, depth = zg, period = w$Period, S = S, coi = 2^approx(w$coi.1, w$coi.2, zg, rule = 2, ties = mean)$y)
  }

  for (sg in 1:2) {
    pp <- R$proxy[R$segment == sg & R$consensus]
    zr <- if (sg == 1) { c(0, HD) } else { c(HD, REF) }
    x <- seq(zr[1], zr[2], by = dz)
    file.copy(sprintf("retrack_auto_%d.rds", sg), sprintf("retrack_hmm_%d.rds", sg), overwrite = TRUE)
    rt <- readRDS(sprintf("retrack_hmm_%d.rds", sg))
    guide <- cbind(x, approx(rt[[1]][, 1], exp(rowMeans(log(rt[[2]]))), x, rule = 2)$y)

    if (sg == 1) {
      cv_list <- vector("list", length(pp))
      sm_full_list <- vector("list", length(pp))
      names(cv_list) <- names(sm_full_list) <- pp
      for (it in seq_along(pp)) {
        nm <- pp[it]
        r <- recs[[nm]]
        k <- is.finite(r$value) & r$depth >= zr[1] - 1 & r$depth <= zr[2] + 1
        v <- approx(r$depth[k], r$value[k], x, rule = 2)$y
        v <- as.numeric(stats::residuals(stats::lm(v ~ x)))
        w <- WaverideR::analyze_wavelet(cbind(x, v), dj = 1 / 40, lowerPeriod = 2, upperPeriod = 220, verbose = FALSE, omega_nr = 8)
        cs <- WaverideR::completed_series(scalogram = w, tracked_curve = guide, period_up = 1.2, period_down = 0.8, extrapolate = TRUE, genplot = FALSE)
        cv <- approx(cs[, 1], cs[, 2], x, rule = 2)$y
        cv_list[[nm]] <- cv
        sm_full_list[[nm]] <- exp(astrochron::noLow(data.frame(x, log(cv)), smooth = smooth, output = 2, genplot = FALSE, verbose = FALSE)[, 2])
      }
      guide_pos_m <- exp(rowMeans(log(do.call(cbind, sm_full_list))))
      k_above_sli <- x <= Z_BOT_MARL
      k_below_sli <- x > Z_BOT_MARL
      z_a <- x[k_above_sli]
      w_full <- ifelse(z_a <= 142, 1.0,
                ifelse(z_a >= 154, 0.0, 0.5 * (1 + cos(pi * (z_a - 142) / 12))))

      trk_l <- vector("list", length(pp))
      for (it in seq_along(pp)) {
        nm <- pp[it]
        r <- recs[[nm]]
        df_m <- r[is.finite(r$value) & r$depth >= Z_TOP_MARL & r$depth <= Z_BOT_MARL, ]
        sc405 <- scalo_seg(df_m, lo_p = 7.5, hi_p = 26.0, dz_s = 0.1)
        sc100 <- scalo_seg(df_m, lo_p = 1.8, hi_p = 6.8,  dz_s = 0.1)
        nd_d  <- data.frame(depth = range(sc100$depth), age_kyr = c(0, 1))
        g_sub <- cbind(sc405$depth, approx(x, guide_pos_m, sc405$depth, rule = 2)$y)
        cs405 <- WaverideR::completed_series(scalogram = sc405$w, tracked_curve = g_sub, period_up = 1.25, period_down = 0.75, extrapolate = TRUE, genplot = FALSE)
        p405_cs <- approx(cs405[, 1], cs405[, 2], sc405$depth, rule = 2, ties = mean)$y
        fit100 <- ctrack(sc100, 105, nd_d, center = rep(3.2, length(sc100$depth)), sigma = 0.45, win = 1.85, tau = 0.04, constrain = FALSE, verbose = FALSE)
        p100_on_405 <- approx(sc100$depth, fit100$mean_period, sc405$depth, rule = 2)$y
        in_safe <- sc405$depth >= 155 & sc405$depth <= 188
        emp_rat <- median(p405_cs[in_safe] / p100_on_405[in_safe], na.rm = TRUE)
        if (!is.finite(emp_rat) || emp_rat < 3.5 || emp_rat > 4.2) emp_rat <- 3.85
        rat_use <- 0.5 * (emp_rat + 3.85)
        w_405 <- ifelse(sc405$depth <= 186, 1.0,
                 ifelse(sc405$depth >= 198, 0.0, 0.5 * (1 + cos(pi * (sc405$depth - 186) / 12))))
        p_marl_raw  <- exp(w_405 * log(p405_cs) + (1 - w_405) * log(rat_use * p100_on_405))
        p_marl_on_x <- approx(sc405$depth, p_marl_raw, z_a, rule = 2, ties = mean)$y
        cv <- cv_list[[nm]]
        log_comb_above <- w_full * log(cv[k_above_sli]) + (1 - w_full) * log(p_marl_on_x)
        p_above_sm <- exp(astrochron::noLow(data.frame(z_a, log_comb_above), smooth = smooth, output = 2, genplot = FALSE, verbose = FALSE)[, 2])
        p_below_sm <- exp(astrochron::noLow(data.frame(x[k_below_sli], log(cv[k_below_sli])), smooth = 0.35, output = 2, genplot = FALSE, verbose = FALSE)[, 2])
        s_unsm <- c(p_above_sm, p_below_sm)
        saveRDS(list(depth = x, mean = s_unsm, completed = cv), file.path("retrack_cs", sprintf("track_%d_%s.rds", sg, own[[nm]])))
        trk_l[[it]] <- s_unsm
      }
      trk <- matrix(NA_real_, length(x), length(pp), dimnames = list(NULL, pp))
      for (it in seq_along(pp)) trk[, it] <- trk_l[[it]]
      L <- log(trk)
      n <- ncol(L)
      cn <- exp(rowMeans(L))
      set.seed(1337)
      W <- matrix(stats::rexp(n * nsim), n)
      W <- sweep(W, 2, colSums(W), "/")
      draw_p_cyc <- function(zs, per_m) {
        uc <- c(0, cumsum(diff(zs) / ((per_m[-1] + per_m[-length(per_m)]) / 2)))
        nds <- seq(-1, ceiling(max(uc)) + 1, by = 1)
        stats::spline(nds, stats::rnorm(length(nds), 0, sdf / sqrt(n)), xout = uc)$y
      }
      Pm <- matrix(NA_real_, length(x), nsim)
      for (jm in seq_len(nsim)) {
        Pm[, jm] <- exp(L %*% W[, jm] + c(draw_p_cyc(x[k_above_sli], cn[k_above_sli]), draw_p_cyc(x[k_below_sli], cn[k_below_sli])))
      }
    } else {
      set.seed(1337)
      trk_one <- function(nm) {
        r <- recs[[nm]]
        k <- is.finite(r$value) & r$depth >= zr[1] - 1 & r$depth <= zr[2] + 1
        v <- approx(r$depth[k], r$value[k], x, rule = 2)$y
        v <- as.numeric(stats::residuals(stats::lm(v ~ x)))
        w <- WaverideR::analyze_wavelet(cbind(x, v), dj = 1 / 40, lowerPeriod = 2, upperPeriod = 60, verbose = FALSE, omega_nr = 8)
        cs <- WaverideR::completed_series(scalogram = w, tracked_curve = guide, period_up = 1.2, period_down = 0.8, extrapolate = TRUE, genplot = FALSE)
        cv <- approx(cs[, 1], cs[, 2], x, rule = 2)$y
        s <- astrochron::noLow(data.frame(x, cv), smooth = smooth, output = 2, genplot = FALSE, verbose = FALSE)[, 2]
        saveRDS(list(depth = x, mean = s, completed = cv), file.path("retrack_cs", sprintf("track_%d_%s.rds", sg, own[[nm]])))
        s
      }
      trk_l <- vector("list", length(pp))
      for (it in seq_along(pp)) trk_l[[it]] <- trk_one(pp[it])
      trk <- matrix(NA_real_, length(trk_l[[1]]), length(pp), dimnames = list(NULL, pp))
      for (it in seq_along(pp)) trk[, it] <- trk_l[[it]]
      L <- log(trk)
      n <- ncol(L)
      cn <- exp(rowMeans(L))
      W <- matrix(stats::rexp(n * nsim), n)
      W <- sweep(W, 2, colSums(W), "/")
      Lc <- median(cn)
      nodes <- seq(zr[1] - Lc, zr[2] + Lc, by = Lc)
      Pm <- matrix(NA_real_, length(x), nsim)
      for (jm in seq_len(nsim)) {
        Pm[, jm] <- exp(L %*% W[, jm] + stats::spline(nodes, stats::rnorm(length(nodes), 0, sdf / sqrt(n)), xout = x)$y)
      }
    }

    fq <- 1 / Pm
    sdq <- apply(fq, 1, sd)
    saveRDS(list(cbind(depth = x, mean_freq = rowMeans(fq), sd = sdq), Pm), sprintf("retrack_auto_%d.rds", sg))
    dur <- function(per) sum(diff(x) * 405 / ((per[-1] + per[-length(per)]) / 2))
    dd <- apply(Pm, 2, dur)
    pdur <- apply(trk, 2, dur)
    names(pdur) <- colnames(trk)
    out[[sg]] <- data.frame(segment = sg, proxies = paste(pp, collapse = ", "), guide_dur_kyr = round(dur(guide[, 2])),
        proxy_dur_kyr = paste(round(pdur), collapse = "/"), geomean_dur_kyr = round(dur(cn)), ens_dur_mean = round(mean(dd)), ens_dur_sd = round(sd(dd)))
    print(out[[sg]], row.names = FALSE)
  }
  write.csv(do.call(rbind, out), "retrack_cs/retrack_cs_summary.csv", row.names = FALSE)
  invisible(TRUE)
}
# 2.3 proxy screening ####
# screen_proxies.R -- each raw proxy converted to floating time with the WaverideR 405-kyr track (both segments)
# must show (i) a 405-kyr peak (365-445 kyr) and (ii) a precession peak (16-24 kyr) in its average wavelet spectrum
# (inside the cone of influence), each exceeding the local background (running median over +/- 1 octave) by >= 10 %.
# Writes proxy_screening.csv (flag per proxy and segment) used to skip failing proxies downstream.
# step 2: proxy screening (405-kyr peak per proxy and segment)
step_screen_proxies <- function(args = character(0)) {
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  HD <- 271.7
  REF <- 318
  tf <- function(z, th) c(0, cumsum(diff(z) * 405 / ((th[-1] + th[-length(th)]) / 2)))
  spec <- function(t, v, lo = 5, hi) {
    o <- order(t)
    t <- t[o]
    v <- v[o]
    k <- !duplicated(t)
    t <- t[k]
    v <- v[k]
    g <- seq(ceiling(min(t)), floor(max(t)), by = 1)
    y <- approx(t, v, g)$y
    y <- residuals(lm(y ~ g))
    y <- y / sd(y)
    w <- analyze_wavelet(cbind(g, y), dj = 1 / 60, lowerPeriod = lo, upperPeriod = hi, verbose = FALSE, omega_nr = 8)
    coi <- approx(w$coi.1, w$coi.2, g, rule = 2)$y
    ins <- outer(log2(w$Period), rep(1, length(g))) <= matrix(rep(coi, each = length(w$Period)), length(w$Period))
    m <- rowSums(w$Power * ins) / pmax(rowSums(ins), 1)
    m[rowSums(ins) < 30] <- NA
    list(P = w$Period, pow = m)
  }
  peak_test <- function(s, band, minratio = 1.1) {
    lp <- log2(s$P)
    ok <- is.finite(s$pow)
    bg <- vector("list", length(lp))
    for (ib in seq_along(lp)) {
      kb <- abs(lp - lp[ib]) <= 1 & ok
      if (sum(kb) < 5) {
        bg[ib] <- list(NA)
      } else {
        bg[ib] <- list(median(s$pow[kb]))
      }
    }
    bg <- unlist(bg, recursive = FALSE)
    k <- which(s$P >= band[1] & s$P <= band[2] & ok)
    loc <- k[k > 1 & k < length(s$pow)]
    loc <- loc[s$pow[loc] >= s$pow[loc - 1] & s$pow[loc] >= s$pow[loc + 1]]
    if (!length(loc)) {
      return(c(period = NA, ratio = NA, pass = 0))
    }
    i <- loc[which.max(s$pow[loc] / bg[loc])]
    c(period = round(s$P[i]), ratio = round(s$pow[i] / bg[i], 2), pass = as.numeric(s$pow[i] / bg[i] >= minratio))
  }
  MODE <- Sys.getenv("SCREEN_MODE", "mean")
  MINR <- as.numeric(Sys.getenv("SCREEN_MINR", "1.1"))
  UP <- WT_TRACK_DIR
  own <- c("Ti/Al" = "Ti_Al", "Si/Al" = "Si_Al", "log(Si/Ca)" = "Si_Ca", "log(Al/K)" = "Al_K", "log(Ti/K)" = "Ti_K", "Rb/Al" = "Rb_Al", "Ca" = "Ca", "Gr" = "Gr")
  res <- list()
  SP <- list()
  for (sg in 1:2) {
    rt <- readRDS(sprintf(Sys.getenv("SCREEN_TRACK", "retrack_%d.rds"), sg))
    z <- rt[[1]][, 1]
    tt <- tf(z, rowMeans(rt[[2]]))
    for (nm in names(recs)) {
      if (MODE == "own") {
        f <- read.csv(grep(paste0("(^|[-/])", own[[nm]], "_", sg, "_wt_track\\.csv$"), list.files(UP, full.names = TRUE), value = TRUE)[1])
        f <- f[is.finite(f$V2), ]
        z <- f$V1
        tt <- tf(z, f$V2)
      }
      r <- recs[[nm]]
      k <- r$depth >= min(z) & r$depth <= max(z) & is.finite(r$value)
      t <- approx(z, tt, r$depth[k])$y
      s <- spec(t, r$value[k], hi = if (sg == 1) { 2500 } else { 1200 })
      SP[[paste(sg, nm)]] <- s
      a <- peak_test(s, c(325, 485), MINR)
      b <- peak_test(s, c(16, 24), MINR)
      res[[length(res) + 1]] <- data.frame(segment = ifelse(sg == 1, "0-271.7 m", "271.7-318 m"), proxy = nm, floating_dur_kyr = round(max(tt)),
          p405_period = a[["period"]], p405_ratio = a[["ratio"]], p405_pass = a[["pass"]] == 1, prec_period = b[["period"]], prec_ratio = b[["ratio"]], prec_pass = b[["pass"]] == 1)
    }
  }
  R <- do.call(rbind, res)
  R$keep <- R$p405_pass
  R$flag <- ifelse(R$keep, "", paste0(ifelse(R$p405_pass, "", "no 405-kyr peak; "), ifelse(R$prec_pass, "", "no precession peak")))
  options(width = 200)
  print(R, row.names = FALSE)
  write.csv(R, sprintf("proxy_screening_%s_%s_%g.csv", MODE, gsub("[^a-z]", "", Sys.getenv("SCREEN_TRACK", "retrack")), MINR), row.names = FALSE)
  cat("\nkept above hiatus:", paste(R$proxy[R$keep & R$segment == "0-271.7 m"], collapse = ", "), "\nkept below hiatus:", paste(R$proxy[R$keep & R$segment == "271.7-318 m"], collapse = ", "), "\n")

  invisible(TRUE)
}
# 2.4 joint model ####
# joint_model.R -- joint Bayesian age model for the Altajme core (test version)
# Dates: grain-based Bayesian eruption ages (Keller et al. 2018 approach; flat priors,
#        crystallisation duration marginalised) for 7 beds (Djupvik excluded); sample
#        position uncertainty +/- 0.5 m.
# Cycles: floating time from the WaverideR 405-kyr track ensemble (retrack_1/2 MC draws),
#        one stretch factor s_j per inter-date interval, log s_j ~ N(0, tau_j^2 + tau0^2),
#        tau_j = spread between the individual proxy tracks for that interval (data only),
#        tau0 = common extra slack (hyperparameter, half-normal prior sd 0.3).
# Hiatus: 296 +/- 61 kyr (2 sd) prior.
# Sampler: Metropolis-within-Gibbs over anchor age, log s, log tau0, hiatus, positions and the
#        track draw (discrete). Astronomical fit (AM r_int, r_am and relative 405-kyr peak
#        height) enters afterwards by importance weighting of the posterior draws
#        (TimeOpt-MCMC-style pseudo-likelihood exp(lambda * score)).
# Usage: Rscript joint_model.R [N_TRACKS] [N_ITER] [OUT_DIR]

# step 3: joint model with astroMCBchron() version 3 (gamma bridge, slack prior from the leave-one-out predictions); args = c(N_TRACKS, N_ITER, OUT_DIR[, LOO_ITER])
# Writes the same files as version 1 (joint_post.rds, joint_age_depth.csv, joint_loo.csv), so that all downstream steps
# are unchanged. With JM_FIT = <file.rds> a saved astroMCBchron() fit is used instead of running the model.
# U-Pb dates of the joint model: weighted means of Cramer et al. (2026, Table 1), 1 sd = 2 sd / 2, with MSWD
.jm_dates <- function() {
  data.frame(id = c("ALT_56.85_Djupvik", "ALT_62.83", "ALT_134.00_Grotlingbo", "ALT_194.28", "ALT_230.07", "ALT_268.30", "ALT_280.75_Ireviken", "ALT_313.13"),
      position = UPB_CORE_DEPTH, age = c(427.01, 426.90, 427.42, 428.94, 430.24, 430.81, 431.44, 432.49),
      sd = c(0.26, 0.13, 0.07, 0.06, 0.09, 0.20, 0.08, 0.09) / 2, mswd = c(0.30, 2.18, 0.85, 0.28, 0.07, 0.38, 0.11, 0.88), thickness = 0.005)
}
# inputs of the joint model: the two 405-kyr track ensembles, the per-proxy tracks, the hiatus prior, and the stretch-prior
# widths (tau) and within-interval spread (eps) from the proxy tracks; tau is computed from the proxies present in both
# segments for the seven dates below the Djupvik date, and the interval above that date (56.85-62.83 m) gets the value of its neighbour
.jm_inputs <- function(U, HD, PP) {
  tracks <- list(readRDS(sprintf(Sys.getenv("JM_TRACK", "retrack_auto_%d.rds"), 1)), readRDS(sprintf(Sys.getenv("JM_TRACK", "retrack_auto_%d.rds"), 2)))
  rs <- read.csv("retrack_auto/retrack_auto_summary.csv")
  rs <- rs[rs$consensus, ]
  own <- c("Ti/Al" = "Ti_Al", "Si/Al" = "Si_Al", "log(Si/Ca)" = "Si_Ca", "log(Al/K)" = "Al_K", "log(Ti/K)" = "Ti_K", "Rb/Al" = "Rb_Al", "Ca" = "Ca", "Gr" = "Gr")
  pt_all <- vector("list", 2)
  for (sg in 1:2) {
    nm <- rs$proxy[rs$segment == sg]
    pt_sg <- vector("list", length(nm))
    for (.i in seq_along(nm)) {
      p <- nm[[.i]]
      x <- readRDS(sprintf("%s/track_%d_%s.rds", Sys.getenv("JM_PROXYDIR", "retrack_cs"), sg, own[[p]]))
      pt_sg[[.i]] <- cbind(x$depth, x$mean)
    }
    pt_all[[sg]] <- setNames(pt_sg, nm)
  }
  both <- intersect(names(pt_all[[1]]), names(pt_all[[2]]))
  pt_tau <- vector("list", length(pt_all))
  for (.i in seq_along(pt_all)) {
    pt_tau[[.i]] <- pt_all[[.i]][both]
  }
  HI <- data.frame(position = HD, mean = 296, sd = 30.5)
  u7 <- U[-1, c("id", "position", "age", "sd", "thickness")]
  tau <- astroMCBchron(u7, tracks, hiatuses = HI, proxy_tracks = pt_tau, n_iter = 10, loo = FALSE, tau0_sd = 0.03, date_model = "gaussian", verbose = FALSE, predict_positions = PP)$tau
  eps <- astroMCBchron(u7, tracks, hiatuses = HI, proxy_tracks = pt_all, n_iter = 10, loo = FALSE, tau0_sd = 0.03, date_model = "gaussian", verbose = FALSE, predict_positions = PP)$eps
  list(tracks = tracks, pt_all = pt_all, HI = HI, tau = tau, eps = eps)
}

# Segment specifications for post-posterior orbital importance weighting and surrogate controls (orbital_safeguards.R)
.jm_orbital_specs <- function(xrf_file = "Altajme_XRF_ash_removed.csv") {
  xrf <- read.csv(xrf_file)
  if ("point_class" %in% names(xrf)) {
    xrf <- xrf[xrf$point_class %in% c("ok", "flagged_ok"), ]
  }
  xrf <- xrf[order(xrf$depth_m), ]
  xrf$log_Si_Ca <- log(pmax(xrf$Si_ppm, 1) / pmax(xrf$Ca_ppm, 1))
  xrf$Ti_Al     <- pmax(xrf$Ti_ppm, 0.1) / pmax(xrf$Al_ppm, 1)
  prep_seg <- function(zmin, zmax, vec_col) {
    sub <- xrf[xrf$depth_m >= zmin & xrf$depth_m <= zmax, ]
    val <- sub[[vec_col]]
    ok <- is.finite(val)
    g1 <- seq(zmin, zmax, 0.01)
    v1 <- approx(sub$depth_m[ok], val[ok], g1, rule = 2, ties = mean)$y
    v1 <- as.numeric(stats::filter(v1, rep(1 / 15, 15), sides = 2))
    na_i <- is.na(v1)
    v1[na_i] <- approx(g1[!na_i], v1[!na_i], g1[na_i], rule = 2)$y
    g5 <- seq(zmin, zmax, 0.05)
    list(z = g5, v = approx(g1, v1, g5, rule = 2)$y)
  }
  s1_sica    <- prep_seg(1.0,   271.5, "log_Si_Ca")
  s1_ca      <- prep_seg(1.0,   271.5, "Ca_ppm")
  s1_slite_t <- prep_seg(135.5, 230.7, "Ti_Al")
  s1_marl_ca <- prep_seg(135.5, 230.7, "Ca_ppm")
  s2_ca      <- prep_seg(271.9, 317.8, "Ca_ppm")
  list(
    list(name = "Seg1_Whole_405_AM", z = s1_ca$z, v_405 = s1_sica$v, v_am = s1_ca$v,
         grid_mask = function(zg) zg <= 271.7, polarity = 1, eval_100_405 = TRUE, eval_prec = FALSE, weight_405 = TRUE),
    list(name = "Slite_Marl_405", z = s1_slite_t$z, v_405 = s1_slite_t$v, v_am = NULL,
         grid_mask = function(zg) zg <= 271.7, polarity = 1, eval_100_405 = FALSE, eval_prec = FALSE, weight_405 = TRUE),
    list(name = "Slite_Marl_PrecAM", z = s1_marl_ca$z, v_405 = NULL, v_am = s1_marl_ca$v,
         grid_mask = function(zg) zg <= 271.7, polarity = 1, eval_100_405 = FALSE, eval_prec = TRUE, weight_405 = FALSE),
    list(name = "Visby_PrecAM", z = s2_ca$z, v_405 = NULL, v_am = s2_ca$v,
         grid_mask = function(zg) zg > 271.7, polarity = 1, eval_100_405 = FALSE, eval_prec = TRUE, weight_405 = FALSE)
  )
}

# step 3b: orbital importance weighting comparisons (none vs AM-only vs AM+405), uninformative-hiatus contraction check,
# and 2000-surrogate (1000 AR(1) + 1000 phase-randomised) non-circularity control
step_astro_weighting <- function(args = character(0)) {
  OUT <- if (length(args) >= 1) { args[1] } else { "joint_v8" }
  HD <- 271.7
  REF <- 318
  for (fl in c("modBchron.R", "astroMCBchron.R", "upb_grain_loglik.R", "orbital_safeguards.R")) {
    if (file.exists(file.path(AMC_FILE, fl))) source(file.path(AMC_FILE, fl))
  }
  U <- .jm_dates()
  beds <- U$position
  fit_unw <- if (file.exists(file.path(OUT, "astroMCBchron_gp_unweighted.rds"))) {
    readRDS(file.path(OUT, "astroMCBchron_gp_unweighted.rds"))$fit
  } else {
    readRDS(file.path(OUT, "astroMCBchron_fit.rds"))$fit
  }
  specs <- .jm_orbital_specs("Altajme_XRF_ash_removed.csv")
  n_ev <- if (QUICK_TEST) 50L else min(800L, ncol(fit_unw$model))

  f_none  <- amc_apply_orbital_weighting(fit_unw, specs, mode = "none",   n_eval = n_ev, seed = 2026L)
  f_am    <- amc_apply_orbital_weighting(fit_unw, specs, mode = "am",     am_scale = 2.5, n_eval = n_ev, seed = 2026L)
  f_am405 <- amc_apply_orbital_weighting(fit_unw, specs, mode = "am_405", am_scale = 2.5, f405_rel_sd = 0.045, n_eval = n_ev, seed = 2026L)
  saveRDS(list(fit = f_am), file.path(OUT, "astroMCBchron_am_only.rds"))

  res <- data.frame(
    bed = beds,
    age_Ma_unweighted = f_none$dates$posterior,
    age_Ma_am_only = f_am$dates$posterior,
    age_Ma_am_405 = f_am405$dates$posterior,
    ess_am_only = round(f_am$orbital$ess, 1),
    ess_am_405 = round(f_am405$orbital$ess, 1),
    shift_kyr_am_only = round((f_am$dates$posterior - f_none$dates$posterior) * 1000, 1),
    shift_kyr_am_405 = round((f_am405$dates$posterior - f_none$dates$posterior) * 1000, 1)
  )
  write.csv(res, file.path(OUT, "joint_astro_weighting.csv"), row.names = FALSE)
  print(res, row.names = FALSE)

  # Uninformative-hiatus contraction control (300 +/- 1000 kyr 2sd prior vs 296 +/- 61 kyr 2sd prior)
  PP <- seq(0, REF, 0.5)
  I <- .jm_inputs(U, HD, PP)
  fit_uninf <- astroMCBchron(
    U, I$tracks, hiatuses = data.frame(position = HD, mean = 300, sd = 500),
    method = "gp", gp_across_hiatus = "physical_time", gp_dt = 10,
    eps = data.frame(position = PP, eps = I$eps$profile), proxy_tracks = I$pt_all,
    date_model = "mixture", outlier_type = "old", outlier_prior = c(1, 99),
    n_tracks = if (QUICK_TEST) 20L else 500L, max_curves = if (QUICK_TEST) 100L else 1000L,
    loo = TRUE, predict_positions = PP, seed = 41, verbose = FALSE
  )
  hi_sens <- data.frame(
    prior = c("Cyclostratigraphic (296 +/- 61 kyr 2sd)", "Uninformative (300 +/- 1000 kyr 2sd)"),
    posterior_mean_kyr = c(round(mean(f_am405$hiatus[, 1])), round(mean(fit_uninf$hiatus[, 1]))),
    posterior_2sd_kyr  = c(round(2 * sd(f_am405$hiatus[, 1])), round(2 * sd(fit_uninf$hiatus[, 1]))),
    loo_rms_z = c(round(sqrt(mean(f_am405$dates$loo_z^2)), 2), round(sqrt(mean(fit_uninf$dates$loo_z^2)), 2))
  )
  write.csv(hi_sens, file.path(OUT, "joint_hiatus_sensitivity.csv"), row.names = FALSE)
  cat("\n--- Hiatus prior sensitivity (271.7 m) ---\n")
  print(hi_sens, row.names = FALSE)

  # 2000-surrogate (1000 AR(1) + 1000 phase-randomised) non-circularity control on the unweighted mean age model
  n_surr <- if (QUICK_TEST) { 10L } else { 1000L }
  cl_s <- if (!QUICK_TEST) parallel::makeCluster(min(12L, parallel::detectCores())) else NULL
  if (!is.null(cl_s)) {
    amc_dir <- AMC_FILE
    parallel::clusterExport(cl_s, "amc_dir", envir = environment())
    invisible(parallel::clusterEvalQ(cl_s, source(file.path(amc_dir, "orbital_safeguards.R"))))
  }
  surr <- amc_surrogate_test(f_none, specs, n_surr = n_surr, cl_par = cl_s, seed = 8000L)
  if (!is.null(cl_s)) parallel::stopCluster(cl_s)
  surr_sum <- data.frame(
    Z_observed = round(surr$observed["Z_tot"], 3),
    Z_ar1_mean = round(mean(surr$surrogates[, "Z_ar1"]), 3),
    Z_ar1_p95  = round(quantile(surr$surrogates[, "Z_ar1"], 0.95), 3),
    p_ar1      = signif(surr$p_ar1, 3),
    Z_phase_mean = round(mean(surr$surrogates[, "Z_phase"]), 3),
    Z_phase_p95  = round(quantile(surr$surrogates[, "Z_phase"], 0.95), 3),
    p_phase      = signif(surr$p_phase, 3),
    n_surrogates = n_surr
  )
  write.csv(surr_sum, file.path(OUT, "joint_surrogate_summary.csv"), row.names = FALSE)
  cat("\n--- Depth-domain surrogate non-circularity test ---\n")
  print(surr_sum, row.names = FALSE)

  saveRDS(list(orbital_am = f_am$orbital, orbital_am405 = f_am405$orbital, hiatus_sensitivity = hi_sens, surrogates = surr),
          file.path(OUT, "joint_astro.rds"))
  invisible(res)
}

step_joint_model <- function(args = character(0)) {
  NTR <- if (length(args) >= 1) { as.integer(args[1]) } else { 1000 }
  NIT <- if (length(args) >= 2) { as.integer(args[2]) } else { 300000 }
  OUT <- if (length(args) >= 3) { args[3] } else { "joint_v8" }
  dir.create(OUT, showWarnings = FALSE)
  HD <- 271.7
  REF <- 318
  PP <- seq(0, REF, 0.5)
  EV <- c(279.599, 279.601, 271.699, 271.701, 281.52, 284.00, 280.75, 280.72, 297.00, 230.72, 145.50, 144.31, 135.41, 282.05, 185, 50.6,
          109.5, 135.5, 137.5, 142.1, 144.1, 143.5, 243.57, 258.08, 112.5, 111.0, 278, 279.1, 136.9, 279.63, 279.7, 279.4, 279.46)
  PPx <- sort(unique(c(PP, EV, UPB_CORE_DEPTH)))
  for (fl in c("modBchron.R", "astroMCBchron.R", "upb_grain_loglik.R", "orbital_safeguards.R")) {
    if (file.exists(file.path(AMC_FILE, fl))) source(file.path(AMC_FILE, fl))
  }
  U <- .jm_dates()
  fit <- if (nzchar(Sys.getenv("JM_FIT"))) {
    readRDS(Sys.getenv("JM_FIT"))$fit
  } else {
    I <- .jm_inputs(U, HD, PPx)
    cl_gp <- if (!QUICK_TEST) parallel::makeCluster(min(12L, parallel::detectCores())) else NULL
    if (!is.null(cl_gp)) {
      amc_dir <- AMC_FILE
      parallel::clusterExport(cl_gp, "amc_dir", envir = environment())
      invisible(parallel::clusterEvalQ(cl_gp, {
        source(file.path(amc_dir, "modBchron.R"))
        source(file.path(amc_dir, "upb_grain_loglik.R"))
        source(file.path(amc_dir, "astroMCBchron.R"))
      }))
    }
    fit_unw <- astroMCBchron(
      U, I$tracks, hiatuses = I$HI, method = "gp", gp_across_hiatus = "physical_time", gp_dt = 5,
      tau = c(I$tau[1], I$tau), eps = data.frame(position = PPx, eps = I$eps$profile), proxy_tracks = I$pt_all,
      date_model = "mixture", outlier_type = "old", outlier_prior = c(1, 99),
      n_tracks = NTR, max_curves = if (QUICK_TEST) 200L else 4800L, loo = TRUE, predict_positions = PPx,
      bchron = TRUE, bchron_split = FALSE, bchron_args = list(MC = if (QUICK_TEST) 1000L else 10000L, burn = if (QUICK_TEST) 300L else 2000L),
      cl_par = cl_gp, seed = 31, verbose = TRUE
    )
    if (!is.null(cl_gp)) parallel::stopCluster(cl_gp)
    saveRDS(list(fit = fit_unw), file.path(OUT, "astroMCBchron_gp_unweighted.rds"))
    specs <- .jm_orbital_specs("Altajme_XRF_ash_removed.csv")
    amc_apply_orbital_weighting(fit_unw, specs, mode = "am_405", am_scale = 2.5, f405_rel_sd = 0.045,
                                n_eval = if (QUICK_TEST) 50L else 1000L, seed = 2026L)
  }
  saveRDS(list(fit = fit), file.path(OUT, "astroMCBchron_fit.rds"))
  d <- fit$dates
  beds <- d$position
  nd <- if (!is.null(fit$posterior) && length(fit$posterior) > 0L) length(fit$posterior) else ncol(fit$model)
  AG <- fit$model * 1000
  zg <- fit$predictPositions
  if (is.null(d$date_eff)) {
    d$date_eff <- d$date
  }
  if (is.null(d$p_outlier)) {
    d$p_outlier <- NA_real_
  }
  NBS <- max(1L, as.integer(round(ncol(AG) / nd)))
  curve_draw <- rep(seq_len(nd), each = NBS)[seq_len(ncol(AG))]
  AGs <- AG[, seq(1, ncol(AG), by = NBS)[seq_len(nd)], drop = FALSE]
  PA <- matrix(NA_real_, ncol(AGs), length(beds))
  seg_g <- findInterval(zg, HD, left.open = TRUE)
  seg_b <- findInterval(beds, HD, left.open = TRUE)
  for (.b in seq_along(beds)) {
    ug <- seg_g == seg_b[.b]
    for (.j in seq_len(ncol(AGs))) {
      PA[.j, .b] <- approx(zg[ug], AGs[ug, .j], beds[.b], rule = 2)$y
    }
  }
  if (!is.null(colnames(AGs))) {
    rownames(PA) <- colnames(AGs)
  }
  E <- fit$eps$cycles
  if (is.null(E)) {
    I_e <- .jm_inputs(U, HD, PP)
    E <- I_e$eps$cycles
  }
  E <- data.frame(top = pmin(E$top, E$bottom), eps = E$eps)
  P <- list(post = fit$posterior, PA = PA, S = fit$stretch, AG = AG, curve_draw = curve_draw, sd2_rb = fit$summary$sd2_kyr, eps_z = fit$eps$profile, zg = zg,
      tab = d, tau = fit$tau, eps = E, outlier = d$outlier, stage1 = NULL, beds = beds, outlier_prob = fit$outlier_prob, summary = fit$summary,
      bchron = fit$bchron$summary)
  saveRDS(P, file.path(OUT, "joint_post.rds"))
  s <- fit$summary
  sd_AG <- apply(AG, 1, sd)
  write.csv(data.frame(depth = s$position, mean_Ma = s$mean, sd2_kyr = s$sd2_kyr, sd2_kyr_ensemble = 2 * sd_AG,
      `p2.5_Ma` = s$lower, `p97.5_Ma` = s$upper, sd2_tracer_kyr = if (is.null(s$sd2_tracer_kyr)) { NA } else { s$sd2_tracer_kyr }, sd2_total_kyr = if (is.null(s$sd2_total_kyr)) { NA } else { s$sd2_total_kyr }, check.names = FALSE),
      file.path(OUT, "joint_age_depth.csv"), row.names = FALSE)
  write.csv(data.frame(bed = beds, eruption_Ma = round(d$date_eff, 3), loo_pred_Ma = round(d$loo_pred, 3), loo_1sd_kyr = round(d$loo_2sd_kyr / 2), z = round(d$loo_z, 2),
      p_outlier = round(d$p_outlier, 3)), file.path(OUT, "joint_loo.csv"), row.names = FALSE)
  print(fit)
  invisible(fit)
}
# 2.12 d13C rates ####
# altajme_isotopes.R -- d13Ccarb and D13C in numerical time and their rates of
# change, propagated through the astroMCBchron ensemble
# Usage: Rscript altajme_isotopes.R MODEL_DIR [DATA_DIR]
#
# TIME DIRECTION
#   Ages are in kyr BEFORE present (older = larger). Rates are given per kyr of
#   FORWARD time (t_forward = -age), i.e.
#        rate = d(d13C) / d(t_forward) = -d(d13C) / d(age)
#   so the rate is POSITIVE when d13C RISES towards younger strata (rising limb
#   of a positive excursion) and negative on the falling limb. This is checked
#   explicitly (sign test against the depth-domain gradient) and reported.
#
# METHOD (after V5: LOWESS of d13Ccarb, derivative of the smooth curve)
#   For every ensemble curve: sample ages from the curve, linear interpolation
#   to a 1-kyr grid, LOWESS with a window of SMOOTH_KYR (uniform in time),
#   centred finite-difference derivative in forward time. The interval of the
#   hiatus (no sediment) is masked. Curves are then summarised on a common age
#   grid: median, mean, 2 sd and the 2.5-97.5 % range. Event maxima are taken
#   per curve inside the depth window of each event, so their uncertainty
#   includes the age-model uncertainty.
# downstream: d13C rates of change; args = c(MODEL_DIR, DATA_DIR)
step_isotopes <- function(args = character(0)) {
  commandArgs <- function(trailingOnly = TRUE, ...) args   # replaces Rscript command-line arguments
  args <- commandArgs(trailingOnly = TRUE)
  MODEL_DIR <- if (length(args) >= 1) { args[1] } else { "altajme_out" }
  DATA_DIR  <- if (length(args) >= 2) { args[2] } else { "." }
  CODE_DIR  <- Sys.getenv("ALTAJME_CODE", ".")
  SMOOTH_KYR <- as.numeric(Sys.getenv("SMOOTH_KYR", "100"))  # headline rates; 40 kyr (resolves ~100-kyr cycles) in altajme_phase.R
  SENS_KYR <- c(40, 100, 200)

  M <- readRDS(file.path(MODEL_DIR, "altajme_models.rds"))
  REF <- M$ref_depth
  HD <- M$hiatus_depth
  iso <- read_isotopes(file.path(DATA_DIR, "d13c_carb.csv"), file.path(DATA_DIR, Sys.getenv("ISO_FILE", "carbon_isotopes_filtered.csv")))
  carb <- iso$carb[iso$carb$depth <= REF, ]
  org <- iso$org[iso$org$depth <= REF & is.finite(iso$org$D13C), c("depth", "D13C")]

  mod <- M$models$astroMCBchron
  A <- mod$model
  hp <- mod$predictPositions            # ages (kyr) at heights hp, one column per curve
  hH <- REF - HD

  # ages of the samples for one curve; hiatus handled by interpolating on each side
  sample_ages <- function(curve, depth) {
    h <- REF - depth
    out <- numeric(length(h))
    up <- h > hH
    lo <- !up
    out[up] <- approx(hp[hp > hH], curve[hp > hH], h[up], rule = 2)$y
    out[lo] <- approx(hp[hp < hH], curve[hp < hH], h[lo], rule = 2)$y
    out
  }
  hiatus_ages <- function(curve) c(approx(hp[hp > hH], curve[hp > hH], hH, rule = 2)$y,
      approx(hp[hp < hH], curve[hp < hH], hH, rule = 2)$y)

  grid <- seq(floor(min(A) / 5) * 5, ceiling(max(A) / 5) * 5, by = 1)

  # smoothed series + forward-time rate on the common grid for one curve
  smooth_rate <- function(curve, depth, value, win_kyr, mask_ends = TRUE) {
    # LOWESS and rate computed separately below and above the hiatus (no smoothing or interpolation across it),
    # so that the smoothed series reaches the hiatus on both sides; the rate is masked within half a window of every segment end
    a_all <- sample_ages(curve, depth)
    out_s <- out_r <- rep(NA_real_, length(grid))
    for (side in c("lo", "up")) {
      k <- if (side == "up") { depth < HD } else { depth > HD }
      if (sum(k) < 10) {
        next
      }
      a <- a_all[k]
      v <- value[k]
      o <- order(a)
      a <- a[o]
      v <- v[o]
      kk <- !duplicated(a)
      a <- a[kk]
      v <- v[kk]
      g <- grid[grid >= min(a) & grid <= max(a)]
      if (length(g) < 5) {
        next
      }
      vi <- approx(a, v, g)$y
      f <- min(1, win_kyr / diff(range(g)))
      sm <- stats::lowess(g, vi, f = f, iter = 0, delta = 0)$y   # ensemble only (fast, same local-linear fit); reported rates: step_rates_meanmodel (astrochron::noLow)
      rate <- rep(NA_real_, length(g))
      rate[2:(length(g) - 1)] <- -(sm[3:length(g)] - sm[1:(length(g) - 2)]) / (g[3:length(g)] - g[1:(length(g) - 2)])
      if (mask_ends) {
        rate[g < min(g) + win_kyr / 2 | g > max(g) - win_kyr / 2] <- NA
      }          # LOWESS end effects (incl. at the hiatus); statistics only
      else {
        rate[c(1, length(g))] <- rate[c(2, length(g) - 1)]
      }
      jj <- match(g, grid)
      out_s[jj] <- sm
      out_r[jj] <- rate
    }
    o <- order(a_all)
    k <- !duplicated(a_all[o])
    list(s = out_s, r = out_r, ages = a_all[o][k], depth_sorted = depth[o][k])
  }

  summ_rows <- function(X) {
    q <- matrix(NA_real_, 3, nrow(X))
    sd_X <- numeric(nrow(X))
    for (.r in seq_len(nrow(X))) {
      q_r <- quantile(X[.r, ], c(.025, .5, .975), na.rm = TRUE)
      if (.r == 1) {
        rownames(q) <- names(q_r)
      }
      q[, .r] <- q_r
    }
    if (!is.null(rownames(X))) {
      colnames(q) <- rownames(X)
    }
    n <- rowSums(is.finite(X))
    q[, n < 0.5 * ncol(X)] <- NA                                  # e.g. inside the hiatus of most curves
    thin <- n < 0.5 * ncol(X)
    for (.r in seq_len(nrow(X))) {
      sd_X[.r] <- sd(X[.r, ], na.rm = TRUE)
    }
    names(sd_X) <- rownames(X)
    data.frame(mean = ifelse(thin, NA, rowMeans(X, na.rm = TRUE)), sd2 = ifelse(thin, NA, 2 * sd_X),
        p2.5 = q[1, ], median = q[2, ], p97.5 = q[3, ], n = n)
  }

  # event depth windows (V5 Table 1) in which the maximum rate is sought
  events <- data.frame(event = c("Ireviken CIE (rising limb, 280.39-255 m)", "Ireviken CIE (whole, 280.39-230.72 m)",
      "Mulde CIE (rising limb, 137.5-110 m)", "Mulde CIE (part, 137.5-0 m)"),
      bottom = c(280.39, 280.39, 137.5, 137.5), top = c(255, 230.72, 110, 0))

  run_series <- function(depth, value, label, win) {
    R <- S <- matrix(NA_real_, length(grid), ncol(A))
    mx <- matrix(NA_real_, ncol(A), nrow(events))
    mn <- mx
    tmx <- mx
    for (j in seq_len(ncol(A))) {
      sr <- smooth_rate(A[, j], depth, value, win)
      R[, j] <- sr$r
      S[, j] <- sr$s
      for (e in seq_len(nrow(events))) {
        ae <- sort(sample_ages(A[, j], c(events$top[e], events$bottom[e])))
        sel <- grid >= ae[1] & grid <= ae[2] & is.finite(sr$r)
        if (any(sel)) {
          mx[j, e] <- max(sr$r[sel])
          mn[j, e] <- min(sr$r[sel])
          tmx[j, e] <- grid[sel][which.max(sr$r[sel])]
        }
      }
    }
    rs <- summ_rows(R)
    ss <- summ_rows(S)
    mm <- smooth_rate(rowMeans(A), depth, value, win, mask_ends = FALSE)                       # the same on the mean age model (plotted line)
    tab <- data.frame(age_kyr = grid, age_Ma = grid / 1000, value_median = ss$median, value_p2.5 = ss$p2.5,
        value_p97.5 = ss$p97.5, rate_mean = rs$mean, rate_median = rs$median, rate_2sd = rs$sd2,
        rate_p2.5 = rs$p2.5, rate_p97.5 = rs$p97.5, n_curves = rs$n, value_meanmodel = mm$s, rate_meanmodel = mm$r)
    names(tab) <- sub("^value", label, names(tab))
    ev_l <- vector("list", nrow(events))
    for (e in seq_len(nrow(events))) {
      x <- mx[, e]
      y <- mn[, e]
      tt <- tmx[, e]
      ev_l[[e]] <- data.frame(series = label, window_kyr = win, event = events$event[e],
          max_rate_mean = mean(x, na.rm = TRUE), max_rate_2sd = 2 * sd(x, na.rm = TRUE),
          max_rate_p2.5 = quantile(x, .025, na.rm = TRUE), max_rate_median = median(x, na.rm = TRUE),
          max_rate_p97.5 = quantile(x, .975, na.rm = TRUE),
          age_of_max_Ma = median(tt, na.rm = TRUE) / 1000,
          min_rate_median = median(y, na.rm = TRUE), row.names = NULL)
    }
    ev <- do.call(rbind, ev_l)
    list(tab = tab, events = ev, R = R)
  }

  cat(sprintf("ensemble: %d curves; LOWESS window %g kyr (sensitivity %s kyr)\n", ncol(A), SMOOTH_KYR, paste(SENS_KYR, collapse = "/")))
  res_c <- run_series(carb$depth, carb$d13Ccarb, "d13Ccarb", SMOOTH_KYR)
  res_d <- run_series(org$depth, org$D13C, "D13C", SMOOTH_KYR)
  sens_w <- setdiff(SENS_KYR, SMOOTH_KYR)
  sens_l <- vector("list", length(sens_w))
  for (.i in seq_along(sens_w)) {
    sens_l[[.i]] <- run_series(carb$depth, carb$d13Ccarb, "d13Ccarb", sens_w[[.i]])$events
  }
  sens <- do.call(rbind, sens_l)

  # time-direction check: over limbs where d13Ccarb clearly rises / falls UP-CORE
  # (towards younger strata) the mean rate must be positive / negative in every curve
  limbs <- data.frame(limb = c("Ireviken rising limb (284-272 m, d13C up-core +)", "Ireviken falling limb (270-235 m, d13C up-core -)",
      "Mulde rising limb (137.5-128 m, d13C up-core +)"),
      bottom = c(284, 270, 137.5), top = c(272, 235, 128))
  dcheck_l <- vector("list", nrow(limbs))
  for (k in seq_len(nrow(limbs))) {
    up <- diff(approx(carb$depth, stats::lowess(carb$depth, carb$d13Ccarb, f = .02, iter = 0, delta = .05)$y,
        c(limbs$bottom[k], limbs$top[k]))$y)              # d13C change going up-core
    mr <- numeric(ncol(A))
    for (j in seq_len(ncol(A))) {
      a <- sort(sample_ages(A[, j], c(limbs$top[k], limbs$bottom[k])))
      sel <- grid >= a[1] & grid <= a[2]
      mr[j] <- mean(res_c$R[sel, j], na.rm = TRUE)
    }
    dcheck_l[[k]] <- data.frame(limb = limbs$limb[k], d13C_change_upcore_permil = round(up, 2),
        mean_rate_median = signif(median(mr, na.rm = TRUE), 3), frac_curves_same_sign = round(mean(sign(mr) == sign(up), na.rm = TRUE), 3))
  }
  dcheck <- do.call(rbind, dcheck_l)
  agree <- min(dcheck$frac_curves_same_sign)
  cat("\n--- time-direction check (rate = d(d13C)/d(forward time)) ---\n")
  print(dcheck, row.names = FALSE)
  if (agree < 0.95) {
    warning("rate sign does not follow the up-core d13C change -- check the time direction")
  }

  write.csv(res_c$tab, file.path(MODEL_DIR, "d13Ccarb_time_and_rate.csv"), row.names = FALSE)
  write.csv(res_d$tab, file.path(MODEL_DIR, "D13C_time_and_rate.csv"), row.names = FALSE)
  ev <- rbind(res_c$events, res_d$events, sens)
  num <- logical(length(ev))
  for (.i in seq_along(ev)) {
    num[.i] <- is.numeric(ev[[.i]])
  }
  names(num) <- names(ev)
  for (.i in which(num)) {
    ev[[.i]] <- signif(ev[[.i]], 3)
  }
  write.csv(ev, file.path(MODEL_DIR, "isotope_rate_maxima.csv"), row.names = FALSE)
  write.csv(dcheck, file.path(MODEL_DIR, "isotope_rate_direction_check.csv"), row.names = FALSE)
  cat("\n--- maximum rates of change (per kyr of forward time) ---\n")
  print(ev, row.names = FALSE)
  saveRDS(list(carb = res_c, D13C = res_d, grid = grid, window = SMOOTH_KYR, agree = agree),
      file.path(MODEL_DIR, "isotope_rates.rds"))

  invisible(TRUE)
}
# 2.13 phase vs eccentricity ####
# altajme_phase.R -- astronomical imprint of the d13Ccarb rate of change and its
# phase relative to TRUE astronomical eccentricity (after Arts et al., 2026, EPSL)
# Usage: Rscript altajme_phase.R MODEL_DIR [DATA_DIR] [N_CURVES]
#
# LOGIC (Arts et al., 2026; Hinnov, 2000; Laurin et al., 2017; Zeeden et al., 2015)
#   A proxy may respond positively or negatively to eccentricity, so the sign of
#   its 100-kyr or 405-kyr band is ambiguous. Amplitude modulation is not: the
#   Hilbert envelope of the precession band is large when eccentricity is large,
#   whatever the sign of the proxy response. Therefore
#     E100_true = 100-kyr band of the Hilbert envelope of the precession band
#     E405_true = 405-kyr band of the Hilbert envelope of the 100-kyr band
#   are IN PHASE with true astronomical eccentricity. Comparing them with the
#   bands extracted directly from each proxy gives the proxy polarity (maxima at
#   eccentricity maxima or minima), and comparing them with the bands of the
#   d13Ccarb rate of change tells whether the highest rates of d13Ccarb change
#   (net 13C-depleted carbon burial) occur during eccentricity maxima or minima.
#
#   Everything is repeated for N_CURVES curves of the astroMCBchron ensemble,
#   so the phase estimates carry the age-model uncertainty. Analyses are done
#   separately above (continuous, ~4.3 Myr) and below the hiatus.
#
# OUTPUTS (MODEL_DIR): phase_proxy_polarity.csv, phase_rate_vs_eccentricity.csv,
#   phase_results.rds (per-curve metrics + mean-model series for plotting)
# downstream: phase vs eccentricity; args = c(MODEL_DIR, DATA_DIR, N_CURVES)
step_phase <- function(args = character(0)) {
  commandArgs <- function(trailingOnly = TRUE, ...) args   # replaces Rscript command-line arguments
  args <- commandArgs(trailingOnly = TRUE)
  MODEL_DIR <- if (length(args) >= 1) { args[1] } else { "altajme_out" }
  DATA_DIR  <- if (length(args) >= 2) { args[2] } else { "." }
  N_CURVES  <- if (length(args) >= 3) { as.integer(args[3]) } else { 300L }
  CODE_DIR  <- Sys.getenv("ALTAJME_CODE", ".")
  set.seed(7)

  DT <- 1                                   # kyr
  BAND <- list(prec = c(14, 26), e100 = c(85, 140), e405 = c(324, 506))   # Silurian precession ~16-20 kyr
  LOWESS_KYR <- as.numeric(Sys.getenv("SMOOTH_KYR", "40"))
  TRIM <- 150                               # kyr trimmed at segment ends for all statistics

  M <- readRDS(file.path(MODEL_DIR, "altajme_models.rds"))
  REF <- M$ref_depth
  HD <- M$hiatus_depth
  hH <- REF - HD
  mod <- M$models$astroMCBchron
  A <- mod$model
  hp <- mod$predictPositions
  px <- M$proxies
  iso <- read_isotopes(file.path(DATA_DIR, "d13c_carb.csv"), file.path(DATA_DIR, Sys.getenv("ISO_FILE", "carbon_isotopes_filtered.csv")))
  carb <- iso$carb[iso$carb$depth <= REF, ]
  segs <- list(above = c(0, HD), below = c(HD, REF))
  events <- data.frame(event = c("Ireviken onset (297-271.7 m)", "Ireviken peak + falling limb (271.7-230.7 m)", "Mulde (145.4-0 m)"),
      segment = c("below", "above", "above"), bottom = c(297, 271.7, 145.4), top = c(271.75, 230.72, 0))

  bp <- function(v, b) .bandpass_series(v, DT, b[1], b[2])
  z <- function(v) (v - mean(v, na.rm = TRUE)) / sd(v, na.rm = TRUE)
  hphase <- function(v) {                   # instantaneous phase of a band-limited signal (analytic signal)
    n <- length(v)
    X <- fft(v)
    h <- numeric(n)
    h[1] <- 1
    if (n %% 2 == 0) {
      h[2:(n / 2)] <- 2
      h[n / 2 + 1] <- 1
    } else {
      h[2:((n + 1) / 2)] <- 2
    }
    Arg(fft(X * h, inverse = TRUE) / n)
  }
  circ <- function(d, w = NULL) {           # circular mean (deg) and resultant length
    if (is.null(w)) {
      w <- rep(1, length(d))
    }
    ok <- is.finite(d) & is.finite(w)
    d <- d[ok]
    w <- w[ok]
    C <- sum(w * cos(d)) / sum(w)
    S <- sum(w * sin(d)) / sum(w)
    c(mean_deg = (atan2(S, C) * 180 / pi), R = sqrt(C^2 + S^2))
  }

  # one curve, one segment -> tuned series on a common 1-kyr grid
  tune_segment <- function(curve, seg) {
    hs <- sort(REF - seg)
    use <- hp >= hs[1] & hp <= hs[2]
    # keep the curve strictly on one side of the hiatus
    if (seg[2] <= HD + 1e-9) {
      use <- use & hp > hH
    } else {
      use <- use & hp < hH
    }
    hh <- hp[use]
    aa <- curve[use]
    rng <- range(aa)
    g <- seq(ceiling(rng[1]), floor(rng[2]), by = DT)
    f_age <- function(h) approx(hh, aa, h, rule = 2)$y
    out <- list(time = g)
    for (nm in names(px)) {
      p <- px[[nm]]
      s <- p$depth >= seg[1] & p$depth <= seg[2]
      a <- f_age(p$position[s])
      o <- order(a)
      k <- !duplicated(a[o])
      out[[nm]] <- approx(a[o][k], p$value[s][o][k], g, rule = 2)$y
    }
    s <- carb$depth >= seg[1] & carb$depth <= seg[2]
    a <- f_age(REF - carb$depth[s])
    o <- order(a)
    k <- !duplicated(a[o])
    d13 <- approx(a[o][k], carb$d13Ccarb[s][o][k], g, rule = 2)$y
    sm <- .nolow(g, d13, LOWESS_KYR / diff(range(g)))
    rate <- c(NA, -(sm[3:length(g)] - sm[1:(length(g) - 2)]) / (2 * DT), NA)   # forward time: + when d13C rises
    rate[c(1, length(rate))] <- rate[c(2, length(rate) - 1)]
    out$d13C <- d13
    out$d13C_lowess <- sm
    out$rate <- rate
    out$age_of_depth <- function(d) f_age(REF - d)
    out
  }

  # astronomical analysis of one tuned segment
  analyse <- function(tu, do405 = TRUE) {
    g <- tu$time
    keep <- g > min(g) + TRIM & g < max(g) - TRIM
    pol <- list()
    E100 <- E405 <- E100p <- NULL
    for (nm in names(px)) {
      v <- tu[[nm]]
      b100 <- bp(v, BAND$e100)
      b405 <- bp(v, BAND$e405)
      e100 <- bp(hilbert_envelope(bp(v, BAND$prec)), BAND$e100)          # in phase with true 100-kyr eccentricity
      e405 <- bp(hilbert_envelope(b100), BAND$e405)                      # in phase with true 405-kyr eccentricity
      r100 <- cor(b100[keep], e100[keep])
      r405 <- if (do405) { cor(b405[keep], e405[keep]) } else { NA }
      pol[[nm]] <- c(r100 = r100, r405 = r405)
      E100 <- cbind(E100, z(e100))
      if (do405) {
        E405 <- cbind(E405, z(e405))
      }
      E100p <- cbind(E100p, sign(if (do405) { r405 } else { r100 }) * z(b100))   # direct 100-kyr band, polarity from the 405-kyr AM test
    }
    E100 <- rowMeans(E100)
    E100p <- rowMeans(E100p)
    if (do405) {
      E405 <- rowMeans(E405)
    }
    r100b <- bp(tu$rate, BAND$e100)
    r405b <- bp(tu$rate, BAND$e405)
    ph100 <- hphase(r100b) - hphase(E100)
    res <- c(r_rate100_E100 = cor(r100b[keep], E100[keep]),
        r_rate100_E100p = cor(r100b[keep], E100p[keep]),
        circ(ph100[keep], abs(r100b[keep])),
        r_rate405_E405 = if (do405) { cor(r405b[keep], E405[keep]) } else { NA })
    names(res)[3:4] <- c("phase100_deg", "phase100_R")
    list(res = res, pol = do.call(rbind, pol), series = data.frame(time = g, rate = tu$rate, d13C = tu$d13C, lowess = tu$d13C_lowess,
        rate100 = r100b, rate405 = r405b, E100 = E100, E100p = E100p, E405 = if (do405) { E405 } else { NA }, keep = keep))
  }

  # event windows: correlation restricted to the event interval (above-hiatus segment)
  window_stats <- function(an, tu, sg) {
    ie <- which(events$segment == sg)
    out <- vector("list", length(ie))
    for (.i in seq_along(ie)) {
      e <- ie[[.i]]
      a <- sort(tu$age_of_depth(c(events$top[e], events$bottom[e])))
      s <- an$series
      w <- s$time >= a[1] & s$time <= a[2] & s$keep
      if (sum(w) < 100) {
        out[[.i]] <- data.frame(event = events$event[e], r = NA, phase_deg = NA, R = NA)
        next
      }
      cc <- circ((hphase(s$rate100) - hphase(s$E100))[w], abs(s$rate100[w]))
      out[[.i]] <- data.frame(event = events$event[e], r = cor(s$rate100[w], s$E100[w]), phase_deg = cc[1], R = cc[2])
    }
    do.call(rbind, out)
  }

  # phase of TRUE eccentricity at the maxima of the d13Ccarb rate of change inside the
  # event windows (0 deg = eccentricity maximum, +/-180 deg = eccentricity minimum)
  peak_phases <- function(an, tu, sg) {
    s <- an$series
    p100 <- hphase(s$E100)
    p405 <- if (all(is.na(s$E405))) { NA * p100 } else { hphase(s$E405) }
    ie <- which(events$segment == sg)
    out <- vector("list", length(ie))
    for (.i in seq_along(ie)) {
      e <- ie[[.i]]
      a <- sort(tu$age_of_depth(c(events$top[e], events$bottom[e])))
      w <- which(s$time >= a[1] & s$time <= a[2] & s$keep)
      if (length(w) < 100) {
        out[.i] <- list(NULL)
        next
      }
      r <- s$rate100[w]
      pk <- w[which(diff(sign(diff(r))) == -2) + 1]        # maxima of the 100-kyr component of the rate
      pk <- pk[s$rate[pk] > 0]                                                 # during net increase of d13C
      if (!length(pk)) {
        out[.i] <- list(NULL)
        next
      }
      out[[.i]] <- data.frame(event = events$event[e], time = s$time[pk], rate = s$rate[pk],
          phase100_deg = p100[pk] * 180 / pi, phase405_deg = p405[pk] * 180 / pi,
          phase100p_deg = hphase(s$E100p)[pk] * 180 / pi)
    }
    do.call(rbind, out)
  }

  # astronomical imprint of the rate-of-change record (average CWT, WaverideR)
  rate_imprint <- function(tu) {
    g <- tu$time
    k <- g > min(g) + TRIM & g < max(g) - TRIM
    w <- WaverideR::analyze_wavelet(data = cbind(g[k], tu$rate[k]), dj = 1 / 40, lowerPeriod = 10, upperPeriod = 1500,
        verbose = FALSE, omega_nr = 8)
    pk <- tryCatch(WaverideR::max_detect(cbind(w$Period, w$Power.avg), pts = 5)[, 1], error = function(e) numeric(0))
    c(peak100 = any(pk >= 85 & pk <= 140), peak405 = any(abs(pk - 405) < 40.5), peak_prec = any(pk > 14 & pk < 26),
        peak_obl = any(pk > 28 & pk < 38))
  }

  idx <- sort(sample(ncol(A), min(N_CURVES, ncol(A))))
  cat(sprintf("phase analysis on %d of %d astroMCBchron curves\n", length(idx), ncol(A)))
  per <- list()
  polA <- list()
  win <- list()
  pks <- list()
  imp <- list()
  for (j in idx) {
    for (sg in names(segs)) {
      tu <- tune_segment(A[, j], segs[[sg]])
      an <- analyse(tu, do405 = sg == "above")
      per[[length(per) + 1]] <- data.frame(curve = j, segment = sg, t(an$res))
      polA[[length(polA) + 1]] <- data.frame(curve = j, segment = sg, proxy = rownames(an$pol), an$pol, row.names = NULL)
      if (sg == "above") {
        imp[[length(imp) + 1]] <- rate_imprint(tu)
      }
      win[[length(win) + 1]] <- data.frame(curve = j, window_stats(an, tu, sg))
      pp <- peak_phases(an, tu, sg)
      if (!is.null(pp)) {
        pks[[length(pks) + 1]] <- data.frame(curve = j, pp)
      }
    }
  }
  per <- do.call(rbind, per)
  polA <- do.call(rbind, polA)
  win <- do.call(rbind, win)
  pks <- do.call(rbind, pks)

  q <- function(x) sprintf("%.2f [%.2f, %.2f]", median(x, na.rm = TRUE), quantile(x, .025, na.rm = TRUE), quantile(x, .975, na.rm = TRUE))
  sp <- split(polA, list(polA$segment, polA$proxy), drop = TRUE)
  tab_l <- vector("list", length(sp))
  names(tab_l) <- names(sp)
  for (.i in seq_along(sp)) {
    d <- sp[[.i]]
    tab_l[[.i]] <- data.frame(
        segment = d$segment[1], proxy = d$proxy[1],
        r100_direct_vs_precession_envelope = q(d$r100), frac_r100_positive = mean(d$r100 > 0),
        r405_direct_vs_100kyr_envelope = if (all(is.na(d$r405))) { NA } else { q(d$r405) },
        frac_r405_positive = if (all(is.na(d$r405))) { NA } else { mean(d$r405 > 0) },
        polarity = ifelse(median(d$r100) > 0, "maxima = eccentricity maxima", "maxima = eccentricity minima"))
  }
  pol_tab <- do.call(rbind, tab_l)
  pol_tab <- pol_tab[order(pol_tab$segment, pol_tab$proxy), ]
  circ_q <- function(d) {
    cm <- circ(d * pi / 180)
    sprintf("%.0f deg (R = %.2f)", cm[1], cm[2])
  }
  sp <- split(per, per$segment)
  tab_l <- vector("list", length(sp))
  names(tab_l) <- names(sp)
  for (.i in seq_along(sp)) {
    d <- sp[[.i]]
    tab_l[[.i]] <- data.frame(
        segment = d$segment[1],
        r_rate100_vs_trueE100 = q(d$r_rate100_E100), frac_negative = mean(d$r_rate100_E100 < 0),
        r_rate100_vs_polarityCorrected100 = q(d$r_rate100_E100p), frac_negative_p = mean(d$r_rate100_E100p < 0),
        phase_rate100_minus_E100 = circ_q(d$phase100_deg),
        r_rate405_vs_trueE405 = if (all(is.na(d$r_rate405_E405))) { NA } else { q(d$r_rate405_E405) },
        frac_negative_405 = if (all(is.na(d$r_rate405_E405))) { NA } else { mean(d$r_rate405_E405 < 0) })
  }
  rate_tab <- do.call(rbind, tab_l)
  sp <- split(win, win$event)
  tab_l <- vector("list", length(sp))
  names(tab_l) <- names(sp)
  for (.i in seq_along(sp)) {
    d <- sp[[.i]]
    tab_l[[.i]] <- data.frame(
        window = d$event[1], r_rate100_vs_trueE100 = q(d$r), frac_negative = mean(d$r < 0, na.rm = TRUE),
        phase = circ_q(d$phase_deg))
  }
  win_tab <- do.call(rbind, tab_l)
  sp <- split(pks, pks$event)
  tab_l <- vector("list", length(sp))
  names(tab_l) <- names(sp)
  for (.i in seq_along(sp)) {
    d <- sp[[.i]]
    c1 <- circ(d$phase100_deg * pi / 180)
    c4 <- circ(d$phase405_deg * pi / 180)
    cp <- circ(d$phase100p_deg * pi / 180)
    tab_l[[.i]] <- data.frame(window = d$event[1], n_rate_maxima = nrow(d), curves = length(unique(d$curve)),
        E100p_phase_mean_deg = round(cp[1]), E100p_R = round(cp[2], 2), frac_near_E100p_minimum = round(mean(abs(d$phase100p_deg) > 90), 2),
        E100_phase_mean_deg = round(c1[1]), E100_R = round(c1[2], 2), frac_near_E100_minimum = round(mean(abs(d$phase100_deg) > 90), 2),
        E405_phase_mean_deg = round(c4[1]), E405_R = round(c4[2], 2), frac_near_E405_minimum = round(mean(abs(d$phase405_deg) > 90), 2))
  }
  pk_tab <- do.call(rbind, tab_l)
  allp <- circ(pks$phase100_deg * pi / 180)
  all4 <- circ(pks$phase405_deg * pi / 180)
  cpa <- circ(pks$phase100p_deg * pi / 180)
  pk_tab <- rbind(pk_tab, data.frame(window = "all event windows", n_rate_maxima = nrow(pks), curves = length(unique(pks$curve)),
      E100p_phase_mean_deg = round(cpa[1]), E100p_R = round(cpa[2], 2), frac_near_E100p_minimum = round(mean(abs(pks$phase100p_deg) > 90), 2),
      E100_phase_mean_deg = round(allp[1]), E100_R = round(allp[2], 2), frac_near_E100_minimum = round(mean(abs(pks$phase100_deg) > 90), 2),
      E405_phase_mean_deg = round(all4[1]), E405_R = round(all4[2], 2), frac_near_E405_minimum = round(mean(abs(pks$phase405_deg) > 90), 2)))
  write.csv(pk_tab, file.path(MODEL_DIR, "phase_rate_maxima_vs_eccentricity.csv"), row.names = FALSE)
  imp <- do.call(rbind, imp)
  # (periods < ~40 kyr are strongly attenuated by the LOWESS smoothing, so only the eccentricity bands are evaluated)
  imp_tab <- data.frame(band = c("short eccentricity (85-140 kyr)", "long eccentricity (405 +/- 40.5 kyr)"),
      fraction_of_curves_with_peak = round(colMeans(imp[, c("peak100", "peak405")]), 2))
  write.csv(imp_tab, file.path(MODEL_DIR, "rate_imprint_ensemble.csv"), row.names = FALSE)
  cat("\n--- peaks in the average CWT of the d13Ccarb rate-of-change record (0-271.7 m) ---\n")
  print(imp_tab, row.names = FALSE)
  cat("\n--- eccentricity phase at the d13Ccarb rate-of-change maxima (0 = ecc. maximum, 180 = ecc. minimum) ---\n")
  print(pk_tab, row.names = FALSE)
  write.csv(pol_tab, file.path(MODEL_DIR, "phase_proxy_polarity.csv"), row.names = FALSE)
  write.csv(rate_tab, file.path(MODEL_DIR, "phase_rate_vs_eccentricity.csv"), row.names = FALSE)
  write.csv(win_tab, file.path(MODEL_DIR, "phase_rate_event_windows.csv"), row.names = FALSE)
  cat("\n--- proxy polarity (r > 0: proxy maxima coincide with eccentricity maxima) ---\n")
  print(pol_tab, row.names = FALSE)
  cat("\n--- d13Ccarb rate of change vs true eccentricity (r < 0 / phase ~180 deg: highest rates at eccentricity MINIMA) ---\n")
  print(rate_tab, row.names = FALSE)
  print(win_tab, row.names = FALSE)

  # mean-model series for the figure
  mean_curve <- rowMeans(A)
  ser <- vector("list", length(segs))
  for (.i in seq_along(names(segs))) {
    sg <- names(segs)[[.i]]
    tu <- tune_segment(mean_curve, segs[[sg]])
    an <- analyse(tu, sg == "above")
    ser[[.i]] <- cbind(segment = sg, an$series)
  }
  saveRDS(list(per = per, pol = polA, win = win, pks = pks, pk_tab = pk_tab, imp_tab = imp_tab, pol_tab = pol_tab, rate_tab = rate_tab, win_tab = win_tab,
      series = do.call(rbind, ser), bands = BAND, lowess_kyr = LOWESS_KYR, n_curves = length(idx)),
      file.path(MODEL_DIR, "phase_results.rds"))

  invisible(TRUE)
}
# 2.15 manuscript figures ####
# altajme_figures.R -- reproduce the V5 figures / Table 1 with the age model
# produced by altajme_driver.R (astroMCBchron, session v3)
# Usage:  Rscript altajme_figures.R [MODEL_DIR] [DATA_DIR] [FIG_DIR]
#   MODEL_DIR  folder with altajme_models.rds (driver output)   default altajme_out
#   DATA_DIR   folder with retrack_1/2.rds and the *_wt_track.csv files
#   FIG_DIR    output folder                                     default <MODEL_DIR>/figures
#
# Produces (PDF + PNG):
#   Fig3_floating_time.*   A Ca depth wavelet + tracked 405, B Ca floating-time
#                          wavelet, C 100-kyr band + Hilbert envelope + 405,
#                          D 405 direct vs 405 of the envelope, E individual
#                          tracked 405 curves, F retracked mean +/- 2 sd,
#                          G hiatus durations (prior vs stage-1 axes)
#   Fig4_age_model.*       A Bchron only, B astroMCBchron (single curves, mean,
#                          mean +/- 2 sd AND 2.5-97.5 %), C uncertainty vs depth
#                          (2 sd and 95 % half-width), D % improvement histograms
#   Fig5_numerical_time.*  proxies in numerical time + 100 / 405 / 2.4-Myr
#                          band-passes of Ca, unit columns, U-Pb dates
#   FigS4_wavelets_time.*  wavelet scalograms of all proxies in numerical time
#   FigS_imprint.*         stacked average-wavelet spectrum: Bchron vs
#                          floating vs astroMCBchron
#   Table1_units.csv       ages and durations of the V5 units, mean, 2 sd and
#                          2.5 / 97.5 % for Bchron and astroMCBchron
#
# Uncertainty conventions (both are reported everywhere):
#   "2 sd"  = 2 x standard deviation of the posterior ensemble (Gaussian 2-sigma)
#   "95 %"  = 2.5-97.5 % percentile interval of the same ensemble
# figures: manuscript figures 3-6, S-figures and Table 1; args = c(MODEL_DIR, DATA_DIR, FIG_DIR, TRACK_DIR)
step_figures <- function(args = character(0)) {
  commandArgs <- function(trailingOnly = TRUE, ...) args   # replaces Rscript command-line arguments

  args <- commandArgs(trailingOnly = TRUE)
  MODEL_DIR <- if (length(args) >= 1) { args[1] } else { "altajme_out" }
  DATA_DIR  <- if (length(args) >= 2) { args[2] } else { "." }
  FIG_DIR   <- if (length(args) >= 3) { args[3] } else { file.path(MODEL_DIR, "figures") }
  TRACK_DIR <- if (length(args) >= 4) { args[4] } else { DATA_DIR }   # *_wt_track.csv files
  dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)
  CODE_DIR  <- Sys.getenv("ALTAJME_CODE", ".")

  suppressPackageStartupMessages(library(WaverideR))

  M <- readRDS(file.path(MODEL_DIR, "altajme_models.rds"))
  REF <- M$ref_depth
  HIATUS_D <- M$hiatus_depth
  HIATUS_H <- REF - HIATUS_D
  upb <- M$upb
  px <- M$proxies
  fax <- M$floating_axis
  set.seed(42)

  #
  # ensemble helpers
  #
  ens <- function(mod) {
    b <- if (is.null(mod$burn) || mod$burn <= 1) { seq_len(ncol(mod$model)) } else { mod$burn:ncol(mod$model) }
    list(h = mod$predictPositions, depth = REF - mod$predictPositions, A = mod$model[, b, drop = FALSE])
  }
  E_b <- ens(M$models$Bchron)
  E_a <- ens(M$models$astroMCBchron)
  row_stats <- function(A) {
    q <- NULL
    for (.i_rs in seq_len(nrow(A))) {
      .q_rs <- quantile(A[.i_rs, ], c(.025, .5, .975), na.rm = TRUE)
      if (is.null(q)) {
        q <- matrix(NA_real_, length(.q_rs), nrow(A), dimnames = list(names(.q_rs), rownames(A)))
      }
      q[, .i_rs] <- .q_rs
    }
    s <- numeric(nrow(A))
    names(s) <- rownames(A)
    for (.i_rs in seq_len(nrow(A))) {
      s[.i_rs] <- sd(A[.i_rs, ])
    }
    m <- rowMeans(A)
    data.frame(mean = m, median = q[2, ], sd = s, lo2s = m - 2 * s, hi2s = m + 2 * s,
        p025 = q[1, ], p975 = q[3, ], half2s = 2 * s, half95 = (q[3, ] - q[1, ]) / 2)
  }
  S_b <- row_stats(E_b$A)
  S_a <- row_stats(E_a$A)

  # age of every curve at a depth, interpolating ONLY with rows on the same side
  # of the hiatus (side = "above" / "below" matters only at the hiatus depth)
  age_at <- function(E, depth, side = c("auto", "above", "below")) {
    side <- match.arg(side)
    h <- REF - depth
    if (side == "auto") {
      side <- if (h > HIATUS_H) { "above" } else { "below" }
    }
    use <- if (side == "above") { E$h > HIATUS_H } else { E$h < HIATUS_H }
    hh <- E$h[use]
    AA <- E$A[use, , drop = FALSE]
    i <- findInterval(h, hh, all.inside = TRUE)
    w <- (h - hh[i]) / (hh[i + 1] - hh[i])
    AA[i, ] + w * (AA[i + 1, ] - AA[i, ])
  }
  summ <- function(x) c(mean = mean(x), sd2 = 2 * sd(x), p025 = unname(quantile(x, .025)),
      p975 = unname(quantile(x, .975)))

  #
  # graphics helpers
  #
  PAL <- colorRampPalette(c("#00007F", "blue", "#007FFF", "cyan", "#7FFF7F", "yellow",
      "#FF7F00", "red", "#7F0000"))(128)
  save_fig <- function(name, w, h, expr) {
    ex <- substitute(expr)
    env <- parent.frame()
    pdf(NULL, width = w, height = h, family = "Helvetica", encoding = "WinAnsi", bg = "white")
    dev.control("enable")
    try(eval(ex, env), silent = FALSE)
    fig <- recordPlot()
    invisible(dev.off())
    pdf(file.path(FIG_DIR, paste0(name, ".pdf")), width = w, height = h, onefile = FALSE, bg = "white",
        family = "Helvetica", encoding = "WinAnsi", useDingbats = FALSE)
    fig_pdf <- fig
    fig_pdf[[1]] <- soft_hyphen(fig[[1]])
    replayPlot(fig_pdf)
    invisible(dev.off())
    png(file.path(FIG_DIR, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "sans", bg = "white")
    replayPlot(fig)
    invisible(dev.off())
    cat("  wrote", name, "\n")
  }
  full_wt <- function(x, y, lower, upper, omega = 8, dj = 0.05) {
    o <- order(x)
    x <- x[o]
    y <- y[o]
    y <- as.numeric(residuals(lm(y ~ x)))
    y <- y / sd(y)   # linear detrend + standardise
    WaverideR::analyze_wavelet(data = cbind(x, y), dj = dj, lowerPeriod = lower,
        upperPeriod = upper, verbose = FALSE, omega_nr = omega)
  }
  # power matrix as [ntime x nperiod] whatever the WaverideR version stores
  pw_tp <- function(wt) {
    P <- wt$Power
    nt <- length(wt$axis.1)
    if (nrow(P) == nt) {
      P
    } else {
      t(P)
    }
  }
  plot_scalogram <- function(wt, xlab, ylab, xlim = NULL, flip_x = FALSE, main = "",
      hlines = NULL, coi = TRUE) {
    P <- pw_tp(wt)
    per <- wt$Period
    x <- wt$axis.1
    z <- sqrt(P)
    z <- pmin(z, quantile(z, .98, na.rm = TRUE))
    if (is.null(xlim)) {
      xlim <- range(x)
    }
    if (flip_x) {
      xlim <- rev(xlim)
    }
    image(x, log2(per), z, col = PAL, xlim = xlim, ylim = rev(range(log2(per))), useRaster = TRUE,
        xlab = xlab, ylab = ylab, yaxt = "n", main = main)
    tk <- c(.01, .02, .05, .1, .2, .5, 1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000)
    tk <- tk[tk >= min(per) & tk <= max(per)]
    axis(2, at = log2(tk), labels = tk, las = 1)
    if (coi) {  # cone of influence: e-folding sqrt(2)*scale -> Fourier period
      w0 <- wt$omega_nr
      fl <- 4 * pi / (w0 + sqrt(2 + w0^2))
      dist <- pmin(x - min(x), max(x) - x)
      lines(x, log2(pmax(dist * fl / sqrt(2), min(per))), col = "white", lty = 2)
    }
    .draw_bands(hlines, img = TRUE, tr = log2)
  }
  unit_tbl <- data.frame(
      unit = c("Hiatus", "Entire record", "Lower Visby", "Upper Visby", "Hogklint", "Tofta", "Hangvar",
      "Slite", "Svarne", "Ganvarve", "Frojel", "Mulde brick clay", "Halla Formation",
      "Djupvik Member", "Klinteberg Formation", "Homerian (part)", "Sheinwoodian",
      "Telychian (part)", "Ireviken Biogeochemical Event", "Ireviken CIE",
      "Ireviken Extinction Event", "Increased productivity preceding IEE",
      "Mulde Biogeochemical Event (part)", "Mulde CIE (part)", "Mulde Extinction Event"),
      bottom = c(271.7, 318, 318, 280.39, 271.7, 258.08, 243.57, 230.72, 144.31, 142.1, 144.31, 135.5,
      135.5, 109.5, 50.6, 185, 282.05, 318, 284, 280.39, 284, 297, 145.4, 137.5, 145.4),
      top = c(271.7, 0, 280.39, 271.7, 258.08, 243.57, 230.72, 144.31, 142.1, 135.5, 135.5, 109.5,
      50.6, 50.6, 0, 0, 185, 282.05, 230.72, 230.72, 280.39, 284, 0, 0, 135.5),
      stringsAsFactors = FALSE)
  formations <- unit_tbl[unit_tbl$unit %in% c("Lower Visby", "Upper Visby", "Hogklint", "Tofta",
      "Hangvar", "Slite", "Frojel", "Halla Formation",
      "Klinteberg Formation"), ]

  #
  # TABLE 1 -- unit ages and durations from the ensembles
  #
  cat("Table 1\n")
  tab_rows <- list()
  for (i in seq_len(nrow(unit_tbl))) {
    u <- unit_tbl[i, ]
    for (mn in c("Bchron", "astroMCBchron")) {
      E <- if (mn == "Bchron") { E_b } else { E_a }
      if (u$unit == "Hiatus") {
        a_bot <- age_at(E, u$bottom, "below")
        a_top <- age_at(E, u$top, "above")
      } else {
        a_bot <- age_at(E, u$bottom, if (abs(u$bottom - HIATUS_D) < 1e-9) { "above" } else { "auto" })
        a_top <- age_at(E, u$top, if (abs(u$top - HIATUS_D) < 1e-9) { "below" } else { "auto" })
      }
      dur <- a_bot - a_top
      sb <- summ(a_bot / 1000)
      st <- summ(a_top / 1000)
      sdur <- summ(dur)
      tab_rows[[length(tab_rows) + 1]] <- data.frame(
          unit = u$unit, model = mn, depth_bottom_m = u$bottom, depth_top_m = u$top,
          base_Ma = round(sb["mean"], 3), base_2sd_Ma = round(sb["sd2"], 3),
          base_p2.5_Ma = round(sb["p025"], 3), base_p97.5_Ma = round(sb["p975"], 3),
          top_Ma = round(st["mean"], 3), top_2sd_Ma = round(st["sd2"], 3),
          top_p2.5_Ma = round(st["p025"], 3), top_p97.5_Ma = round(st["p975"], 3),
          duration_kyr = round(sdur["mean"]), duration_2sd_kyr = round(sdur["sd2"]),
          duration_p2.5_kyr = round(sdur["p025"]), duration_p97.5_kyr = round(sdur["p975"]),
          row.names = NULL)
    }
  }
  T1 <- do.call(rbind, tab_rows)
  write.csv(T1, file.path(FIG_DIR, "Table1_units.csv"), row.names = FALSE)
  print(T1[T1$model == "astroMCBchron", c("unit", "base_Ma", "base_2sd_Ma", "top_Ma", "top_2sd_Ma",
      "duration_kyr", "duration_2sd_kyr", "duration_p2.5_kyr",
      "duration_p97.5_kyr")], row.names = FALSE)

  #
  # FIGURE 4 -- age models and uncertainty
  #
  dates_plot <- function() {
    arrows(upb$age_kyr / 1000 - 2 * upb$sd_kyr / 1000, upb$depth, upb$age_kyr / 1000 + 2 * upb$sd_kyr / 1000,
        upb$depth, angle = 90, code = 3, length = .03, col = "red", lwd = 1.5)
    points(upb$age_kyr / 1000, upb$depth, pch = 21, bg = "red", cex = 1.1)
  }
  age_panel <- function(E, S, title, ncurves = 30) {
    xl <- range(c(S$p025, S$p975, S$lo2s, S$hi2s, upb$age_kyr + 2 * upb$sd_kyr,
        upb$age_kyr - 2 * upb$sd_kyr), na.rm = TRUE) / 1000
    plot(NA, xlim = rev(xl), ylim = c(REF, 0), xlab = "Age (Ma)", ylab = "Depth (m)", main = title)
    polygon(c(S$p025, rev(S$p975)) / 1000, c(E$depth, rev(E$depth)), col = adjustcolor("skyblue", .45), border = NA)
    k <- sample(ncol(E$A), min(ncurves, ncol(E$A)))
    matlines(E$A[, k] / 1000, E$depth, col = adjustcolor("grey30", .35), lty = 1, lwd = .6)
    lines(S$mean / 1000, E$depth, lwd = 2, col = "navy")
    lines(S$lo2s / 1000, E$depth, lty = 2, col = "navy")
    lines(S$hi2s / 1000, E$depth, lty = 2, col = "navy")
    abline(h = HIATUS_D, col = "darkorange", lwd = 1.5, lty = 4)
    dates_plot()
    legend("bottomright", bty = "n", cex = .75,
        c("single curves", "mean", "mean +/- 2 sd", "2.5-97.5 %", "U-Pb +/- 2 sd", "hiatus"),
        col = c("grey30", "navy", "navy", "skyblue", "red", "darkorange"),
        lty = c(1, 1, 2, NA, NA, 4), pch = c(NA, NA, NA, 15, 21), pt.bg = c(NA, NA, NA, NA, "red"),
        pt.cex = c(1, 1, 1, 2, 1), lwd = c(1, 2, 1, NA, NA, 1.5))
  }
  impr_2s <- 100 * (1 - S_a$half2s / S_b$half2s)
  impr_95 <- 100 * (1 - S_a$half95 / S_b$half95)
  save_fig("Fig4_age_model", 12, 9, {
    layout(matrix(1:4, 2, byrow = TRUE))
    par(mar = c(4.2, 4.2, 2.5, 1))
    age_panel(E_b, S_b, "A  Bchron (U-Pb only)")
    age_panel(E_a, S_a, sprintf("B  astroMCBchron (n = %d curves)", ncol(E_a$A)))
    plot(S_b$half2s, E_b$depth, type = "l", ylim = c(REF, 0), col = "grey40", lwd = 2,
        xlim = c(0, max(c(S_b$half2s, S_b$half95)[rep(E_b$depth, 2) >= min(upb$depth)], na.rm = TRUE) * 1.1), xlab = "Uncertainty half-width (kyr)",
        ylab = "Depth (m)", main = "C  Age uncertainty vs depth")
    lines(S_b$half95, E_b$depth, col = "grey40", lty = 2, lwd = 2)
    lines(S_a$half2s, E_a$depth, col = "navy", lwd = 2)
    lines(S_a$half95, E_a$depth, col = "navy", lty = 2, lwd = 2)
    abline(h = upb$depth, col = "red", lty = 3)
    abline(h = HIATUS_D, col = "darkorange", lty = 4)
    points(2 * upb$sd_kyr, upb$depth, pch = 23, bg = "red", cex = 1.3)          # analytical 2 sd of each date
    text(2 * upb$sd_kyr, upb$depth, "U-Pb 2sd", pos = 4, cex = .6, col = "red")
    legend("topright", bty = "n", cex = .8, lty = c(1, 2, 1, 2), lwd = 2,
        col = c("grey40", "grey40", "navy", "navy"),
        c("Bchron 2 sd", "Bchron 95 % (half)", "astroMCBchron 2 sd", "astroMCBchron 95 % (half)"))
    br <- seq(floor(min(c(impr_2s, impr_95), na.rm = TRUE) / 10) * 10, 100, by = 5)
    h1 <- hist(impr_2s, breaks = br, plot = FALSE)
    h2 <- hist(impr_95, breaks = br, plot = FALSE)
    plot(h1, col = adjustcolor("navy", .5), border = "white", xlab = "Uncertainty reduction (%)",
        main = "D  Improvement relative to Bchron", ylim = c(0, max(h1$counts, h2$counts)))
    plot(h2, col = adjustcolor("skyblue", .5), border = "white", add = TRUE)
    abline(v = c(mean(impr_2s, na.rm = TRUE), median(impr_2s, na.rm = TRUE)), col = "navy", lty = 1:2, lwd = 2)
    abline(v = c(mean(impr_95, na.rm = TRUE), median(impr_95, na.rm = TRUE)), col = "deepskyblue3", lty = 1:2, lwd = 2)
    legend("topleft", bty = "n", cex = .8, fill = c(adjustcolor("navy", .5), adjustcolor("skyblue", .5), NA, NA),
        border = NA, lty = c(NA, NA, 1, 2), col = c(NA, NA, "black", "black"),
        c(sprintf("2 sd: mean %.0f %%, median %.0f %%", mean(impr_2s, na.rm = TRUE), median(impr_2s, na.rm = TRUE)),
        sprintf("95 %%: mean %.0f %%, median %.0f %%", mean(impr_95, na.rm = TRUE), median(impr_95, na.rm = TRUE)),
        "mean", "median"))
      })

  #
  # FIGURE 3 -- floating time
  #
  cat("Figure 3\n")
  ca <- px[["Ca"]]
  read_track <- function(f) {
    d <- read.csv(f)
    if ("Average" %in% names(d)) {
      data.frame(depth = d$Center_win, period = d$Average)
    } else {
      data.frame(depth = d$V1, period = d$V2)
    }
  }
  trk_files <- list.files(TRACK_DIR, pattern = "_[12]_wt_track\\.csv$", full.names = TRUE)
  trk_name <- sub("^[0-9a-f]{8}-", "", sub("_[12]_wt_track\\.csv$", "", basename(trk_files)))
  tracks <- split(seq_along(trk_files), trk_name)
  tracks <- local({
    .out <- vector("list", length(tracks))
    names(.out) <- names(tracks)
    for (.k in seq_along(tracks)) {
      .ii <- tracks[[.k]]
      .parts <- vector("list", length(.ii))
      for (.j in seq_along(.ii)) {
        .parts[[.j]] <- read_track(trk_files[.ii][[.j]])
      }
      .d <- do.call(rbind, .parts)
      .out[[.k]] <- .d[order(.d$depth), ]
    }
    .out
  })
  RETRACK_FILES <- strsplit(Sys.getenv("RETRACK_FILES", "retrack_out/retrack_v5_1.rds,retrack_out/retrack_v5_2.rds"), ",")[[1]]
  ORIG_FILES <- c("retrack_1.rds", "retrack_2.rds")
  rt <- local({
    .out <- vector("list", length(RETRACK_FILES))
    for (.k in seq_along(RETRACK_FILES)) {
      .out[[.k]] <- readRDS(file.path(DATA_DIR, RETRACK_FILES[[.k]]))
    }
    .out
  })
  rt_o <- local({
    .out <- vector("list", length(ORIG_FILES))
    for (.k in seq_along(ORIG_FILES)) {
      .f <- ORIG_FILES[[.k]]
      .out[.k] <- list(if (file.exists(file.path(DATA_DIR, .f))) {
        readRDS(file.path(DATA_DIR, .f))
      } else {
        NULL
      })
    }
    .out
  })
  has_orig <- !any(local({
    .out <- logical(length(rt_o))
    for (.k in seq_along(rt_o)) {
      .out[.k] <- is.null(rt_o[[.k]])
    }
    .out
  })) && !identical(RETRACK_FILES, ORIG_FILES)
  if (has_orig) {
    o_depth <- unlist(local({
      .out <- vector("list", length(rt_o))
      for (.k in seq_along(rt_o)) {
        .out[[.k]] <- rt_o[[.k]][[1]][, 1]
      }
      .out
    }))
    o_mean <- rowMeans(do.call(rbind, local({
      .out <- vector("list", length(rt_o))
      for (.k in seq_along(rt_o)) {
        .out[[.k]] <- as.matrix(rt_o[[.k]][[2]])
      }
      .out
    })))
  }
  rt_depth <- unlist(local({
    .out <- vector("list", length(rt))
    for (.k in seq_along(rt)) {
      .out[[.k]] <- rt[[.k]][[1]][, 1]
    }
    .out
  }))
  rt_P <- do.call(rbind, local({
    .out <- vector("list", length(rt))
    for (.k in seq_along(rt)) {
      .out[[.k]] <- as.matrix(rt[[.k]][[2]])
    }
    .out
  }))
  rt_mean <- 1 / unlist(local({
    .out <- vector("list", length(rt))
    for (.k in seq_along(rt)) {
      .out[[.k]] <- rt[[.k]][[1]][, 2]
    }
    .out
  }))
  rt_mc_mean <- rowMeans(rt_P)
  rt_mc_sd <- local({
    .out <- numeric(nrow(rt_P))
    names(.out) <- rownames(rt_P)
    for (.k in seq_len(nrow(rt_P))) {
      .out[.k] <- sd(rt_P[.k, ])
    }
    .out
  })
  sd_frac <- morlet_sd_fraction(8)
  # combined 1 sd of the period: MC spread (+) analytical wavelet resolution
  rt_tot_sd <- sqrt(rt_mc_sd^2 + (sd_frac * rt_mc_mean)^2)
  # U-Pb implied 405-kyr thickness between consecutive dates
  o <- order(upb$depth)
  dd <- upb$depth[o]
  aa <- upb$age_kyr[o]
  upb_thk <- data.frame(d1 = dd[-length(dd)], d2 = dd[-1], thk = diff(dd) * 405 / pmax(diff(aa), 1))
  upb_thk$thk[diff(aa) <= 0] <- NA
  # hiatus-aware correction: remove the hiatus duration from the interval containing it
  k <- which(upb_thk$d1 < HIATUS_D & upb_thk$d2 > HIATUS_D)
  if (length(k)) {
    upb_thk$thk[k] <- (upb_thk$d2[k] - upb_thk$d1[k]) * 405 / (diff(aa)[k] - 296)
  }

  wt_d <- full_wt(ca$depth, ca$value, 0.5, 160, omega = 8)
  td_ca <- axis_tuned_series(ca$position, ca$value, fax, 2)          # floating time, age-like
  td_ca$ft <- max(td_ca$time) - td_ca$time
  wt_f <- full_wt(td_ca$ft, td_ca$value, 20, 3000, omega = 8)
  f100 <- .bandpass_series(td_ca$value, 2, 85, 140)
  env <- hilbert_envelope(f100)
  f405 <- .bandpass_series(td_ca$value, 2, 324, 506)
  e405 <- .bandpass_series(env, 2, 324, 506)
  trim <- td_ca$ft > 200 & td_ca$ft < max(td_ca$ft) - 200
  r405 <- cor(f405[trim], e405[trim])
  h_ft <- fax$time_fn(HIATUS_H + 1e-3) - 296

  #
  # proxies in numerical time (mean astroMCBchron model)
  #
  cat("Figures 5 / S4 / imprint\n")
  to_time <- function(p, S, E, dt = 5) depth_curve_to_time_domain(p$position, p$value, E$h, S$mean, dt)
  td_all <- local({
    .out <- vector("list", length(px))
    names(.out) <- names(px)
    for (.k in seq_along(px)) {
      .out[[.k]] <- to_time(px[[.k]], S = S_a, E = E_a)
    }
    .out
  })
  hi_age <- c(mean(age_at(E_a, HIATUS_D, "above")), mean(age_at(E_a, HIATUS_D, "below"))) / 1000
  # mean-model age of arbitrary depths (hiatus-aware)
  sample_ages_mean <- function(depth) {
    h <- REF - depth
    up <- h > HIATUS_H
    out <- numeric(length(h))
    out[up] <- approx(E_a$h[E_a$h > HIATUS_H], S_a$mean[E_a$h > HIATUS_H], h[up], rule = 2)$y
    out[!up] <- approx(E_a$h[E_a$h < HIATUS_H], S_a$mean[E_a$h < HIATUS_H], h[!up], rule = 2)$y
    out
  }
  fm_age <- local({
    .out <- matrix(NA_real_, nrow(formations), 2)
    for (.i in seq_len(nrow(formations))) {
      .out[.i, ] <- c(mean(age_at(E_a, formations$bottom[.i], if (formations$bottom[.i] == HIATUS_D) { "above" } else { "auto" })),
          mean(age_at(E_a, formations$top[.i], if (formations$top[.i] == HIATUS_D) { "below" } else { "auto" })))
    }
    .out
  }) / 1000
  # stratigraphic tiers: stages / formations / events (depth intervals from V5 Table 1)
  tiers <- list(
      Stage = data.frame(unit = c("Telychian", "Sheinwoodian", "Homerian"), bottom = c(318, 282.05, 185), top = c(282.05, 185, 0)),
      Formation = formations[, c("unit", "bottom", "top")],
      Event = data.frame(unit = c("pre-IEE prod.", "IBE", "MBE"), bottom = c(297, 284, 145.4), top = c(284, 230.72, 0)))
  tier_cols <- list(Stage = c("#cfe3f5", "#f5dcc2", "#d8efcf"), Formation = hcl.colors(nrow(formations), "Pastel 1"),
      Event = c("#fff3a0", "#f4a582", "#f4a582"))
  depth_to_age_mean <- function(d, side = "auto") {
    out <- numeric(length(d))
    names(out) <- names(d)
    for (.i in seq_along(d)) {
      x <- d[[.i]]
      out[.i] <- mean(age_at(E_a, x, if (abs(x - HIATUS_D) < 1e-9) { side } else { "auto" }))
    }
    out / 1000
  }
  # horizontal tiers in the time domain (panel with ylim 0-1)
  unit_col <- function() {
    u <- par("usr")
    nt <- length(tiers)
    for (k in seq_len(nt)) {
      tb <- tiers[[k]]
      y1 <- 1 - (k - 1) / nt
      y0 <- 1 - k / nt
      x0 <- depth_to_age_mean(tb$bottom, "above")
      x1 <- depth_to_age_mean(tb$top, "below")
      rect(x0, y0, x1, y1, col = tier_cols[[k]], border = "grey40")
      text((x0 + x1) / 2, (y0 + y1) / 2, tb$unit, cex = if (k == 2) { .5 } else { .65 }, srt = if (k == 2) { 90 } else { 0 })
      mtext(names(tiers)[k], side = 2, at = (y0 + y1) / 2, las = 1, cex = .5, line = .3)
    }
  }
  # vertical tiers in the depth domain (x 0..3)
  depth_tiers <- function() {
    plot(NA, xlim = c(0, 3), ylim = c(REF, 0), xaxt = "n", xlab = "", ylab = "", main = "", las = 1)
    for (k in seq_along(tiers)) {
      tb <- tiers[[k]]
      rect(k - 1, tb$bottom, k, tb$top, col = tier_cols[[k]], border = "grey40")
      text(k - .5, (tb$bottom + tb$top) / 2, tb$unit, srt = 90, cex = .55)
    }
    axis(1, at = c(.5, 1.5, 2.5), labels = c("Stage", "Fm.", "Event"), cex.axis = .7, las = 2)
    abline(h = HIATUS_D, col = "darkorange", lwd = 2, lty = 4)
  }
  # isotopes (altajme_isotopes.R output)
  ISO <- if (file.exists(file.path(MODEL_DIR, "isotope_rates.rds"))) { readRDS(file.path(MODEL_DIR, "isotope_rates.rds")) } else { NULL }
  iso_raw <- tryCatch(read_isotopes(file.path(DATA_DIR, "d13c_carb.csv"), file.path(DATA_DIR, Sys.getenv("ISO_FILE", "carbon_isotopes_filtered.csv"))),
      error = function(e) NULL)
  if (!is.null(iso_raw)) {
    iso_raw$carb <- iso_raw$carb[iso_raw$carb$depth <= REF, ]
    iso_raw$org <- iso_raw$org[iso_raw$org$depth <= REF, ]
  }   # modelled interval only
  # polygon drawn separately for every run of finite values (no bridging across gaps)
  poly_runs <- function(x, lo, hi, col) {
    ok <- is.finite(lo) & is.finite(hi) & is.finite(x)
    r <- rle(ok)
    e <- cumsum(r$lengths)
    b <- e - r$lengths + 1
    for (i in which(r$values)) {
      j <- b[i]:e[i]
      if (length(j) > 1) {
        polygon(c(x[j], rev(x[j])), c(lo[j], rev(hi[j])), col = col, border = NA)
      }
    }
  }
  band_panel <- function(td, nm, xl, col_raw = "grey40") {
    v <- td$value
    tt <- td$time / 1000
    plot(tt, v, type = "l", xlim = xl, xaxt = "n", xlab = "", ylab = nm, col = col_raw, lwd = .6)
    sc <- function(f) mean(v, na.rm = TRUE) + f / sd(f) * sd(v, na.rm = TRUE) * .5
    f1 <- .bandpass_series(v, 5, 85, 140)
    f4 <- .bandpass_series(v, 5, 324, 506)
    lines(tt, sc(f1), col = "dodgerblue3", lwd = 1)
    lines(tt, sc(f4), col = "red", lwd = 2)
    rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = adjustcolor("grey", .7), border = NA)
  }
  save_fig("Fig5_numerical_time", 12, 15, {
    rows <- c(units = 1, d13c = 1.3, rate = 1.3, D13C = 1, Ca = 1.2, Gr = 1.2, e24 = 1, upb = .45)
    layout(matrix(seq_along(rows), ncol = 1), heights = rows)
    par(mar = c(.4, 5.5, .4, 1), oma = c(4, 0, 2, 0))
    xl <- rev(range(td_all[["Ca"]]$time / 1000))
    plot(NA, xlim = xl, ylim = c(0, 1), xaxt = "n", yaxt = "n", xlab = "", ylab = "", xaxs = "r", yaxs = "i")
    unit_col()
    mtext("Altajme core in numerical time (astroMCBchron mean age model; d13C, rate and D13C: noLow 100 kyr)", outer = TRUE, line = .5, cex = .9)
    if (!is.null(ISO)) {
      tc <- ISO$carb$tab
      g <- tc$age_Ma
      if (!is.null(iso_raw)) {
        ra <- sample_ages_mean(iso_raw$carb$depth)
        plot(ra / 1000, iso_raw$carb$d13Ccarb, pch = 16, cex = .3, col = "grey55", xlim = xl, xaxt = "n", xlab = "",
            ylab = "d13Ccarb (permil)")
      } else {
        plot(NA, xlim = xl, ylim = range(tc$d13Ccarb_median, na.rm = TRUE), xaxt = "n", xlab = "", ylab = "d13Ccarb")
      }
      lines(g, tc$d13Ccarb_meanmodel, col = "darkgreen", lwd = 1.5)
      rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = adjustcolor("grey", .7), border = NA)
      ok <- is.finite(tc$rate_p2.5)
      plot(g, tc$rate_meanmodel, type = "n", xlim = xl, xaxt = "n", xlab = "",
          ylim = range(tc$rate_meanmodel, na.rm = TRUE) * 1.05,
          ylab = sprintf("d13C rate (permil/kyr)\nnoLow %g kyr", ISO$window))
      lines(g, tc$rate_meanmodel, col = "darkgreen", lwd = 1.5)
      abline(h = 0, col = "grey30")
      rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = adjustcolor("grey", .7), border = NA)
      td <- ISO$D13C$tab
      plot(td$age_Ma, td$D13C_meanmodel, type = "l", col = "purple", lwd = 1.5, xlim = xl, xaxt = "n", xlab = "",
          ylab = "D13C (permil)")
      okd <- is.finite(td$D13C_p2.5)
      if (!is.null(iso_raw)) {
        points(sample_ages_mean(iso_raw$org$depth) / 1000, iso_raw$org$D13C, pch = 16, cex = .3, col = "grey55")
      }
      rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = adjustcolor("grey", .7), border = NA)
    } else {
      for (i in 1:3) {
        plot.new()
      }
    }
    band_panel(td_all[["Ca"]], "Ca (ppm)\n100 (blue) / 405 (red) kyr", xl)
    if (!is.null(td_all[["Gr"]])) {
      band_panel(td_all[["Gr"]], "Gr (cps)\n100 / 405 kyr", xl)
    } else {
      plot.new()
    }
    e1 <- .bandpass_series(td_all[["Ca"]]$value, 5, 1800, 3000)
    {
      tt1 <- td_all[["Ca"]]$time / 1000
      mn <- which(diff(sign(diff(e1))) > 0) + 1
      mx <- which(diff(sign(diff(e1))) < 0) + 1
      writeLines(c(paste("Ca 2.4-Myr band minima (Ma):", paste(round(tt1[mn], 2), collapse = ", ")), paste("maxima (Ma):", paste(round(tt1[mx], 2), collapse = ", "))), file.path(FIG_DIR, "ca_24myr_extrema.txt"))
    }
    plot(td_all[["Ca"]]$time / 1000, e1 / sd(e1), type = "l", col = "navy", lwd = 2, xlim = xl, xaxt = "n", xlab = "", ylab = "2.4 Myr (z)")
    if (!is.null(td_all[["Gr"]])) {
      e2 <- .bandpass_series(td_all[["Gr"]]$value, 5, 1800, 3000)
      lines(td_all[["Gr"]]$time / 1000, e2 / sd(e2), col = "orange3", lwd = 2)
    }
    legend("topleft", bty = "n", cex = .7, lwd = 2, col = c("navy", "orange3"), c("Ca", "Gr"), horiz = TRUE)
    rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = adjustcolor("grey", .7), border = NA)
    plot(NA, xlim = xl, ylim = c(0, 1), yaxt = "n", xlab = "", ylab = "U-Pb")
    arrows(upb$age_kyr / 1000 - 2 * upb$sd_kyr / 1000, .5, upb$age_kyr / 1000 + 2 * upb$sd_kyr / 1000, .5,
        angle = 90, code = 3, length = .03, col = "red")
    points(upb$age_kyr / 1000, rep(.5, nrow(upb)), pch = 21, bg = "red")
    mtext("Age (Ma)", side = 1, line = 2.5, outer = TRUE, cex = .8)
      })

  # FIGURE 2 -- chemostratigraphy in depth (V5 Fig. 2 layout + d18O)
  save_fig("Fig2_chemostratigraphy_depth", 17, 9, {
    xrf <- c("Ti/Al", "Si/Al", "log(Si/Ca)", "log(Al/K)", "log(Ti/K)", "Rb/Al", "Ca", "Gr")
    np <- 1 + 4 + length(xrf)
    layout(matrix(seq_len(np), nrow = 1), widths = c(1.1, rep(1, np - 1)))
    par(mar = c(4, .8, 3, .3), oma = c(0, 3.5, 2, 0))
    depth_tiers()
    mtext("Depth (m)", side = 2, line = 2.5, cex = .8)
    dep_panel <- function(d, v, main, col, pts = FALSE) {
      plot(v, d, type = if (pts) { "p" } else { "l" }, pch = 16, cex = .25, ylim = c(REF, 0), col = col, yaxt = "n", xlab = "", ylab = "",
          main = main, cex.main = .85, cex.axis = .75, lwd = .5)
      if (pts && sum(is.finite(v)) > 20) {
        lw <- stats::lowess(d[is.finite(v)], v[is.finite(v)], f = .02, iter = 0)
        lines(lw$y, lw$x, col = "black")
      }
      abline(h = upb$depth, col = "red", lty = 3)
      abline(h = HIATUS_D, col = "darkorange", lwd = 2, lty = 4)
    }
    if (!is.null(iso_raw)) {
      dep_panel(iso_raw$carb$depth, iso_raw$carb$d13Ccarb, "d13Ccarb", "darkgreen", TRUE)
      dep_panel(iso_raw$org$depth, iso_raw$org$d13Corg, "d13Corg", "sienna", TRUE)
      dep_panel(iso_raw$org$depth, iso_raw$org$D13C, "D13C", "purple", TRUE)
      dep_panel(iso_raw$org$depth, iso_raw$org$d18O, "d18Ocarb", "steelblue", TRUE)
    } else {
      for (i in 1:4) {
        plot.new()
      }
    }
    cols <- c("grey20", "grey20", "grey20", "grey20", "grey20", "grey20", "grey20", "orange3")
    for (i in seq_along(xrf)) {
      if (!is.null(px[[xrf[i]]])) {
        dep_panel(px[[xrf[i]]]$depth, px[[xrf[i]]]$value, xrf[i], cols[i])
      } else {
        plot.new()
      }
    }
    mtext("Altajme core: chemostratigraphy (isotopes in permil VPDB; XRF ratios / ppm; Gr in cps)", outer = TRUE, cex = .9)
      })

  if (!is.null(ISO)) {
    mk <- function(tab, col) {
      k <- is.finite(tab[[col]])
      v <- approx(tab$age_kyr[k], tab[[col]][k], tab$age_kyr, rule = 2)$y
      g5 <- seq(min(tab$age_kyr[k]), max(tab$age_kyr[k]), by = 5)
      list(time = g5, value = approx(tab$age_kyr, v, g5)$y)
    }
    td_all[["d13Ccarb rate"]] <- mk(ISO$carb$tab, "rate_median")
    if (file.exists(file.path(MODEL_DIR, "phase_results.rds"))) {      # 40-kyr LOWESS rate (mean model) resolves the ~100-kyr band
      ps <- readRDS(file.path(MODEL_DIR, "phase_results.rds"))$series
      ps <- ps[ps$segment == "above" & ps$keep, ]
      g5 <- seq(min(ps$time), max(ps$time), by = 5)
      td_all[["d13Ccarb rate"]] <- list(time = g5, value = approx(ps$time, ps$rate, g5)$y)
    }
    td_all[["D13C"]] <- mk(ISO$D13C$tab, "D13C_median")
  }
  if (FALSE) {
    save_fig("FigS4_wavelets_time", 12, 3 * length(td_all), {
      layout(matrix(seq_len(2 * length(td_all)), ncol = 2, byrow = TRUE), widths = c(4, 1))
      par(mar = c(4, 4.5, 2, .5))
      for (nm in names(td_all)) {
        td <- td_all[[nm]]
        wt <- full_wt(td$time / 1000, td$value, .02, 3, omega = 8)
        plot_scalogram(wt, "Age (Ma)", "Period (Myr)", flip_x = TRUE, main = paste(nm, "- numerical time"),
            hlines = c(.095, .125, .405, 2.4))
        rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = adjustcolor("grey", .8), border = NA)
        plot(wt$Power.avg, log2(wt$Period), type = "l", ylim = rev(range(log2(wt$Period))), yaxt = "n",
            xlab = "Avg power", ylab = "", main = "")
        .draw_bands(c(.095, .125, .405, 2.4), img = FALSE, tr = log2)
        axis(2, at = log2(c(.02, .05, .1, .2, .5, 1, 2)), labels = c(.02, .05, .1, .2, .5, 1, 2), las = 1)
      }
        })
  }

  # stacked average-wavelet spectrum (0-271.7 m, above the hiatus) for three mean models
  stack_spec <- function(S, E) {
    keep <- vector("list", length(px))
    names(keep) <- names(px)
    for (.k in seq_along(px)) {
      p <- px[[.k]]
      keep[[.k]] <- p[p$depth <= HIATUS_D, ]
    }
    sp <- vector("list", length(keep))
    names(sp) <- names(keep)
    for (.k in seq_along(keep)) {
      td <- to_time(keep[[.k]], S, E)
      a <- full_wt(td$time, td$value, 50, 700, omega = 6)
      sp[[.k]] <- cbind(a$Period, a$Power.avg / sum(a$Power.avg))
    }
    per <- sp[[1]][, 1]
    spm <- matrix(NA_real_, length(per), length(sp), dimnames = list(NULL, names(sp)))
    for (.k in seq_along(sp)) {
      spm[, .k] <- approx(sp[[.k]][, 1], sp[[.k]][, 2], per)$y
    }
    cbind(per, rowMeans(spm))
  }
  fl <- if (!is.null(M$models$anchored_unfiltered)) { M$models$anchored_unfiltered } else { M$models$floating_unfiltered }
  S_f <- NULL
  if (!is.null(fl)) {
    E_f <- ens(fl)
    S_f <- row_stats(E_f$A)
  }
  spc <- list(Bchron = stack_spec(S_b, E_b), astroMCBchron = stack_spec(S_a, E_a))
  pk <- local({
    .out <- vector("list", length(spc))
    names(.out) <- names(spc)
    for (.k in seq_along(spc)) {
      .m <- WaverideR::max_detect(spc[[.k]], pts = 5)
      .out[[.k]] <- round(.m[, 1])
    }
    .out
  })
  save_fig("FigS_imprint", 6, 4, {
    oldpar <- par(no.readonly = TRUE)
    on.exit(par(oldpar))
    par(mar = c(4.2, 4.6, 0.6, 0.6), mgp = c(2.6, 0.5, 0), tcl = -0.25, las = 1, cex = 0.85)
    yl <- range(local({
      .out <- matrix(NA_real_, 2, length(spc), dimnames = list(NULL, names(spc)))
      for (.k in seq_along(spc)) {
        .out[, .k] <- range(spc[[.k]][, 2])
      }
      .out
    }))
    plot(NA, xlim = c(50, 700), ylim = yl, log = "x", xaxs = "i", xlab = "Period (kyr)", ylab = "Stacked normalised wavelet power")
    rect(85, yl[1] - 1, 140, yl[2] + 1, col = "grey90", border = NA)
    rect(405 - 40.5, yl[1] - 1, 405 + 40.5, yl[2] + 1, col = "grey90", border = NA)
    box()
    cl <- c(Bchron = "grey45", astroMCBchron = "#1E6B3A")
    for (nm in names(spc)) {
      lines(spc[[nm]], col = cl[nm], lwd = 1.6)
    }
    legend("topleft", bty = "n", lwd = 1.6, col = cl[names(spc)], cex = .85,
        paste0(names(spc), " (peaks ", local({
          .out <- character(length(pk))
          names(.out) <- names(pk)
          for (.k in seq_along(pk)) {
            .out[.k] <- paste(pk[[.k]], collapse = ", ")
          }
          .out
        }), " kyr)"))
      })
  writeLines(paste(names(pk), local({
    .out <- character(length(pk))
    names(.out) <- names(pk)
    for (.k in seq_along(pk)) {
      .out[.k] <- paste(pk[[.k]], collapse = " ")
    }
    .out
  }), sep = ": "), file.path(FIG_DIR, "stacked_peaks.txt"))

  # SI.3 -- every proxy: depth wavelet + re-tracked 405-kyr curve, and the record in floating time
  # SI.4 -- every proxy (and the isotope series) in numerical time, one figure each
  safe <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
  if (FALSE) {   # superseded by the WaverideR / scico versions below
    qband <- local({
      .out <- NULL
      for (.k in seq_len(nrow(rt_P))) {
        .q <- quantile(rt_P[.k, ], c(.025, .975))
        if (is.null(.out)) {
          .out <- matrix(NA_real_, nrow(rt_P), length(.q), dimnames = list(rownames(rt_P), names(.q)))
        }
        .out[.k, ] <- .q
      }
      .out
    })
    for (i in seq_along(px)) {
      nm <- names(px)[i]
      p <- px[[nm]]
      save_fig(sprintf("SI3_Fig%d_%s", i, safe(nm)), 12, 8.5, {
        layout(matrix(1:4, 2, byrow = TRUE), widths = c(4, 1))
        par(mar = c(4, 4.5, 2.5, .5))
        wd <- full_wt(p$depth, p$value, 0.5, 160, omega = 8)
        plot_scalogram(wd, "Depth (m)", "Period (m)", main = sprintf("%s -- depth domain; re-tracked 405-kyr period (white, 95 %% dashed), original (magenta)", nm))
        if (has_orig) {
          lines(o_depth, log2(o_mean), col = "magenta", lwd = 2, lty = 2)
        }
        lines(rt_depth, log2(rt_mc_mean), col = "white", lwd = 2)
        lines(rt_depth, log2(qband[, 1]), col = "white", lty = 2)
        lines(rt_depth, log2(qband[, 2]), col = "white", lty = 2)
        abline(v = upb$depth, col = "red", lty = 3, lwd = 1.5)
        abline(v = HIATUS_D, col = "black", lwd = 3)
        Pd <- pw_tp(wd)
        up <- wd$axis.1 < HIATUS_D
        plot(colMeans(Pd[up, , drop = FALSE]), log2(wd$Period), type = "l", ylim = rev(range(log2(wd$Period))), yaxt = "n",
            xlab = "Avg power", ylab = "", main = "", col = "navy")
        par(new = TRUE)
        plot(colMeans(Pd[!up, , drop = FALSE]), log2(wd$Period), type = "l", ylim = rev(range(log2(wd$Period))),
            axes = FALSE, xlab = "", ylab = "", col = "darkorange")
        legend("bottomright", bty = "n", cex = .7, lty = 1, col = c("navy", "darkorange"), c("0-271.7 m", "271.7-318 m"))
        td <- axis_tuned_series(p$position, p$value, fax, 2)
        td$ft <- max(td$time) - td$time
        wf <- full_wt(td$ft, td$value, 10, 3000, omega = 8)
        plot_scalogram(wf, "Floating time (kyr, base = 0)", "Period (kyr)", main = NULL,
            hlines = c(20, 35, 95, 125, 405, 2400))
        rect(h_ft, par("usr")[3], h_ft + 296, par("usr")[4], col = adjustcolor("grey", .6), border = NA)
        plot(wf$Power.avg, log2(wf$Period), type = "l", ylim = rev(range(log2(wf$Period))), yaxt = "n", xlab = "Avg power", ylab = "", main = "")
        .draw_bands(c(20, 35, 95, 125, 405, 2400), img = FALSE, tr = log2)
        axis(2, at = log2(c(20, 50, 100, 200, 405, 1000, 2400)), labels = c(20, 50, 100, 200, 405, 1000, 2400), las = 1, cex.axis = .7)
          })
    }
    for (i in seq_along(td_all)) {
      nm <- names(td_all)[i]
      td <- td_all[[nm]]
      save_fig(sprintf("SI4_Fig%d_%s", i, safe(nm)), 12, 4, {
        layout(matrix(1:2, 1), widths = c(4, 1))
        par(mar = c(4, 4.5, 2, .5))
        wt <- full_wt(td$time / 1000, td$value, .02, 3, omega = 8)
        plot_scalogram(wt, "Age (Ma)", "Period (Myr)", flip_x = TRUE, main = paste(nm, "- numerical time (mean astroMCBchron model)"),
            hlines = c(.095, .125, .405, 2.4))
        rect(hi_age[1], par("usr")[3], hi_age[2], par("usr")[4], col = NA, border = "red", lwd = 2)
        plot(wt$Power.avg, log2(wt$Period), type = "l", ylim = rev(range(log2(wt$Period))), yaxt = "n", xlab = "Avg power", ylab = "", main = "")
        .draw_bands(c(.095, .125, .405, 2.4), img = FALSE, tr = log2)
        axis(2, at = log2(c(.02, .05, .1, .2, .5, 1, 2)), labels = c(.02, .05, .1, .2, .5, 1, 2), las = 1)
          })
    }
  }

  # U-Pb date diagnostics: analytical vs astroMCBchron posterior vs leave-one-out
  if (!is.null(M$models$astroMCBchron$thetas) && !is.null(M$loo)) {
    oo <- order(REF - upb$depth)
    save_fig("FigS_upb_dates", 12, 7, {
      par(mfrow = c(2, 4), mar = c(4, 3, 2.5, 1))
      for (j in seq_along(oo)) {
        i <- oo[j]
        mu <- upb$age_kyr[i]
        s <- upb$sd_kyr[i]
        th <- M$models$astroMCBchron$thetas[, j]
        lc <- M$loo[[upb$id[i]]]$curves
        lp <- if (!is.null(M$loo[[upb$id[i]]]$pred_draws)) {
          M$loo[[upb$id[i]]]$pred_draws
        } else if (!is.null(lc)) {
          local({
            .lc <- as.matrix(lc)
            .out <- numeric(ncol(.lc))
            names(.out) <- colnames(.lc)
            for (.k in seq_len(ncol(.lc))) {
              .out[.k] <- approx(M$predict_h, .lc[, .k], REF - upb$depth[i])$y
            }
            .out
          })
        } else {
          numeric(0)
        }
        xl <- range(c(mu - 4 * s, mu + 4 * s, th, lp)) / 1000
        xx <- seq(xl[1], xl[2], length.out = 300)
        dens <- function(v) if (length(v) > 5) {
          density(v / 1000)
        } else {
          NULL
        }
        dth <- dens(th)
        dlp <- dens(lp)
        yl <- c(0, max(dnorm(xx, mu / 1000, s / 1000), dth$y, dlp$y, na.rm = TRUE))
        plot(xx, dnorm(xx, mu / 1000, s / 1000), type = "l", lwd = 2, col = "red", xlim = rev(xl), ylim = yl,
            xlab = "Age (Ma)", ylab = "", yaxt = "n", main = sprintf("%.2f m", upb$depth[i]))
        if (!is.null(dth)) {
          lines(dth, col = "navy", lwd = 2)
        }
        if (!is.null(dlp)) {
          lines(dlp, col = "darkgreen", lwd = 2, lty = 2)
        }
        dd <- M$date_diagnostics[M$date_diagnostics$id == upb$id[i], ]
        if (nrow(dd)) {
          mtext(sprintf("LOO z = %s  %s", dd$loo_z, dd$flag), side = 3, line = 0, cex = .5)
        }
        if (j == 1) {
          legend("topleft", bty = "n", cex = .7, lwd = 2, lty = c(1, 1, 2), col = c("red", "navy", "darkgreen"),
              c("U-Pb (1 sd = X/2)", "joint-model posterior", "leave-one-out prediction"))
        }
      }
        })
  }

  # uncertainty summary (both measures)
  us <- data.frame(model = c("Bchron", "astroMCBchron"),
      median_2sd_halfwidth_kyr = c(median(S_b$half2s), median(S_a$half2s)),
      mean_2sd_halfwidth_kyr = c(mean(S_b$half2s), mean(S_a$half2s)),
      median_95_halfwidth_kyr = c(median(S_b$half95), median(S_a$half95)),
      mean_95_halfwidth_kyr = c(mean(S_b$half95), mean(S_a$half95)))
  us$reduction_note <- c("", sprintf("2 sd: mean %.0f%% / median %.0f%%; 95%%: mean %.0f%% / median %.0f%%",
      mean(impr_2s), median(impr_2s), mean(impr_95), median(impr_95)))
  write.csv(us, file.path(FIG_DIR, "uncertainty_both_measures.csv"), row.names = FALSE)
  print(us)

  # WaverideR scalograms (analyze_wavelet + plot_wavelet), scico 'batlowK'
  suppressPackageStartupMessages(library(magick))
  WT_PAL <- "batlowK"
  to_Ma <- function(w) {
    w$axis.1 <- w$axis.1 / 1000
    w$coi.1 <- w$coi.1 / 1000
    w$x <- w$x / 1000
    w
  }   # plot absolute ages in Ma, periods stay in kyr
  wr_wavelet <- function(x, y, lower, upper, omega = 8, dj = 1 / 50) {
    o <- order(x)
    x <- x[o]
    y <- y[o]
    y <- as.numeric(residuals(lm(y ~ x)))
    WaverideR::analyze_wavelet(data = cbind(x, y), dj = dj, lowerPeriod = lower, upperPeriod = upper,
        verbose = FALSE, omega_nr = omega)
  }
  # one plot_wavelet panel rendered to PNG (returns a magick image)
  pw_png <- function(wt, w_in, h_in, title = NULL, res = 300, ...) {
    f <- tempfile(fileext = ".png")
    png(f, width = w_in, height = h_in, units = "in", res = res, family = "sans")
    plot_wavelet_bands(wavelet = wt, n.levels = 100, palette_name = WT_PAL, color_brewer = "scico",
        useRaster = TRUE, keep_editable = FALSE, dev_new = FALSE, ...)
    dev.off()
    im <- image_read(f)
    if (!is.null(title)) {
      lab <- image_annotate(image_blank(image_info(im)$width, round(res / 3), "white"), title, size = round(res / 4.5),
          gravity = "west", location = paste0("+", round(res / 8), "+0"), weight = 700, font = "Helvetica")
      im <- image_append(c(lab, im), stack = TRUE)
    }
    im
  }
  base_png <- function(w_in, h_in, expr, res = 300) {
    ex <- substitute(expr)
    f <- tempfile(fileext = ".png")
    png(f, width = w_in, height = h_in, units = "in", res = res, family = "sans")
    eval(ex, parent.frame())
    dev.off()
    image_read(f)
  }
  save_img <- function(im, name) {
    image_write(im, file.path(FIG_DIR, paste0(name, ".png")), format = "png")
    image_write(im, file.path(FIG_DIR, paste0(name, ".pdf")), format = "pdf")
    cat("  wrote", name, "(WaverideR/batlowK)\n")
  }
  stack_imgs <- function(lst) {
    wl <- vector("list", length(lst))
    names(wl) <- names(lst)
    for (.k in seq_along(lst)) {
      wl[[.k]] <- image_info(lst[[.k]])$width
    }
    w <- max(unlist(wl))
    sc <- vector("list", length(lst))
    names(sc) <- names(lst)
    for (.k in seq_along(lst)) {
      sc[[.k]] <- image_scale(lst[[.k]], as.character(w))
    }
    image_append(do.call(c, sc), stack = TRUE)
  }

  # Figure 3 (A, B as WaverideR panels; C-G as before) ####
  qband <- local({
    .out <- NULL
    for (.k in seq_len(nrow(rt_P))) {
      .q <- quantile(rt_P[.k, ], c(.025, .975))
      if (is.null(.out)) {
        .out <- matrix(NA_real_, nrow(rt_P), length(.q), dimnames = list(rownames(rt_P), names(.q)))
      }
      .out[.k, ] <- .q
    }
    .out
  })
  lines_depth <- cbind(rt_depth, rt_mc_mean, qband)
  if (has_orig) {
    lines_depth <- cbind(lines_depth, approx(o_depth, o_mean, rt_depth, rule = 2)$y)
  }
  wA <- wr_wavelet(ca$depth, ca$value, 0.5, 160)
  upb_pts <- do.call(rbind, local({
    .out <- vector("list", nrow(upb_thk))
    for (.i in seq_len(nrow(upb_thk))) {
      z <- seq(upb_thk$d1[.i], upb_thk$d2[.i], length.out = max(3, round(abs(upb_thk$d2[.i] - upb_thk$d1[.i]) / 1.5)))
      .out[[.i]] <- cbind(z, upb_thk$thk[.i])
    }
    .out
  }))
  imA <- pw_png(wA, 14, 6.5, "A",
      periodlab = "Period (m)", x_lab = "Depth (m)", plot_dir = FALSE, add_lines = lines_depth, add_points = upb_pts,
      add_abline_v = c(upb$depth, HIATUS_D), add_data = TRUE, add_avg = TRUE)
  td_ca <- axis_tuned_series(ca$position, ca$value, fax, 2)
  td_ca$ft <- max(td_ca$time) - td_ca$time
  wB <- wr_wavelet(td_ca$ft, td_ca$value, 10, 3000)
  imB <- pw_png(wB, 14, 6.5, "B",
      periodlab = "Period (kyr)", x_lab = "Floating time (kyr, base = 0)", add_abline_h = c(20, 35, 95, 125, 405, 2400),
      add_abline_v = c(h_ft, h_ft + 296), add_data = TRUE, add_avg = TRUE)
  imC <- base_png(14, 9.5, {
    layout(matrix(c(1, 1, 2, 2, 3, 4), ncol = 2, byrow = TRUE), heights = c(.8, .8, 1))
    par(mar = c(4.2, 5.4, 2.2, 1), mgp = c(2.8, 0.6, 0), las = 1, tcl = -0.3, cex = 0.95)
    plet <- function(L) {
      mtext(L, side = 3, line = 0.4, adj = -0.07, font = 2, cex = 1.3)
    }
    zs <- function(v) (v - mean(v)) / sd(v)
    plot(td_ca$ft, zs(f100), type = "l", col = "grey40", xaxs = "i", xlab = "Floating time (kyr)", ylab = "Standardised Ca")
    plet("C")
    lines(td_ca$ft, zs(env), col = "black", lwd = 1.5)
    lines(td_ca$ft, zs(f405) * 1.5, col = "red", lwd = 2)
    rect(h_ft, par("usr")[3], h_ft + 296, par("usr")[4], col = adjustcolor("grey", .6), border = NA)
    plot(td_ca$ft, zs(f405), type = "l", col = "red", lwd = 2, xaxs = "i", xlab = "Floating time (kyr)", ylab = "Standardised Ca")
    plet("D")
    legend("top", bty = "n", horiz = TRUE, xpd = NA, inset = c(0, -0.16), lwd = 2, lty = c(1, 2), col = c("red", "black"), cex = 0.9,
        c("405-kyr band of Ca", sprintf("405-kyr band of the short-eccentricity envelope (r = %.2f)", r405)))
    lines(td_ca$ft, zs(e405), col = "black", lwd = 2, lty = 2)
    rect(h_ft, par("usr")[3], h_ft + 296, par("usr")[4], col = adjustcolor("grey", .6), border = NA)
    plot(rt_depth, rt_mc_mean, type = "n", log = "y", xlim = rev(range(rt_depth)), ylim = c(5, 200), xaxs = "i", xlab = "Depth (m)", ylab = "Tracked period (m)")
    plet("E")
    polygon(c(rt_depth, rev(rt_depth)), c(rt_mc_mean - 2 * rt_tot_sd, rev(rt_mc_mean + 2 * rt_tot_sd)), col = adjustcolor("skyblue", .5), border = NA)
    matlines(rt_depth, rt_P[, sample(ncol(rt_P), 20)], col = adjustcolor("grey30", .3), lty = 1)
    lines(rt_depth, rt_mc_mean, lwd = 2, col = "navy")
    if (has_orig) {
      lines(o_depth, o_mean, lwd = 2, col = "magenta", lty = 2)
    }
    segments(upb_thk$d1, upb_thk$thk, upb_thk$d2, upb_thk$thk, lwd = 3, col = "red")
    abline(v = HIATUS_D, lwd = 2, lty = 4, col = "darkorange")
    hk_all <- M$stage1$hiatus_kyr
    hk_acc <- M$models$astroMCBchron$H
    br <- seq(0, 600, by = 20)
    hist(pmin(hk_all, 599), breaks = br, col = "grey85", border = "white", freq = FALSE, xlab = "Hiatus duration (kyr)", main = "", ylim = c(0, 0.019))
    plet("F")
    hist(pmin(hk_acc, 599), breaks = br, col = adjustcolor("navy", .5), border = "white", freq = FALSE, add = TRUE)
    curve(dnorm(x, 296, 30.5), add = TRUE, lwd = 2, col = "red")
    legend("topright", bty = "n", cex = .85, inset = c(0, 0.02), fill = c("grey85", adjustcolor("navy", .5), NA), border = NA, lty = c(NA, NA, 1), col = c(NA, NA, "red"),
        c("prior draws", sprintf("astroMCBchron posterior (%.0f \u00b1 %.0f kyr, 2\u03c3)", mean(hk_acc), 2 * sd(hk_acc)), "prior (296 \u00b1 61 kyr, 2\u03c3)"))
      })
  save_img(stack_imgs(list(imA, imB, imC)), "Fig3_floating_time")

  # SI.3: each proxy in depth and floating time ####
  for (i in seq_along(px)) {
    nm <- names(px)[i]
    p <- px[[nm]]
    wd <- wr_wavelet(p$depth, p$value, 0.5, 160)
    a <- pw_png(wd, 14, 6.5, NULL,
        periodlab = "Period (m)", x_lab = "Depth (m)", plot_dir = FALSE, add_lines = lines_depth, add_abline_v = c(upb$depth, HIATUS_D),
        add_data = TRUE, add_avg = TRUE)
    td <- axis_tuned_series(p$position, p$value, fax, 2)
    td$ft <- max(td$time) - td$time
    wf <- wr_wavelet(td$ft, td$value, 10, 3000)
    b <- pw_png(wf, 14, 6.5, NULL, periodlab = "Period (kyr)",
        x_lab = "Floating time (kyr, base = 0)", add_abline_h = c(20, 35, 95, 125, 405, 2400),
        add_abline_v = c(h_ft, h_ft + 296), add_data = TRUE, add_avg = TRUE)
    save_img(stack_imgs(list(a, b)), sprintf("SI3_Fig%d_%s", i, safe(nm)))
  }

  # SI.4: each record in numerical time ####
  for (i in seq_along(td_all)) {
    nm <- names(td_all)[i]
    td <- td_all[[nm]]
    wt <- to_Ma(wr_wavelet(td$time, td$value, 10, 3000))
    save_img(pw_png(wt, 14, 6, NULL,
        periodlab = "Period (kyr)", x_lab = "Age (Ma)", plot_dir = FALSE, add_abline_h = c(95, 125, 405, 2400),
        add_abline_v = hi_age, add_data = TRUE, add_avg = TRUE), sprintf("SI4_Fig%d_%s", i, safe(nm)))
  }

  cat("done ->", FIG_DIR, "\n")

  invisible(TRUE)
}
# 2.17 405-kyr check of posterior draws ####
# 405-kyr peak of each raw proxy in individual joint posterior draws (tuned age model, no gamma bridge)
# check: 405-kyr peak in individual posterior draws; args = JOINT_DIR
step_check405_draws <- function(args = character(0)) {
  commandArgs <- function(trailingOnly = TRUE, ...) args   # replaces Rscript command-line arguments
  JD <- commandArgs(TRUE)[1]
  ND <- 40
  HD <- 271.7
  REF <- 318
  P <- readRDS(file.path(JD, "joint_post.rds"))
  tf <- function(z, th) c(0, cumsum(diff(z) * 405 / ((th[-1] + th[-length(th)]) / 2)))
  rt <- vector("list", 2)
  for (.i in 1:2) {
    rt[[.i]] <- readRDS(sprintf("retrack_auto_%d.rds", .i))
  }
  zU <- rt[[1]][[1]][, 1]
  zL <- rt[[2]][[1]][, 1]
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  set.seed(3)
  ii <- sample(length(P$post), ND)
  res <- list()
  for (d in ii) {
    cc <- P$AG[, which(P$curve_draw == d)[1]]                     # age-depth curve of posterior draw d (kyr)
    age <- function(z) approx(P$zg, cc, z, rule = 2)$y
    for (sg in 1:2) {
      zr <- if (sg == 1) { c(0, HD) } else { c(HD, REF) }
      for (nm in names(recs)) {
        r <- recs[[nm]]
        k <- r$depth > zr[1] + .05 & r$depth < zr[2] - .05 & is.finite(r$value)
        s <- spec(age(r$depth[k]), r$value[k], hi = if (sg == 1) { 2500 } else { 1200 })
        p4 <- peak_test(s, c(325, 485), 1.05)
        res[[length(res) + 1]] <- data.frame(segment = sg, proxy = nm, p405 = p4[["period"]], pass = !is.na(p4[["pass"]]) && p4[["pass"]] == 1)
      }
    }
  }
  R <- do.call(rbind, res)
  out <- aggregate(cbind(p405, pass) ~ segment + proxy, R, function(v) median(v, na.rm = TRUE), na.action = na.pass)
  out$pass_frac <- aggregate(pass ~ segment + proxy, R, mean)$pass
  out$pass <- NULL
  out$p405_q <- aggregate(p405 ~ segment + proxy, R, function(v) paste(round(quantile(v, c(.1, .9), na.rm = TRUE)), collapse = "-"), na.action = na.pass)$p405
  print(out[order(out$segment), ], row.names = FALSE)
  write.csv(out, file.path(JD, "check405_draws.csv"), row.names = FALSE)

  invisible(TRUE)
}
# 2.18 rebuilt V8 steps: model ensemble, Figure 4, final 405-kyr check ####
# step: joint-model ensemble -> altajme_models.rds (format used by all downstream steps)
# Rebuilt from make_v7_models.R: the v6 model file that served as template is replaced by
# objects built here from the input data (dates, proxies, mean floating axis, Bchron reference).
step_make_models_v8 <- function(JD = "joint_v8", OUT = "v8/out", retrack_files = c("retrack_auto_1.rds", "retrack_auto_2.rds"),
    bchron_MC = 5000, bchron_burn = 1500) {
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  REF <- 318
  HD <- 271.7
  ph <- seq(0, REF, by = 0.5)
  P <- readRDS(file.path(JD, "joint_post.rds"))
  L <- read.csv(file.path(JD, "joint_loo.csv"))
  # U-Pb dates (Cramer et al. 2026, Table 1); all eight beds (version 2)
  upb <- data.frame(depth = c(56.85, 62.83, 134.00, 194.28, 230.07, 268.30, 280.75, 313.13),
      name = c("Djupvik", "", "Grotlingbo", "", "", "", "Ireviken", ""),
      age_Ma = c(427.01, 426.90, 427.42, 428.94, 430.24, 430.81, 431.44, 432.49),
      X = c(0.26, 0.13, 0.07, 0.06, 0.09, 0.20, 0.08, 0.09), Y = c(0.29, 0.18, 0.14, 0.14, 0.15, 0.24, 0.15, 0.15),
      Z = c(0.55, 0.48, 0.47, 0.47, 0.47, 0.51, 0.47, 0.48), half_thick_m = 0.005,
      stringsAsFactors = FALSE)
  upb$id <- sprintf("ALT_%.2f%s", upb$depth, ifelse(upb$name == "", "", paste0("_", upb$name)))
  upb$age_kyr <- upb$age_Ma * 1000
  upb$sd_kyr <- upb$X / 2 * 1000
  upb$height <- depth_to_height(upb$depth, REF)
  # proxies (V5 set + Gr, 15-cm rolling mean) and the mean floating axis of the input track
  proxies <- build_v5_proxies("Altajme_XRF_ash_removed.csv", REF, 0.15, gr = read_gr_log("gr_log1_ash_removed.csv"))
  rd <- vector("list", length(retrack_files))
  for (.i_rd in seq_along(retrack_files)) {
    .r_rd <- readRDS(retrack_files[[.i_rd]])
    .s_rd <- as.data.frame(.r_rd[[1]])
    rd[[.i_rd]] <- data.frame(depth = .s_rd[[1]], freq = .s_rd[[2]])
  }
  tr <- do.call(rbind, rd)
  tr <- tr[order(tr$depth), ]
  tr <- tr[!duplicated(tr$depth) & is.finite(tr$freq) & tr$freq > 0, ]
  tr$height <- depth_to_height(tr$depth, REF)
  tr <- tr[order(tr$height), ]
  fax <- build_floating_time_axis_hiatus(tr$height, 1 / tr$freq, 405,
      hiatuses = data.frame(position = depth_to_height(HD, REF), duration_kyr = 296))
  # Bchron reference with the same seven dates (cached)
  bfile <- file.path(OUT, "model_bchron_8dates_cm.rds")
  if (file.exists(bfile)) {
    b0 <- readRDS(bfile)
  } else {
    set.seed(1338)
    invisible(capture.output(b0 <- ageModel(ages = upb$age_kyr, ageSds = upb$sd_kyr, positions = upb$height, ids = upb$id,
        positionThicknesses = upb$half_thick_m, predictPositions = ph, MC = bchron_MC, burn = bchron_burn)))
    b0$model <- b0$model[, bchron_burn:ncol(b0$model)]
    b0$burn <- 1
    if (!is.null(b0$thetas)) {
      b0$thetas <- b0$thetas[bchron_burn:nrow(b0$thetas), ]
    }
    b0$likelihoods <- NULL
    b0$ageGrid <- NULL
    saveRDS(b0, bfile)
  }
  M <- list(upb = upb, proxies = proxies, floating_axis = fax, ref_depth = REF, hiatus_depth = HD, predict_h = ph,
      stage1 = data.frame(hiatus_kyr = {
    set.seed(1)
    h <- rnorm(4000, 296, 30.5)
    h[h > 0]
      }))   # hiatus prior (Fig. 3F)
  ri <- match(round(REF - ph, 2), round(P$zg, 2))
  mod <- P$AG[ri, ]
  colnames(mod) <- sprintf("j%05d", seq_len(ncol(mod)))
  beds <- if (!is.null(P$beds)) { P$beds } else { c(62.83, 134.00, 194.28, 230.07, 268.30, 280.75, 313.13) }
  ids <- upb$id[match(beds, upb$depth)]
  oo <- order(REF - beds)
  cd <- if (is.null(P$curve_draw)) { seq_len(ncol(P$AG)) } else { P$curve_draw }     # posterior draw behind every ensemble curve
  th <- P$PA[cd, oo, drop = FALSE]
  colnames(th) <- ids[oo]
  .H_l <- vector("list", length(P$post))
  .k_l <- vector("list", length(P$post))
  for (.i_post in seq_along(P$post)) {
    .H_l[.i_post] <- list(P$post[[.i_post]][["H"]])
    .k_l[.i_post] <- list(P$post[[.i_post]][["k"]])
  }
  names(.H_l) <- names(P$post)
  names(.k_l) <- names(P$post)
  H <- simplify2array(.H_l, higher = FALSE)[cd]
  kk <- simplify2array(.k_l, higher = FALSE)[cd]
  m8 <- list(model = mod, predictPositions = ph, burn = 1, MC = ncol(mod), thetas = th, H = H, kappa = rep(NA, ncol(mod)),
      axis = cbind(track = kk, hiatus_kyr = H), ids = ids[oo])
  M$models <- list(Bchron = b0, anchored_unfiltered = m8, astroMCBchron = m8)
  M$axis_bank_draws <- m8$axis
  bat <- function(model, d) {
    mm <- model$model
    out <- numeric(ncol(mm))
    for (cc in seq_len(ncol(mm))) {
      out[cc] <- approx(model$predictPositions, mm[, cc], REF - d)$y
    }
    names(out) <- colnames(mm)
    out
  }
  dd_l <- vector("list", length(beds))
  for (i in seq_along(beds)) {
    u <- upb[upb$depth == beds[i], ]
    po <- P$PA[, i]
    en <- bat(m8, beds[i])
    bc <- bat(b0, beds[i])
    l <- L[L$bed == beds[i], ]
    dd_l[[i]] <- data.frame(id = u$id, depth_m = beds[i], upb_Ma = u$age_Ma, upb_2sd_kyr = round(2 * u$sd_kyr), bchron_2sd_kyr = round(2 * sd(bc)), post_Ma = round(mean(po) / 1000, 4),
        post_2sd_kyr = round(2 * sd(po)), post_p95_half_kyr = round(diff(quantile(po, c(.025, .975))) / 2), shift_kyr = round(mean(po) - u$age_kyr),
        shift_in_sd = round((mean(po) - u$age_kyr) / u$sd_kyr, 2), sd_ratio_post_over_upb = round(sd(po) / u$sd_kyr, 2), ensemble_2sd_at_bed_kyr = round(2 * sd(en)),
        loo_pred_Ma = l$loo_pred_Ma, loo_2sd_kyr = round(2 * l$loo_1sd_kyr), `loo_p2.5_Ma` = round(l$loo_pred_Ma - 1.96 * l$loo_1sd_kyr / 1000, 3),
        `loo_p97.5_Ma` = round(l$loo_pred_Ma + 1.96 * l$loo_1sd_kyr / 1000, 3), loo_n = NA, loo_z = l$z, flag = ifelse(abs(l$z) > 2, "LOO misfit (|z|>2);", ""), check.names = FALSE)
  }
  dd <- do.call(rbind, dd_l)
  dd <- dd[order(-dd$depth_m), ]
  M$date_diagnostics <- dd
  set.seed(3)
  loo_l <- vector("list", length(beds))
  for (i in seq_along(beds)) {
    l <- L[L$bed == beds[i], ]
    loo_l[[i]] <- list(pred_draws = rnorm(500, l$loo_pred_Ma * 1000, l$loo_1sd_kyr))
  }
  M$loo <- setNames(loo_l, ids)
  M$joint <- list(stretch = P$S, tau = P$tau, tab = P$tab, stage1 = P$stage1, outlier_prob = P$outlier_prob, summary = P$summary,
      note = "joint Bayesian model, astroMCBchron method = gp (continuous-time Matern-3/2 GP rate model; outlier mixture, old tail, beta(1, 99); positive-support un-smeared 405-kyr track; two-tier Hilbert AM + 405-kyr orbital weighting)")
  saveRDS(M, file.path(OUT, "altajme_models.rds"))
  write.csv(dd, file.path(OUT, "upb_date_diagnostics.csv"), row.names = FALSE)
  rowf <- function(A, f) {
    out <- numeric(nrow(A))
    for (r in seq_len(nrow(A))) {
      out[r] <- f(A[r, ])
    }
    names(out) <- rownames(A)
    out
  }
  q <- function(model, nm) {
    A <- model$model
    data.frame(model = nm, depth_m = REF - model$predictPositions, age_Ma_mean = rowMeans(A) / 1000, age_Ma_median = rowf(A, median) / 1000,
        sd_kyr = rowf(A, sd), twosigma_kyr = 2 * rowf(A, sd), `age_Ma_p2.5` = rowf(A, function(v) quantile(v, .025)) / 1000,
        `age_Ma_p97.5` = rowf(A, function(v) quantile(v, .975)) / 1000,
        p95_width_kyr = rowf(A, function(v) diff(quantile(v, c(.025, .975)))), check.names = FALSE)
  }
  ad <- rbind(q(b0, "Bchron"), q(m8, "astroMCBchron"))
  if (!is.null(P$sd2_rb)) {   # reported 2 sd of the joint model: analytic (bridge noise-free) profile from step_joint_model
    k <- ad$model == "astroMCBchron"
    s2 <- approx(P$zg, P$sd2_rb, ad$depth_m[k], rule = 2)$y
    ad$sd_kyr[k] <- s2 / 2
    ad$twosigma_kyr[k] <- s2
  }
  write.csv(ad, file.path(OUT, "altajme_age_depth.csv"), row.names = FALSE)
  b <- ad[ad$model == "Bchron", ]
  a <- ad[ad$model == "astroMCBchron", ]
  k <- a$depth_m >= min(beds) & a$depth_m <= max(beds)
  imp2 <- 100 * (1 - a$twosigma_kyr / b$twosigma_kyr)
  imp95 <- 100 * (1 - a$p95_width_kyr / b$p95_width_kyr)
  write.csv(data.frame(depth_m = a$depth_m, improvement_2sigma_pct = imp2, improvement_p95_pct = imp95), file.path(OUT, "uncertainty_improvement.csv"), row.names = FALSE)
  cat(sprintf("uncertainty reduction vs Bchron (%.2f-%.2f m): 2 sd mean %.0f%% (median %.0f%%); 95%% range mean %.0f%% (median %.0f%%)\n", min(beds), max(beds),
      mean(imp2[k]), median(imp2[k]), mean(imp95[k]), median(imp95[k])))
  ivs <- sprintf("%.2f-%.2f m", beds[-length(beds)], beds[-1])
  us_in <- list(Bchron = b, astroMCBchron = a)
  us_l <- vector("list", length(us_in))
  names(us_l) <- names(us_in)
  for (.m_us in seq_along(us_in)) {
    .x_us <- us_in[[.m_us]]
    .v_us <- numeric(length(ivs))
    for (.i_us in seq_along(ivs)) {
      .v_us[.i_us] <- round(median(.x_us$twosigma_kyr[.x_us$depth_m > beds[.i_us] & .x_us$depth_m < beds[.i_us + 1]]))
    }
    us_l[[.m_us]] <- .v_us
  }
  us <- do.call(rbind, us_l)
  colnames(us) <- ivs
  print(us)
  write.csv(data.frame(model = rownames(us), measure = "2 sigma (kyr)", us, check.names = FALSE), file.path(OUT, "uncertainty_summary.csv"), row.names = FALSE)
  print(dd[, c("depth_m", "upb_Ma", "upb_2sd_kyr", "post_Ma", "post_2sd_kyr", "bchron_2sd_kyr", "loo_pred_Ma", "loo_z")], row.names = FALSE)
  invisible(M)
}
# step: 405-kyr check on the final age-depth mean (rebuilt check405_final.R)
step_check405_final <- function(file = "joint_v8/joint_age_depth.csv", out = "v8/out/check405_final.csv") {
  HD <- 271.7
  REF <- 318
  ad <- read.csv(file)
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  scr <- Sys.getenv("PROXY_SCREEN", "")
  res <- list()
  for (sg in 1:2) {
    zr <- if (sg == 1) { c(0, HD) } else { c(HD, REF) }
    u <- if (sg == 1) { ad$depth <= HD } else { ad$depth >= HD }
    for (nm in names(recs)) {
      r <- recs[[nm]]
      k <- r$depth > zr[1] + .05 & r$depth < zr[2] - .05 & is.finite(r$value)
      t <- approx(ad$depth[u], ad$mean_Ma[u] * 1000, r$depth[k], rule = 2)$y
      s <- spec(t, r$value[k], hi = if (sg == 1) { 2500 } else { 1200 })
      p4 <- peak_test(s, c(325, 485), 1.05)
      res[[length(res) + 1]] <- data.frame(segment = sg, proxy = nm, used = proxy_ok(nm, zr), p405_period = p4[["period"]], p405_ratio = p4[["ratio"]],
          pass = !is.na(p4[["pass"]]) && p4[["pass"]] == 1)
    }
  }
  R <- do.call(rbind, res)
  print(R, row.names = FALSE)
  write.csv(R, out, row.names = FALSE)
  invisible(R)
}
# 2.21 d13Ccarb rates of change and their astronomical phase on the MEAN age model (Tables 3-4, Figs. 5-6) ####
# d13Ccarb and D13C tuned with the mean astroMCBchron model, 1-kyr linear interpolation, astrochron::noLow (20/40/100/200 kyr),
# rate = first derivative; phase vs Ca short eccentricity (85-140 kyr, whole-record 405-kyr polarity) and obliquity (28-38 kyr).
# Run from the working folder (paths relative to it).
step_rates_meanmodel <- function() {
  suppressMessages(library(astrochron))
  # Rates of change on the records tuned with the MEAN astroMCBchron age model (astrochron::noLow smoother)
  suppressMessages(library(astrochron))
  iso <- read_isotopes("d13c_carb.csv", "carbon_isotopes_filtered.csv")
  M <- readRDS("v8/out/altajme_models.rds")
  REF <- M$ref_depth
  HD <- M$hiatus_depth
  mc <- rowMeans(M$models$astroMCBchron$model)
  hp <- M$models$astroMCBchron$predictPositions
  age_of <- function(d, side) {
    k <- if (side == "up") { hp > REF - HD } else { hp < REF - HD }
    approx(hp[k], mc[k], REF - d, rule = 2)$y
  }
  series <- function(depth, value, side, W) {
    k <- if (side == "up") { depth < HD } else { depth > HD }
    a <- age_of(depth[k], side)
    v <- value[k]
    o <- order(a)
    a <- a[o]
    v <- v[o]
    kk <- !duplicated(a)
    lin <- linterp(data.frame(a[kk], v[kk]), 1, genplot = FALSE, verbose = FALSE)
    sm <- noLow(lin, smooth = min(1, W / diff(range(lin[, 1]))), output = 2, genplot = FALSE, verbose = FALSE)[, 2]   # astrochron::noLow
    g <- lin[, 1]
    r <- c(NA, -(sm[3:length(g)] - sm[1:(length(g) - 2)]) / 2, NA)
    data.frame(age = g, value = lin[, 2], smooth = sm, rate = r, depth = approx(a[kk], depth[k][o][kk], g)$y)
  }
  EV <- data.frame(event = c("Ireviken CIE, rise below the hiatus (296.5-271.7 m)", "Ireviken CIE, peak and falling limb (271.7-230.72 m)",
      "Mulde CIE, rising limb (137.5-110 m)", "Mulde CIE (137.5-0 m)"),
      bot = c(296.5, 271.7, 137.5, 137.5), top = c(271.75, 230.72, 110, 0), side = c("lo", "up", "up", "up"))
  out <- list()
  keep <- list()
  for (rec in c("d13Ccarb", "D13C")) {
    for (W in c(20, 40, 100, 200)) {
      d <- if (rec == "d13Ccarb") { iso$carb } else { iso$org }
      v <- if (rec == "d13Ccarb") { d$d13Ccarb } else { d$D13C }
      S <- vector("list", 2)
      names(S) <- c("lo", "up")
      for (.side in c("lo", "up")) {
        S[[.side]] <- series(d$depth, v, .side, W)
      }
      keep[[paste(rec, W)]] <- S
      for (i in seq_len(nrow(EV))) {
        s <- S[[EV$side[i]]]
        w <- which(s$depth <= EV$bot[i] & s$depth >= EV$top[i] & is.finite(s$rate))
        if (!length(w)) {
          next
        }
        j <- w[which.max(s$rate[w])]
        jn <- w[which.min(s$rate[w])]
        out[[length(out) + 1]] <- data.frame(series = rec, window_kyr = W, event = EV$event[i], max_rate = round(s$rate[j], 4), age_Ma = round(s$age[j] / 1000, 3),
            depth_m = round(s$depth[j], 2), min_rate = round(s$rate[jn], 4))
      }
    }
  }
  o <- do.call(rbind, out)
  print(o, row.names = FALSE)
  write.csv(o, "v8/out/isotope_rate_maxima_meanmodel.csv", row.names = FALSE)
  saveRDS(keep, "v8/out/isotope_rates_meanmodel.rds")

  # mean-model noLow curve (100 kyr) into the columns used by the manuscript figures
  x <- read.csv("v8/out/d13Ccarb_time_and_rate.csv")
  s1 <- rbind(keep[["d13Ccarb 100"]]$lo, keep[["d13Ccarb 100"]]$up)
  s1 <- s1[order(s1$age), ]
  gap <- x$age_kyr > max(keep[["d13Ccarb 100"]]$up$age) & x$age_kyr < min(keep[["d13Ccarb 100"]]$lo$age)
  x$d13Ccarb_meanmodel <- approx(s1$age, s1$smooth, x$age_kyr)$y
  x$rate_meanmodel <- approx(s1$age, s1$rate, x$age_kyr)$y
  x$d13Ccarb_meanmodel[gap] <- NA
  x$rate_meanmodel[gap] <- NA
  write.csv(x, "v8/out/d13Ccarb_time_and_rate.csv", row.names = FALSE)
  invisible(TRUE)
}
step_phase_meanmodel <- function(args = c("v8/out", ".")) {
  commandArgs <- function(trailingOnly = TRUE, ...) args
  # Sensitivity of the d13Ccarb rate-of-change vs eccentricity phase relationship
  # grid: LOWESS window x short-eccentricity band x edge handling x eccentricity reference x stratigraphic window
  # over posterior astroMCBchron age models.
  # Rscript rate_phase_sensitivity.R MODEL_DIR DATA_DIR N_DRAWS OUT_RDS
  args <- commandArgs(TRUE)
  MD <- args[1]
  DD <- args[2]
  ND <- as.integer(args[3])
  OUT <- args[4]
  suppressMessages(library(parallel))
  set.seed(11)

  .bp0 <- function(x, dt, lo, hi, taper_frac = 0.25) {
    n <- length(x)
    x <- x - mean(x)
    x <- as.numeric(residuals(lm(x ~ seq_len(n))))
    X <- fft(x)
    k <- 0:(n - 1)
    af <- pmin(k, n - k) / (n * dt)
    flo <- 1 / hi
    fhi <- 1 / lo
    tw <- taper_frac * (fhi - flo)
    w <- numeric(n)
    w[af >= flo & af <= fhi] <- 1
    a <- af < flo & af > flo - tw
    w[a] <- 0.5 * (1 - cos(pi * (af[a] - (flo - tw)) / tw))
    b <- af > fhi & af < fhi + tw
    w[b] <- 0.5 * (1 + cos(pi * (af[b] - fhi) / tw))
    Re(fft(X * w, inverse = TRUE)) / n
  }
  .an0 <- function(x) {
    n <- length(x)
    X <- fft(x)
    h <- numeric(n)
    h[1] <- 1
    if (n %% 2 == 0) {
      h[2:(n / 2)] <- 2
      h[n / 2 + 1] <- 1
    } else {
      h[2:((n + 1) / 2)] <- 2
    }
    fft(X * h, inverse = TRUE) / n
  }
  # mirror padding (reduces filter edge effects); pad = 0 -> plain FFT filter
  padf <- function(x, f, pad) {
    if (pad == 0) {
      return(f(x))
    }
    n <- length(x)
    p <- min(pad, n - 1)
    y <- c(rev(x[2:(p + 1)]), x, rev(x[(n - p):(n - 1)]))
    f(y)[(p + 1):(p + n)]
  }
  BP   <- function(x, b, pad) padf(x, function(y) .bp0(y, 1, b[1], b[2]), pad)
  ENV  <- function(x, pad) padf(x, function(y) Mod(.an0(y)), pad)
  PHS  <- function(x, pad) padf(x, function(y) Arg(.an0(y)), pad)
  z <- function(v) (v - mean(v)) / sd(v)

  M <- readRDS(file.path(MD, "altajme_models.rds"))
  REF <- M$ref_depth
  HD <- M$hiatus_depth
  hH <- REF - HD
  A <- M$models$astroMCBchron$model
  hp <- M$models$astroMCBchron$predictPositions
  px <- M$proxies
  cb <- read.csv(file.path(DD, "d13c_carb.csv"))
  names(cb)[1:2] <- c("depth", "d13C")
  cb <- cb[is.finite(cb$d13C) & cb$depth <= REF, ]

  PREC <- c(14, 26)
  E405 <- c(324, 506)
  TRIM <- 150
  LOW <- c(20, 40, 60, 100)
  BANDS <- list(`85-145` = c(85, 145), `80-150` = c(80, 150), `90-115` = c(90, 115), `110-150` = c(110, 150), `95-135` = c(95, 135))
  MODES <- c("segment_trim", "segment_mirror", "continuous")
  WIN <- data.frame(win = c("W1 baseline (318-296.5 m)", "W2 early rise (296.5-284 m)", "W3 main rise (284-271.7 m)", "W2+3 whole rise (296.5-271.7 m)",
      "W4 peak+falling limb (271.7-231 m)", "W5 inter-event (231-145.4 m)", "W6 Mulde early (145.4-96 m)", "W7 Mulde late (96-0 m)"),
      bot = c(318, 296.5, 284, 296.5, 271.7, 231, 145.4, 96), top = c(296.5, 284, 271.75, 271.75, 231, 145.4, 96, 0),
      seg = c("below", "below", "below", "below", "above", "above", "above", "above"))
  segs <- list(above = c(0, HD), below = c(HD, REF))

  tune <- function(curve, seg) {
    hs <- sort(REF - seg)
    use <- hp >= hs[1] & hp <= hs[2]
    if (seg[2] <= HD + 1e-9) {
      use <- use & hp > hH
    } else {
      use <- use & hp < hH
    }
    hh <- hp[use]
    aa <- curve[use]
    g <- seq(ceiling(min(aa)), floor(max(aa)), 1)
    fa <- function(h) approx(hh, aa, h, rule = 2)$y
    P <- matrix(NA_real_, length(g), length(px), dimnames = list(NULL, names(px)))
    for (.j_px in seq_along(px)) {
      .p <- px[[.j_px]]
      .s <- .p$depth >= seg[1] & .p$depth <= seg[2]
      .a <- fa(.p$position[.s])
      .o <- order(.a)
      .k <- !duplicated(.a[.o])
      P[, .j_px] <- approx(.a[.o][.k], .p$value[.s][.o][.k], g, rule = 2)$y
    }
    s <- cb$depth >= seg[1] & cb$depth <= seg[2]
    a <- fa(REF - cb$depth[s])
    o <- order(a)
    k <- !duplicated(a[o])
    d13 <- approx(a[o][k], cb$d13C[s][o][k], g, rule = 2)$y
    R <- matrix(NA_real_, length(g), length(LOW))
    for (.j_low in seq_along(LOW)) {
      sm <- lowess(g, d13, f = min(1, LOW[.j_low] / diff(range(g))), iter = 0, delta = 0)$y
      r <- c(NA, -(sm[3:length(g)] - sm[1:(length(g) - 2)]) / 2, NA)
      r[1] <- r[2]
      r[length(r)] <- r[length(r) - 1]
      R[, .j_low] <- r
    }
    colnames(R) <- LOW
    list(g = g, P = P, R = R, age_of = function(d) fa(REF - d))
  }

  # references for one series set (P = proxy matrix on grid g), band b, padding pad, and keep mask for polarity tests
  refs_for <- function(P, b, pad, keep, pol_above = NULL) {
    D <- E <- NULL
    pol <- matrix(NA, ncol(P), 2, dimnames = list(colnames(P), c("prec", "e405")))
    for (j in seq_len(ncol(P))) {
      v <- P[, j]
      d <- BP(v, b, pad)
      e <- BP(ENV(BP(v, PREC, pad), pad), b, pad)
      d4 <- BP(v, E405, pad)
      e4 <- BP(ENV(d, pad), E405, pad)
      pol[j, ] <- c(cor(d[keep], e[keep]), cor(d4[keep], e4[keep]))
      D <- cbind(D, z(d))
      E <- cbind(E, z(e))
    }
    colnames(D) <- colnames(E) <- colnames(P)
    out <- list(AM_all = rowMeans(E))
    for (nm in colnames(P)) {
      out[[paste0("AM_", nm)]] <- E[, nm]
    }
    for (nm in colnames(P)) {
      out[[paste0("DIRprec_", nm)]] <- sign(pol[nm, "prec"]) * D[, nm]
    }
    for (nm in colnames(P)) {
      out[[paste0("DIR405_", nm)]] <- sign(pol[nm, "e405"]) * D[, nm]
    }
    pa <- if (is.null(pol_above)) { pol[, "e405"] } else { pol_above }
    for (nm in colnames(P)) {
      out[[paste0("DIR405up_", nm)]] <- sign(pa[nm]) * D[, nm]
    }
    out$CONSprec <- rowMeans(sweep(D, 2, sign(pol[, "prec"]), "*"))
    out$CONS405 <- rowMeans(sweep(D, 2, sign(pol[, "e405"]), "*"))
    out$CONS405up <- rowMeans(sweep(D, 2, sign(pa), "*"))
    list(refs = out, pol = pol)
  }

  one_draw <- function(j) {
    cur <- A[, j]
    TU <- vector("list", length(segs))
    names(TU) <- names(segs)
    for (.sg in seq_along(segs)) {
      TU[[.sg]] <- tune(cur, segs[[.sg]])
    }
    res <- list()
    POL <- list()
    for (mode in MODES) {
      if (mode == "continuous") {        # whole record on one grid, gap bridged linearly (as in Fig. 6E)
        gA <- TU$above$g
        gB <- TU$below$g
        g <- seq(min(gA), max(gB), 1)
        ina <- g <= max(gA)
        inb <- g >= min(gB)
        .cn <- colnames(TU$above$P)
        P <- matrix(NA_real_, length(g), length(.cn), dimnames = list(NULL, .cn))
        for (.j in seq_along(.cn)) {
          P[, .j] <- approx(c(gA, gB), c(TU$above$P[, .cn[.j]], TU$below$P[, .cn[.j]]), g, rule = 2)$y
        }
        .ln <- as.character(LOW)
        R <- matrix(NA_real_, length(g), length(.ln), dimnames = list(NULL, .ln))
        for (.j in seq_along(.ln)) {
          R[, .j] <- approx(c(gA, gB), c(TU$above$R[, .ln[.j]], TU$below$R[, .ln[.j]]), g, rule = 2)$y
        }
        sets <- list(all = list(g = g, P = P, R = R, keep = g > min(g) + TRIM & g < max(g) - TRIM & (ina | inb)))
      } else {
        pad <- if (mode == "segment_mirror") { 400 } else { 0 }
        sets <- vector("list", length(TU))
        names(sets) <- names(TU)
        for (.sg in seq_along(TU)) {
          .t <- TU[[.sg]]
          sets[[.sg]] <- list(g = .t$g, P = .t$P, R = .t$R, keep = .t$g > min(.t$g) + TRIM & .t$g < max(.t$g) - TRIM)
        }
      }
      pad <- if (mode == "segment_trim") { 0 } else { 400 }
      for (bn in names(BANDS)) {
        b <- BANDS[[bn]]
        pol_up <- NULL
        RF <- list()
        for (sn in c(if (mode == "continuous") { "all" } else { c("above", "below") })) {
          S <- sets[[sn]]
          rr <- refs_for(S$P, b, pad, S$keep, if (sn == "below") { pol_up } else { NULL })
          if (sn == "above") {
            pol_up <- rr$pol[, "e405"]
          }
          RF[[sn]] <- rr
          POL[[length(POL) + 1]] <- data.frame(draw = j, mode = mode, band = bn, set = sn, proxy = rownames(rr$pol), rr$pol, row.names = NULL)
        }
        PH <- vector("list", length(RF))
        names(PH) <- names(RF)
        for (.s_rf in seq_along(RF)) {
          .refs <- RF[[.s_rf]]$refs
          .ph <- vector("list", length(.refs))
          names(.ph) <- names(.refs)
          for (.r_rf in seq_along(.refs)) {
            .ph[[.r_rf]] <- PHS(.refs[[.r_rf]], pad = pad)
          }
          PH[[.s_rf]] <- .ph
        }
        RB <- vector("list", length(RF))
        .ln <- as.character(LOW)
        for (.s_rf in seq_along(RF)) {
          .Rs <- sets[[names(RF)[.s_rf]]]$R
          .rbm <- matrix(NA_real_, nrow(.Rs), length(.ln), dimnames = list(NULL, .ln))
          for (.j in seq_along(.ln)) {
            .rbm[, .j] <- BP(.Rs[, .ln[.j]], b, pad)
          }
          RB[[.s_rf]] <- .rbm
        }
        names(RB) <- names(RF)
        for (w in seq_len(nrow(WIN))) {
          sn <- if (mode == "continuous") { "all" } else { WIN$seg[w] }
          S <- sets[[sn]]
          rf <- RF[[sn]]$refs
          a <- sort(TU[[WIN$seg[w]]]$age_of(c(WIN$top[w], WIN$bot[w])))
          inw <- S$g >= a[1] & S$g <= a[2]
          ok <- inw & (if (mode == "segment_trim") { S$keep } else { TRUE })
          if (sum(ok) < 60) {
            next
          }
          wi <- which(ok)
          for (L in as.character(LOW)) {
            rate <- S$R[, L]
            rb <- RB[[sn]][, L]
            pk <- wi[which(diff(sign(diff(rb[wi]))) == -2) + 1]
            pkp <- pk[rate[pk] > 0]
            Rm <- numeric(length(rf))
            for (.r in seq_along(rf)) {
              Rm[.r] <- cor(rb[ok], rf[[.r]][ok])
            }
            names(Rm) <- names(rf)
            for (ri in seq_along(rf)) {
              ph <- PH[[sn]][[ri]]
              res[[length(res) + 1]] <- c(mode = match(mode, MODES), band = match(bn, names(BANDS)), L = as.numeric(L), win = w,
                  ref = ri, r = Rm[ri],
                  n_pk = length(pk), f_min_all = if (length(pk)) { mean(abs(ph[pk]) > pi / 2) } else { NA },
                  n_pkp = length(pkp), f_min_pos = if (length(pkp)) { mean(abs(ph[pkp]) > pi / 2) } else { NA },
                  c_pos = if (length(pkp)) { sum(cos(ph[pkp])) } else { NA }, s_pos = if (length(pkp)) { sum(sin(ph[pkp])) } else { NA }, len = sum(ok))
            }
          }
        }
      }
    }
    list(res = do.call(rbind, res), pol = do.call(rbind, POL))
  }
  B100 <- c(85, 140)
  OBL <- c(28, 38)
  B173 <- c(150, 200)
  RT <- readRDS("v8/out/isotope_rates_meanmodel.rds")
  cur <- rowMeans(A)
  TU <- vector("list", length(segs))
  names(TU) <- names(segs)
  for (.sg in seq_along(segs)) {
    TU[[.sg]] <- tune(cur, segs[[.sg]])
  }
  gA <- TU$above$g
  gB <- TU$below$g
  gW <- seq(min(gA), max(gB), 1)
  .cn <- colnames(TU$below$P)
  PW <- matrix(NA_real_, length(gW), length(.cn), dimnames = list(NULL, .cn))
  for (.j in seq_along(.cn)) {
    PW[, .j] <- approx(c(gA, gB), c(TU$above$P[, .cn[.j]], TU$below$P[, .cn[.j]]), gW, rule = 2)$y
  }
  kW <- gW > min(gW) + 150 & gW < max(gW) - 150 & (gW <= max(gA) | gW >= min(gB))
  .cn <- colnames(PW)
  pol <- numeric(length(.cn))
  for (.j in seq_along(.cn)) {
    .v <- PW[, .cn[.j]]
    .d <- BP(.v, B100, 400)
    pol[.j] <- cor(BP(.v, c(324, 506), 400)[kW], BP(ENV(.d, 400), c(324, 506), 400)[kW])
  }
  names(pol) <- .cn
  rate_on <- function(W, side, g) {
    s <- RT[[paste("d13Ccarb", W)]][[side]]
    approx(s$age, s$rate, g, rule = 2)$y
  }
  W <- data.frame(win = c("early rise", "main rise", "whole rise", "peak+falling limb"), bot = c(296.5, 284, 296.5, 271.7), top = c(284, 271.75, 271.75, 231),
      seg = c("below", "below", "below", "above"), side = c("lo", "lo", "lo", "up"))
  pos <- function(e, i, g) {
    mn <- which(diff(sign(diff(e))) == 2) + 1
    mx <- which(diff(sign(diff(e))) == -2) + 1
    om <- mn[mn > i]
    ox <- mx[mx > i]
    if (!length(om)) {
      return(c(lag = NA, rising = NA))
    }
    m1 <- min(om)
    x1 <- if (length(ox)) { min(ox) } else { Inf }
    c(lag = g[m1] - g[i], rising = as.numeric(m1 < x1))
  }
  rows <- list()
  peaks <- list()
  for (w in seq_len(nrow(W))) {
    t <- TU[[W$seg[w]]]
    g <- t$g
    R <- rate_on(40, W$side[w], g)
    rb <- BP(R, B100, 400)
    ecc <- sign(pol["Ca"]) * z(BP(t$P[, "Ca"], B100, 400))
    a <- sort(t$age_of(c(W$top[w], W$bot[w])))
    wi <- which(g >= a[1] & g <= a[2])
    pk <- wi[which(diff(sign(diff(rb[wi]))) == -2) + 1]
    pk <- pk[R[pk] > 0]
    .P_l <- vector("list", length(pk))
    for (.i_pk in seq_along(pk)) {
      .P_l[[.i_pk]] <- pos(ecc, pk[.i_pk], g)
    }
    P <- t(simplify2array(.P_l, higher = FALSE))
    ip <- wi[which.max(R[wi])]
    Q <- pos(ecc, ip, g)
    rows[[w]] <- data.frame(window = W$win[w], depth = sprintf("%g-%g", W$bot[w], W$top[w]), age = sprintf("%.2f-%.2f", a[2] / 1000, a[1] / 1000),
        r = round(cor(rb[wi], ecc[wi]), 2), n_max = length(pk), rising = sum(P[, "rising"], na.rm = TRUE), lag_med = round(median(P[, "lag"], na.rm = TRUE)),
        highest = round(R[ip], 4), highest_age = round(g[ip] / 1000, 3), highest_rising = Q["rising"], highest_lag = round(Q["lag"]))
  }
  tab <- do.call(rbind, rows)
  print(tab, row.names = FALSE)
  # per-proxy lag of the highest rate (rise window)
  t <- TU$below
  g <- t$g
  R <- rate_on(40, "lo", g)
  a <- sort(t$age_of(c(271.75, 296.5)))
  wi <- which(g >= a[1] & g <= a[2])
  ip <- wi[which.max(R[wi])]
  .nm_lag <- c("Ca", "Gr", "log(Si/Ca)", "Rb/Al", "Ti/Al")
  .lag_l <- vector("list", length(.nm_lag))
  for (.j in seq_along(.nm_lag)) {
    .e <- sign(pol[.nm_lag[.j]]) * z(BP(t$P[, .nm_lag[.j]], B100, 400))
    .lag_l[[.j]] <- pos(.e, ip, g)
  }
  names(.lag_l) <- .nm_lag
  lagp <- simplify2array(.lag_l, higher = FALSE)
  cat("\nhighest rate", round(R[ip], 4), "at", g[ip] / 1000, "Ma; position per proxy (lag after the preceding minimum, rising limb):\n")
  print(lagp)
  # obliquity (405-kyr polarity applied), rate obliquity component from noLow 20 kyr
  R20 <- rate_on(20, "lo", g)
  ro <- BP(R20, OBL, 400)
  OB <- sign(pol["Ca"]) * z(BP(t$P[, "Ca"], OBL, 400))
  .cn <- colnames(t$P)
  EN <- matrix(NA_real_, nrow(t$P), length(.cn), dimnames = list(NULL, .cn))
  for (.j in seq_along(.cn)) {
    EN[, .j] <- z(ENV(BP(t$P[, .cn[.j]], OBL, 400), 400))
  }
  a173 <- BP(rowMeans(EN), B173, 400)
  pko <- wi[which(diff(sign(diff(ro[wi]))) == -2) + 1]
  pko <- pko[R[pko] > 0]
  ob <- data.frame(r_rateobl_Caobl = round(cor(ro[wi], OB[wi]), 2), rate_obl_max_at_obl_min = sprintf("%d/%d", sum(OB[pko] < 0), length(pko)),
      highest_at_obl_min = OB[ip] < 0, highest_in_173_node = a173[ip] < 0, onset_in_173_node = a173[which.min(abs(g - t$age_of(296.5)))] < 0)
  cat("\nobliquity:\n")
  print(ob, row.names = FALSE)
  cat("\n405-kyr polarity (whole record):\n")
  print(round(pol, 2))
  saveRDS(list(tab = tab, lagp = lagp, ob = ob, pol = pol), "v8/out/rate_phase_meanmodel.rds")
  write.csv(tab, "v8/out/rate_phase_meanmodel.csv", row.names = FALSE)
  invisible(TRUE)
}
# step 1c (v9): one connected 405-kyr input track per segment ####
# For each consensus proxy, the mean period track follows the wavelet ridge along the consensus guide (WaverideR
# completed_series) and is smoothed in log-period space with astrochron::noLow. The multi-proxy track is the geometric mean of
# these proxy tracks. Its 1,000 realisations combine the spread between the proxies (random Dirichlet weights) and the
# analytical resolution of the Morlet wavelet divided by sqrt(n proxies), as a smooth multiplicative perturbation correlated
# over one 405-kyr cycle. No interval is tracked separately.
step_retrack_cs_general <- function(nsim = 1000, dz = 0.05, smooth = 0.1) {
  HD <- 271.7
  REF <- 318
  dir.create("retrack_cs", showWarnings = FALSE)
  own <- c("Ti/Al" = "Ti_Al", "Si/Al" = "Si_Al", "log(Si/Ca)" = "Si_Ca", "log(Al/K)" = "Al_K", "log(Ti/K)" = "Ti_K", "Rb/Al" = "Rb_Al", "Ca" = "Ca", "Gr" = "Gr")
  R <- read.csv("retrack_auto/retrack_auto_summary.csv")
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  sdf <- morlet_sd_fraction(8)
  out <- list()
  for (sg in 1:2) {
    pp <- R$proxy[R$segment == sg & R$consensus]
    zr <- if (sg == 1) { c(0, HD) } else { c(HD, REF) }
    hi <- if (sg == 1) { 220 } else { 60 }
    x <- seq(zr[1], zr[2], by = dz)
    file.copy(sprintf("retrack_auto_%d.rds", sg), sprintf("retrack_hmm_%d.rds", sg), overwrite = TRUE)
    rt <- readRDS(sprintf("retrack_hmm_%d.rds", sg))
    guide <- cbind(x, approx(rt[[1]][, 1], exp(rowMeans(log(rt[[2]]))), x, rule = 2)$y)
    trk <- matrix(NA_real_, length(x), length(pp), dimnames = list(NULL, pp))
    for (it in seq_along(pp)) {
      r <- recs[[pp[it]]]
      k <- is.finite(r$value) & r$depth >= zr[1] - 1 & r$depth <= zr[2] + 1
      d <- r$depth[k]
      v <- as.numeric(stats::residuals(stats::lm(r$value[k] ~ d)))
      w <- WaverideR::analyze_wavelet(cbind(d, v), dj = 1 / 40, lowerPeriod = 2, upperPeriod = hi, verbose = FALSE, omega_nr = 8)
      cs <- WaverideR::completed_series(scalogram = w, tracked_curve = guide, period_up = 1.2, period_down = 0.8, extrapolate = TRUE, genplot = FALSE)
      cv <- approx(cs[, 1], cs[, 2], x, rule = 2, ties = mean)$y
      s <- exp(astrochron::noLow(data.frame(x, log(cv)), smooth = smooth, output = 2, genplot = FALSE, verbose = FALSE)[, 2])
      saveRDS(list(depth = x, mean = s, completed = cv), file.path("retrack_cs", sprintf("track_%d_%s.rds", sg, own[[pp[it]]])))
      trk[, it] <- s
    }
    L <- log(trk)
    n <- ncol(L)
    cn <- exp(rowMeans(L))
    set.seed(1337)
    W <- matrix(stats::rexp(n * nsim), n)
    for (j in seq_len(nsim)) {
      W[, j] <- W[, j] / sum(W[, j])
    }
    uc <- c(0, cumsum(diff(x) / ((cn[-1] + cn[-length(cn)]) / 2)))
    nds <- seq(-1, ceiling(max(uc)) + 1, by = 1)
    Pm <- matrix(NA_real_, length(x), nsim)
    for (jm in seq_len(nsim)) {
      Pm[, jm] <- exp(L %*% W[, jm] + stats::spline(nds, stats::rnorm(length(nds), 0, sdf / sqrt(n)), xout = uc)$y)
    }
    fq <- 1 / Pm
    sdq <- numeric(nrow(fq))
    for (iq in seq_len(nrow(fq))) {
      sdq[iq] <- sd(fq[iq, ])
    }
    saveRDS(list(cbind(depth = x, mean_freq = rowMeans(fq), sd = sdq), Pm), sprintf("retrack_auto_%d.rds", sg))
    dur <- function(per) {
      sum(diff(x) * 405 / ((per[-1] + per[-length(per)]) / 2))
    }
    dd <- numeric(nsim)
    for (jm in seq_len(nsim)) {
      dd[jm] <- dur(Pm[, jm])
    }
    pdur <- numeric(n)
    for (it in seq_len(n)) {
      pdur[it] <- dur(trk[, it])
    }
    out[[sg]] <- data.frame(segment = sg, proxies = paste(pp, collapse = ", "), guide_dur_kyr = round(dur(guide[, 2])),
        proxy_dur_kyr = paste(round(pdur), collapse = "/"), geomean_dur_kyr = round(dur(cn)), ens_dur_mean = round(mean(dd)), ens_dur_sd = round(sd(dd)))
    print(out[[sg]], row.names = FALSE)
  }
  write.csv(do.call(rbind, out), "retrack_cs/retrack_cs_summary.csv", row.names = FALSE)
  invisible(TRUE)
}

# step 5b (v9): Fig. 3 and Fig. B.1, the 405-kyr cycle extracted along the tracked period and the records in floating time ####
step_fig_tracking <- function(FIGD = "v8/out/figures_ms") {
  HD <- 271.7
  dir.create(FIGD, showWarnings = FALSE, recursive = TRUE)
  fit <- readRDS("joint_v8/astroMCBchron_fit.rds")$fit
  recs <- raw_records("Altajme_XRF_ash_removed.csv", "gr_log1_ash_removed.csv")
  U <- .jm_dates()
  H_MEAN <- mean(fit$hiatus[, 1])
  # Multi-proxy track: geometric mean and 2.5-97.5 % of the 1,000 realisations per segment ####
  trk <- list()
  for (sg in 1:2) {
    r <- readRDS(sprintf("retrack_auto_%d.rds", sg))
    P <- r[[2]]
    q <- matrix(NA_real_, nrow(P), 2)
    for (i in seq_len(nrow(P))) {
      q[i, ] <- quantile(P[i, ], c(0.025, 0.975))
    }
    trk[[sg]] <- data.frame(depth = r[[1]][, 1], mean = exp(rowMeans(log(P))), lo = q[, 1], hi = q[, 2])
  }
  period_at <- function(z) {
    out <- numeric(length(z))
    k <- z <= HD
    out[k] <- approx(trk[[1]]$depth, trk[[1]]$mean, z[k], rule = 2)$y
    out[!k] <- approx(trk[[2]]$depth, trk[[2]]$mean, z[!k], rule = 2)$y
    out
  }
  # floating time (kyr, base = 0, increasing upwards), hiatus at its posterior mean
  ft_of <- function(z) {
    out <- numeric(length(z))
    for (sg in 1:2) {
      tr <- trk[[sg]]
      tt <- c(0, cumsum(diff(tr$depth) * 405 / ((tr$mean[-1] + tr$mean[-nrow(tr)]) / 2)))
      k <- if (sg == 1) { z <= HD } else { z > HD }
      base <- if (sg == 2) { max(tt) } else { 0 }
      if (sg == 2) {
        out[k] <- max(tt) - approx(tr$depth, tt, z[k], rule = 2)$y
      } else {
        out[k] <- approx(tr$depth, tt, z[k], rule = 2)$y
      }
    }
    below_span <- max(c(0, cumsum(diff(trk[[2]]$depth) * 405 / ((trk[[2]]$mean[-1] + trk[[2]]$mean[-nrow(trk[[2]])]) / 2))))
    above <- z <= HD
    out[above] <- below_span + H_MEAN + (max(out[above]) - out[above])
    out
  }
  # U-Pb-implied 405-kyr thickness between neighbouring dated beds on the same side of the hiatus
  o <- order(U$position)
  UB <- U[o, ]
  upb_thk <- NULL
  for (i in seq_len(nrow(UB) - 1)) {
    if ((UB$position[i] <= HD) == (UB$position[i + 1] <= HD)) {
      upb_thk <- rbind(upb_thk, data.frame(d1 = UB$position[i], d2 = UB$position[i + 1],
          thk = (UB$position[i + 1] - UB$position[i]) * 405 / (1000 * (UB$age[i + 1] - UB$age[i]))))
    }
  }

  # 405-kyr cycle extracted along the tracked period (WaverideR), per segment ####
  extract_405 <- function(rec) {
    out <- NULL
    for (sg in 1:2) {
      zr <- if (sg == 1) { c(0, HD) } else { c(HD, 318) }
      k <- is.finite(rec$value) & rec$depth >= zr[1] & rec$depth <= zr[2]
      d <- rec$depth[k]
      v <- as.numeric(residuals(lm(rec$value[k] ~ d)))
      w <- analyze_wavelet(cbind(d, v), dj = 1 / 40, lowerPeriod = 2, upperPeriod = if (sg == 1) { 220 } else { 60 }, verbose = FALSE, omega_nr = 8)
      tc <- cbind(d, period_at(d))
      e <- extract_signal(tracked_cycle_curve = tc, wavelet = w, period_up = 1.2, period_down = 0.8, add_mean = FALSE,
          tracked_cycle_period = 405, extract_cycle = 405, plot_residual = FALSE)
      out <- rbind(out, data.frame(depth = e[, 1], cyc = e[, 2], data = v, seg = sg))
    }
    out
  }
  # floating-time series and bandpass (85-140 and 324-506 kyr), per segment ####
  bands_ft <- function(rec) {
    out <- NULL
    for (sg in 1:2) {
      zr <- if (sg == 1) { c(0, HD) } else { c(HD, 318) }
      k <- is.finite(rec$value) & rec$depth >= zr[1] & rec$depth <= zr[2]
      tt <- ft_of(rec$depth[k])
      o <- order(tt)
      g <- seq(ceiling(min(tt)), floor(max(tt)), by = 1)
      y <- approx(tt[o], rec$value[k][o], g, ties = mean)$y
      y <- as.numeric(residuals(lm(y ~ g)))
      out <- rbind(out, data.frame(t = g, y = y, b100 = .bandpass_series(y, 1, 85, 140), b405 = .bandpass_series(y, 1, 324, 506), seg = sg))
    }
    out
  }

  # Figure helpers ####
  soft_fig <- function(name, w, h, expr) {
    pdf(NULL, width = w, height = h, family = "Helvetica", encoding = "WinAnsi", bg = "white")
    dev.control("enable")
    eval.parent(substitute(expr))
    p <- recordPlot()
    invisible(dev.off())
    pdf(file.path(FIGD, paste0(name, ".pdf")), width = w, height = h, onefile = FALSE, bg = "white", family = "Helvetica", encoding = "WinAnsi", useDingbats = FALSE)
    pp <- p
    pp[[1]] <- soft_hyphen(p[[1]])
    replayPlot(pp)
    invisible(dev.off())
    png(file.path(FIGD, paste0(name, ".png")), width = w, height = h, units = "in", res = 300, family = "sans", bg = "white")
    replayPlot(p)
    invisible(dev.off())
  }
  plet <- function(L) {
    mtext(L, 3, line = 0.2, adj = -0.06, font = 2, cex = 1)
  }
  seg_lines <- function(x, y, seg, ...) {
    for (sg in 1:2) {
      k <- seg == sg
      lines(x[k], y[k], ...)
    }
  }
  depth_cycle_panel <- function(E, ylab, L) {
    sc <- sd(E$data) / sd(E$cyc)
    plot(NA, xlim = c(318, 0), ylim = range(E$data, na.rm = TRUE), xaxs = "i", xlab = "Depth (m)", ylab = "")
    title(ylab = ylab, line = 3.8)
    abline(v = U$position, col = "#E6A8A0", lty = 3)
    abline(v = HD, col = "darkorange2", lty = 4, lwd = 1.2)
    seg_lines(E$depth, E$data, E$seg, col = "grey65", lwd = 0.4)
    seg_lines(E$depth, E$cyc * sc * 0.6, E$seg, col = "#B2182B", lwd = 1.6)
    plet(L)
  }
  ft_panel <- function(B, ylab, L) {
    sc <- sd(B$y)
    plot(NA, xlim = range(B$t), ylim = quantile(B$y, c(0.002, 0.998)) * 1.1, xaxs = "i", xlab = "Floating time (kyr, base = 0)", ylab = "")
    title(ylab = ylab, line = 3.8)
    rect(max(B$t[B$seg == 2]), par("usr")[3], min(B$t[B$seg == 1]), par("usr")[4], density = 18, col = "grey60", border = NA)
    seg_lines(B$t, B$y, B$seg, col = "grey70", lwd = 0.4)
    seg_lines(B$t, B$b100 / sd(B$b100) * sc * 0.6, B$seg, col = "#2166AC", lwd = 0.9)
    seg_lines(B$t, B$b405 / sd(B$b405) * sc * 0.9, B$seg, col = "#B2182B", lwd = 1.8)
    legend("topleft", bty = "n", horiz = TRUE, cex = 0.75, lwd = c(0.6, 1, 1.8), col = c("grey60", "#2166AC", "#B2182B"),
           legend = c("data", "short eccentricity (85-140 kyr)", "405-kyr (324-506 kyr)"))
    plet(L)
  }
  track_panel <- function(L) {
    plot(NA, xlim = c(318, 0), ylim = c(5, 220), log = "y", xaxs = "i", xlab = "Depth (m)", ylab = "405-kyr period (m)")
    for (sg in 1:2) {
      tr <- trk[[sg]]
      polygon(c(tr$depth, rev(tr$depth)), c(tr$lo, rev(tr$hi)), col = adjustcolor("#4F6FC4", 0.3), border = NA)
      lines(tr$depth, tr$mean, col = "#1F3A93", lwd = 1.8)
    }
    segments(upb_thk$d1, upb_thk$thk, upb_thk$d2, upb_thk$thk, col = "#B2182B", lwd = 2.6)
    abline(v = HD, col = "darkorange2", lty = 4, lwd = 1.2)
    legend("topleft", bty = "n", cex = 0.75, lwd = c(1.8, 8, 2.6), col = c("#1F3A93", adjustcolor("#4F6FC4", 0.3), "#B2182B"),
           legend = c("multi-proxy track (geometric mean)", "95% range of 1,000 realisations", "implied by the U-Pb dates"))
    plet(L)
  }

  # Fig. 3 ####
  rca <- recs$Ca
  rca$value <- rca$value / 1e4
  E_ca <- extract_405(rca)
  B_ca <- bands_ft(rca)
  H_post <- fit$hiatus[, 1]
  soft_fig("Fig3_floating_time", 7.2, 9.4, {
    layout(matrix(c(1, 2, 3, 4), ncol = 1), heights = c(1, 0.9, 1, 0.9))
    par(mar = c(3.8, 5.6, 1.6, 0.8), mgp = c(2.3, 0.6, 0), las = 1, tcl = -0.25, cex = 0.85)
    depth_cycle_panel(E_ca, "Ca (wt%, detrended)", "A")
    legend("topleft", bty = "n", horiz = TRUE, cex = 0.75, lwd = c(0.6, 1.6), col = c("grey60", "#B2182B"),
           legend = c("Ca", "405-kyr cycle extracted along the tracked period"))
    track_panel("B")
    ft_panel(B_ca, "Ca (wt%, detrended)", "C")
    xs <- seq(100, 500, 1)
    dp <- density(H_post, adjust = 1.2)
    plot(NA, xlim = c(150, 450), ylim = c(0, max(dp$y, dnorm(296, 296, 30.5)) * 1.1), xaxs = "i", yaxs = "i", xlab = "Duration of the hiatus at 271.7 m (kyr)", ylab = "")
    title(ylab = "Density", line = 3.8)
    polygon(c(dp$x, rev(dp$x)), c(dp$y, rep(0, length(dp$x))), col = adjustcolor("#1F3A93", 0.45), border = "#1F3A93")
    lines(xs, dnorm(xs, 296, 30.5), col = "#B2182B", lwd = 2)
    legend("topright", bty = "n", cex = 0.75, lwd = c(2, 8), col = c("#B2182B", adjustcolor("#1F3A93", 0.45)),
           legend = c(as.expression(bquote("prior from the 405-kyr cycles (296 \u00b1 61 kyr, 2" * sigma * ")")),
                      as.expression(bquote("posterior, " * .(format(length(H_post), big.mark = ",")) * " age models (" * .(sprintf("%.0f \u00b1 %.0f", mean(H_post), 2 * sd(H_post))) * " kyr, 2" * sigma * ")"))))
    plet("D")
  })

  # Fig. B.1 (Ti/Al) ####
  for (pr in names(recs)) {
    if (pr == "Ca") {
      next
    }
    E_ti <- extract_405(recs[[pr]])
    B_ti <- bands_ft(recs[[pr]])
    soft_fig(paste0("FigB1_tracking_", gsub("[^A-Za-z]", "_", pr)), 7.2, 5.6, {
    layout(matrix(1:2, ncol = 1))
    par(mar = c(3.8, 5.6, 1.6, 0.8), mgp = c(2.3, 0.6, 0), las = 1, tcl = -0.25, cex = 0.85)
    depth_cycle_panel(E_ti, paste(pr, "(detrended)"), "A")
    legend("topleft", bty = "n", horiz = TRUE, cex = 0.75, lwd = c(0.6, 1.6), col = c("grey60", "#B2182B"),
           legend = c(pr, "405-kyr cycle extracted along the tracked period"))
    ft_panel(B_ti, paste(pr, "(detrended)"), "B")
    })
  }
  cat("Fig. 3 and Fig. B.1 (all proxies) written; hiatus", round(mean(H_post)), "+/-", round(2 * sd(H_post)), "kyr\n")
  invisible(TRUE)
}

# 3. Run the workflow ####
# 3.0 working folder and inputs ####
dir.create(file.path(WORK_DIR, "wt_tracks"), recursive = TRUE, showWarnings = FALSE)
file.copy(XRF_FILE, file.path(WORK_DIR, "Altajme_XRF_reprocessed.csv"), overwrite = TRUE)
file.copy(GR_FILE, file.path(WORK_DIR, "gr_log1.csv"), overwrite = TRUE)                     # read_gr_log(): DEPTH, NGAM
# ash beds: remove the points inside each bed and within ASH_HALO of its boundaries (rows are dropped, nothing else changes)
remove_ash <- function(f_in, f_out, depth_col, shift = 0) {
  ash <- read.csv(ASH_FILE)
  top <- ifelse(is.finite(ash$top_m), ash$top_m, ash$depth) - ASH_HALO - 1e-6
  base <- ifelse(is.finite(ash$base_m), ash$base_m, ash$depth) + ASH_HALO + 1e-6
  txt <- readLines(f_in, warn = FALSE)
  d <- read.csv(f_in)[[depth_col]] + shift
  if (length(txt) != length(d) + 1) {
    stop("unexpected line count in ", f_in)
  }
  in_ash <- logical(length(d))
  for (i in seq_along(top)) {
    in_ash <- in_ash | (is.finite(d) & d >= top[i] & d <= base[i])
  }
  writeLines(txt[c(TRUE, !in_ash)], f_out)
  cat(basename(f_out), ":", sum(in_ash), "points removed at", length(top), "ash beds\n")
}
remove_ash(file.path(WORK_DIR, "Altajme_XRF_reprocessed.csv"), file.path(WORK_DIR, "Altajme_XRF_ash_removed.csv"), "depth_m")
remove_ash(file.path(WORK_DIR, "gr_log1.csv"), file.path(WORK_DIR, "gr_log1_ash_removed.csv"), "DEPTH", GR_DEPTH_SHIFT)
file.copy(D13C_CARB_FILE, file.path(WORK_DIR, "d13c_carb.csv"), overwrite = TRUE)
iso_x <- as.data.frame(readxl::read_excel(ISO_XLSX, sheet = 1))
write.csv(iso_x, file.path(WORK_DIR, "carbon_isotopes_filtered.csv"), row.names = FALSE)     # columns by position (read_isotopes)
trk <- list.files(TRACK_SRC_DIR, pattern = "_[12]_wt_track\\.csv$", full.names = TRUE)
file.copy(trk, file.path(WORK_DIR, "wt_tracks"), overwrite = TRUE)
for (f in c("retrack_1.rds", "retrack_2.rds")) {
  if (file.exists(file.path(TRACK_SRC_DIR, f))) {
    file.copy(file.path(TRACK_SRC_DIR, f), file.path(WORK_DIR, f), overwrite = TRUE)
  }
}
setwd(WORK_DIR)
WT_TRACK_DIR <- "wt_tracks"
cat(length(trk), "hand-made WaverideR track files;", nrow(read.csv("Altajme_XRF_reprocessed.csv")), "XRF rows\n")
OUT <- "v8/out"
FIGS <- file.path(OUT, "figures")
dir.create(FIGS, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUT, "figures_ms"), showWarnings = FALSE)
# 3.1 step 1: re-tracking and consensus track ####
step_retrack_auto()
step_retrack_combine()
step_retrack_cs_general(nsim = if (QUICK_TEST) { 5 } else { 1000 })
# 3.2 step 2: proxy screening ####
Sys.setenv(SCREEN_MODE = "mean", SCREEN_MINR = "1.05", SCREEN_TRACK = "retrack_auto_%d.rds")
step_screen_proxies()
Sys.setenv(PROXY_SCREEN = file.path(getwd(), "proxy_screening_mean_retrackautodrds_1.05.csv"))
file.copy(Sys.getenv("PROXY_SCREEN"), file.path(OUT, "proxy_screening.csv"), overwrite = TRUE)
# 3.3 step 3: joint model and reweighting by astronomical fit ####
Sys.setenv(JM_TRACK = "retrack_auto_%d.rds", JM_PROXYDIR = "retrack_cs", JM_NASTRO = as.character(SET$N_ASTRO))
step_joint_model(c(SET$N_TRACKS, SET$N_ITER, "joint_v8"))
step_astro_weighting(c("joint_v8", SET$N_ITER))
# 3.4 step 4: model ensemble ####
step_make_models_v8("joint_v8", OUT)
# 3.5 step 5: isotopes, rates, phase and figures ####
step_isotopes(c(OUT, "."))
step_rates_meanmodel()
step_phase(c(OUT, ".", SET$N_PHASE))
Sys.setenv(RETRACK_FILES = "retrack_auto_1.rds,retrack_auto_2.rds")
step_figures(c(OUT, ".", file.path(OUT, "figures_ms"), WT_TRACK_DIR))
step_phase_meanmodel(c(OUT, "."))
step_fig_tracking(file.path(OUT, "figures_ms"))
# 3.6 step 6: 405-kyr checks ####
step_check405_final("joint_v8/joint_age_depth.csv", file.path(OUT, "check405_final.csv"))
step_check405_draws("joint_v8")
# 3.7 summary ####
print(read.csv(file.path(OUT, "upb_date_diagnostics.csv"))[, c("depth_m", "upb_Ma", "upb_2sd_kyr", "post_Ma", "post_2sd_kyr", "bchron_2sd_kyr", "loo_pred_Ma", "loo_z")], row.names = FALSE)
if (file.exists("joint_v8/stage1_outliers.csv")) {
  print(read.csv("joint_v8/stage1_outliers.csv"), row.names = FALSE)
}
cat("\nAll outputs in", normalizePath(WORK_DIR), "\n")
