## =====================================================================

## Outputs (results, parameters, and three plots) are written to a new folder under output/, 
## named by the parameter values.
## For heatmaps over a grid of parameter values, see parameter_sweep.R.

## Substance-free variant of the Kirby & Sonderegger (2024) Model 3
## (social weighting by group), adapted to diphthong centralization on
## Martha's Vineyard (Labov 1963).
##
## Forces in the model (all social):
##   1. Group interaction: two groups,
##        A = reference group (e.g., the Chilmark fishermen; starts out centralized)
##        B = rest of the English-descent population
##      with exposure probabilities (aProb, bProb) and weights
##      (aWeight, bWeight).
##   2. Outside pressure (lambda): reinterpreted from the production
##      bias. Here it pushes tokens toward LOWER raising (higher F1,
##      toward [a]), i.e., it works AGAINST centralization. It stands for
##      the summer people / mainland norm: a fixed external source that
##      does not learn island speech. Its size varies from token to
##      token, N(lambda, omega^2). By default it applies to group B only:
##      the reference group A (Chilmark fishermen) is shielded from it
##      and acts as the anchor.
##   3. Gaussian prior: applied by every learner in every generation and
##      centered on the island norm embodied by the reference group
##      (A's initial mean), for learners in BOTH groups. It stands for
##      identification with the island and pulls estimates toward the
##      centralized norm, against the outside pressure. Smaller tau gives
##      a stronger pull; tau = Inf gives the naive learner (no prior).
##
## Parameter p: degree of raising of the diphthong onset, in Hz of F1
## below muA (p = 0: uncentralized [a]; larger p: more centralized).
## A token produced by a teacher with value p has F1 ~ N(muA - p, sigA^2).
##
## Conventions kept from the K&S Model 3 code:
##   aProb  : P(a B-learner's token comes from group A)
##   bProb  : P(an A-learner's token comes from group B)
##   aWeight: weight of A tokens for B-learners (own B tokens get 1 - aWeight)
##   bWeight: weight of B tokens for A-learners (own A tokens get 1 - bWeight)
##   (weight 0.5 = no social preference; weights are renormalized to mean 1)
##
## Differences from the K&S Model 3 code:
##   - no quadratic (categoricity) prior; Gaussian prior centered on the
##     island norm set by the reference group
##   - direction of lambda: lambda is a positive magnitude, but it is
##     ADDED to F1 (y + lambda) instead of subtracted as in K&S, so it
##     lowers p (toward [a]). 
##   - outside pressure applies to group B only by default (lambdaGroups)
##   - weights are applied as a weighted mean of the tokens. Because the
##     weights are normalized to sum to the number of tokens per learner
##     (nExamples), this gives the same estimate of p as the K&S code
##     (which multiplies the tokens by the weights)
##   - per-group summary statistics AND per-group densities are stored
## =====================================================================

library(ggplot2)

## ---------------------------------------------------------------------
## runSim
##
## nGens       : number of generations
## nExamples   : tokens received by each learner (N)
## nLearners   : learners per generation (both groups together)
## aProportion : size of group A (reference group) as a proportion of nLearners
## aProb, bProb, aWeight, bWeight : see header
## muA, sigA   : F1 mean / SD of the unraised low-vowel onset
## muE         : F1 reference of the central vowel (used only for the
##               default density range; it imposes no constraint)
## lambda      : mean outside pressure (Hz of F1 added to a token).
##               0 = no outside pressure.
## lambdaGroups: which groups the outside pressure applies to
##                 'B'    : group B only (default; A is shielded and acts
##                          as the anchor)
##                 'both' : both groups
## omega       : SD of the outside-pressure shift per token (the K&S Model 3 code fixed it at lambda/2)
## biasProp    : proportion of each learner's tokens affected by the
##               outside pressure (0-1). Not the same as aProb/bProb:
##               it is the share of tokens shifted toward [a], not the
##               share of tokens coming from the other group.
## tau         : SD of the Gaussian prior centered on the island norm
##               (A's initial mean); smaller = stronger pull (Inf = no prior)
## initA, initB: list(mu, sd) of the initial distribution of p in A and B
## bounded     : if TRUE, clip estimates of p to [0, muA - muE], so the
##               outside pressure cannot push the onset beyond [a]
## densRange   : range of p over which densities are evaluated
## storeIvl    : store per-group densities every storeIvl generations
## seed        : random seed (NULL = do not set)
## verbose     : show a progress bar
## writeFile   : save the full results (.rds) AND the parameters with
##               final values (.params) to fPrefix
## writeFinal  : save ONLY the parameters with final values (.params),
##               e.g. for parameter sweeps 
##               (writeFile and writeFinal can't both be TRUE)
## fPrefix     : output directory (with trailing slash)
## ---------------------------------------------------------------------
runSim <- function(nGens = 200, nExamples = 100, nLearners = 1000,
                   aProportion = 0.5,
                   aProb = 0.2, bProb = 0.2,
                   aWeight = 0.5, bWeight = 0.5,
                   muA = 730, sigA = 50, muE = 530,
                   lambda = 0, omega = 0, biasProp = 1,
                   lambdaGroups = c('B', 'both'),
                   tau = 10,
                   initA = list(mu = 100, sd = 10),
                   initB = list(mu = 5, sd = 10),
                   bounded = FALSE,
                   densRange = c(0, muA - muE),
                   storeIvl = 1, seed = NULL, verbose = TRUE,
                   writeFile = FALSE, writeFinal = FALSE,
                   fPrefix = './runs/') {

  lambdaGroups <- match.arg(lambdaGroups)
  lambdaA <- if (lambdaGroups == 'both') lambda else 0
  omegaA  <- if (lambdaGroups == 'both') omega  else 0

  stopifnot(nGens > 0, nExamples > 0, nLearners > 1,
            aProportion > 0, aProportion < 1,
            aProb >= 0, aProb <= 1, bProb >= 0, bProb <= 1,
            aWeight >= 0, aWeight <= 1, bWeight >= 0, bWeight <= 1,
            sigA > 0, omega >= 0, biasProp >= 0, biasProp <= 1,
            tau > 0, muA > muE, storeIvl > 0)

  if (writeFile && writeFinal) stop("writeFile and writeFinal can't both be TRUE")

  if (!is.null(seed)) set.seed(seed)

  aSize <- round(nLearners * aProportion)
  bSize <- nLearners - aSize
  stopifnot(aSize > 0, bSize > 0)

  ## generation 0
  pA <- rnorm(aSize, initA$mu, initA$sd)
  pB <- rnorm(bSize, initB$mu, initB$sd)
  if (bounded) { pA <- clip(pA, 0, muA - muE); pB <- clip(pB, 0, muA - muE) }

  ## prior center: the island norm, i.e. the reference group's initial mean, shared by learners in both groups and fixed over time
  islandNorm <- mean(pA)

  storeIts <- if (nGens >= storeIvl) seq(from = storeIvl, to = nGens, by = storeIvl) else integer(0)
  if (!(nGens %in% storeIts)) storeIts <- c(storeIts, nGens)

  summaryStatsDf <- rbind(groupStats(0, 'A', pA), groupStats(0, 'B', pB))
  densityDf <- rbind(groupDensity(0, 'A', pA, densRange),
                     groupDensity(0, 'B', pB, densRange))

  if (verbose) progBar <- txtProgressBar(min = 0, max = nGens, style = 3)

  for (t in 1:nGens) {

    ## A-learners: own tokens from A, other-group tokens from B
    newA <- learnGroup(nL = aSize, ownP = pA, otherP = pB,
                       otherProb = bProb, otherWeight = bWeight,
                       nExamples = nExamples, muA = muA, sigA = sigA,
                       lambda = lambdaA, omega = omegaA, biasProp = biasProp,
                       tau = tau, p0 = islandNorm)

    ## B-learners: own tokens from B, other-group tokens from A
    newB <- learnGroup(nL = bSize, ownP = pB, otherP = pA,
                       otherProb = aProb, otherWeight = aWeight,
                       nExamples = nExamples, muA = muA, sigA = sigA,
                       lambda = lambda, omega = omega, biasProp = biasProp,
                       tau = tau, p0 = islandNorm)

    if (bounded) { newA <- clip(newA, 0, muA - muE); newB <- clip(newB, 0, muA - muE) }

    ## learners become the teachers of the next generation
    pA <- newA
    pB <- newB

    summaryStatsDf <- rbind(summaryStatsDf, groupStats(t, 'A', pA), groupStats(t, 'B', pB))
    if (t %in% storeIts) {
      densityDf <- rbind(densityDf,
                         groupDensity(t, 'A', pA, densRange),
                         groupDensity(t, 'B', pB, densRange))
    }

    if (verbose) setTxtProgressBar(progBar, t)
  }
  if (verbose) close(progBar)

  simParamsDf <- data.frame(
    nGens = nGens, nExamples = nExamples, nLearners = nLearners,
    aProportion = aProportion, aProb = aProb, bProb = bProb,
    aWeight = aWeight, bWeight = bWeight,
    muA = muA, sigA = sigA, muE = muE,
    lambda = lambda, omega = omega, biasProp = biasProp, lambdaGroups = lambdaGroups,
    tau = tau, islandNorm = islandNorm,
    initA_mu = initA$mu, initA_sd = initA$sd,
    initB_mu = initB$mu, initB_sd = initB$sd,
    bounded = bounded, storeIvl = storeIvl,
    seed = ifelse(is.null(seed), NA, seed),
    finalMeanA = mean(pA), finalSdA = sd(pA),
    finalMeanB = mean(pB), finalSdB = sd(pB))

  resultList <- list(summaryStatsDf = summaryStatsDf,
                     densityDf = densityDf,
                     simParamsDf = simParamsDf)

  if (writeFile || writeFinal) {
    dir.create(fPrefix, showWarnings = FALSE, recursive = TRUE)
    ## file name built from the parameter values 
    body <- paramTag(simParamsDf)
    ## .params: parameters + final values (both options)
    write.table(simParamsDf, file = paste0(fPrefix, body, '.params'))
    ## .rds: full results (writeFile only)
    if (writeFile) {
      saveRDS(resultList, file = paste0(fPrefix, body, '.rds'), compress = 'xz')
    }
  }

  resultList
}

## ---------------------------------------------------------------------
## learnGroup: one generation of learning for all learners in a group.
## Vectorized: rows = learners, columns = tokens.
##
## Returns the posterior mean of p for each learner:
##   pHat = (N/sigA^2 * pW + p0/tau^2) / (N/sigA^2 + 1/tau^2)
## where pW = muA - (weighted mean of F1 tokens), weights normalized to
## mean 1 (so they sum to N). With tau = Inf, pHat = pW (naive learner).
## ---------------------------------------------------------------------
learnGroup <- function(nL, ownP, otherP, otherProb, otherWeight,
                       nExamples, muA, sigA,
                       lambda, omega, biasProp, tau, p0) {

  N <- nExamples

  ## which tokens come from the other group
  fromOther <- matrix(rbinom(nL * N, 1, otherProb), nL, N)

  ## teacher p values for every token (teachers drawn uniformly, with replacement, from the relevant group)
  pT <- matrix(sample(ownP, nL * N, replace = TRUE), nL, N)
  nOther <- sum(fromOther)
  if (nOther > 0) pT[fromOther == 1] <- sample(otherP, nOther, replace = TRUE)

  ## produced F1 tokens
  y <- matrix(rnorm(nL * N, muA - pT, sigA), nL, N)

  ## outside pressure: raises F1 (toward [a]) on a fixed proportion of each learner's tokens.
  ## Tokens in a row are generated independently and in no particular order, 
  ## so shifting the first nBiased columns is equivalent to shifting a random subset.
  nBiased <- as.integer(N * biasProp)
  if (nBiased > 0 && (lambda != 0 || omega != 0)) {
    idx <- seq_len(nBiased)
    y[, idx] <- y[, idx] + matrix(rnorm(nL * nBiased, lambda, omega), nL, nBiased)
  }

  ## social weights (other group gets otherWeight, own group gets 1 - otherWeight),
  ## rescaled to sum to N per learner, so that the weighted sum / N below is a weighted average
  w <- ifelse(fromOther == 1, otherWeight, 1 - otherWeight)
  rm <- rowMeans(w)
  zeroRows <- rm == 0
  if (any(zeroRows)) { w[zeroRows, ] <- 1; rm[zeroRows] <- 1 }  # no informative weights -> equal weights
  w <- w / rm

  ## weighted MLE of p
  pW <- muA - rowSums(w * y) / N

  if (is.infinite(tau)) return(pW)

  ## posterior mean under N(p0, tau^2) prior
  precLik <- N / sigA^2
  precPrior <- 1 / tau^2
  (precLik * pW + precPrior * p0) / (precLik + precPrior)
}

## ---------------------------------------------------------------------
## helpers
## ---------------------------------------------------------------------
clip <- function(x, lo, hi) pmin(pmax(x, lo), hi)

## short name built from the main parameter values, e.g.
## lam5_om2_aP0.2_bP0.2_aW0.7_bW0.3_tau10_lamB_seed1
## (params is a data frame or list with the runSim() argument names)
paramTag <- function(params) {
  f <- function(x) format(x, trim = TRUE, drop0trailing = TRUE)
  paste0('lam', f(params$lambda), '_om', f(params$omega),
         '_aP', f(params$aProb), '_bP', f(params$bProb),
         '_aW', f(params$aWeight), '_bW', f(params$bWeight),
         '_tau', f(params$tau), '_lam', params$lambdaGroups,
         '_seed', ifelse(is.null(params$seed) || is.na(params$seed), 'none', params$seed))
}

groupStats <- function(t, group, p) {
  q <- quantile(p, c(0.05, 0.25, 0.50, 0.75, 0.95), names = FALSE)
  data.frame(t = t, group = group, mean = mean(p), sd = sd(p),
             q05 = q[1], q25 = q[2], q50 = q[3], q75 = q[4], q95 = q[5])
}

groupDensity <- function(t, group, p, densRange) {
  d <- density(p, from = densRange[1], to = densRange[2])
  data.frame(t = t, group = group, p = d$x, probDist = d$y)
}

## =====================================================================
## PLOTTING FUNCTIONS
## =====================================================================
groupLabels <- c(A = "A: reference group", B = "B: rest of population")
groupColors <- c(A = "#B2182B", B = "#2166AC")

## panel title with the Greek letters, e.g. "lambda = 5, tau = 10"
paramLabel <- function(res) {
  sprintf("\u03bb = %s, \u03c4 = %s", res$simParamsDf$lambda, res$simParamsDf$tau)
}

## optional horizontal reference lines at the given values of p,
## e.g., refLines = c(0, 200) draws lines at p = 0 (the unraised vowel [a])
## and p = 200 (the central-vowel end of the range, muA - muE)
addRefLines <- function(g, refLines) {
  if (!is.null(refLines)) {
    g <- g + geom_hline(yintercept = refLines, linetype = "dashed",
                        colour = "grey40", linewidth = 0.4)
  }
  g
}

## mean +- 1.96 SD per group
meanSdPlot <- function(res, refLines = NULL) {
  df <- res$summaryStatsDf
  df$label <- paramLabel(res)
  g <- ggplot(df, aes(x = t, y = mean,
                      ymin = mean - 1.96 * sd, ymax = mean + 1.96 * sd,
                      colour = group, fill = group)) +
    geom_ribbon(alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1) +
    facet_wrap(~label) +
    scale_colour_manual(values = groupColors, labels = groupLabels, name = NULL) +
    scale_fill_manual(values = groupColors, labels = groupLabels, name = NULL) +
    labs(x = "Generation (t)", y = "Degree of raising p (Hz; mean +/- 1.96 SD)") +
    theme_bw() + theme(legend.position = "bottom")
  addRefLines(g, refLines)
}

## median with 5th-95th percentile band per group
spreadPlot <- function(res, refLines = NULL) {
  df <- res$summaryStatsDf
  df$label <- paramLabel(res)
  g <- ggplot(df, aes(x = t, y = q50, ymin = q05, ymax = q95,
                      colour = group, fill = group)) +
    geom_ribbon(alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1) +
    facet_wrap(~label) +
    scale_colour_manual(values = groupColors, labels = groupLabels, name = NULL) +
    scale_fill_manual(values = groupColors, labels = groupLabels, name = NULL) +
    labs(x = "Generation (t)", y = "Degree of raising p (Hz; median, 5-95%)") +
    theme_bw() + theme(legend.position = "bottom")
  addRefLines(g, refLines)
}

## density of p over time, one panel per group
## type = 'PDF' (log density) or 'CDF'
densityPlot <- function(res, type = c('PDF', 'CDF')) {
  type <- match.arg(type)
  df <- res$densityDf

  if (type == 'PDF') {
    lowerThresh <- 1e-4
    df$fillVal <- log(pmax(df$probDist, lowerThresh))
    fillName <- "log density"
  } else {
    df <- do.call(rbind, lapply(split(df, list(df$t, df$group), drop = TRUE),
                                function(x) {
                                  x <- x[order(x$p), ]
                                  x$fillVal <- cumsum(x$probDist) / sum(x$probDist)
                                  x
                                }))
    fillName <- "CDF"
  }

  df$label <- paste0(groupLabels[df$group], " (", paramLabel(res), ")")

  ggplot(df, aes(x = t, y = p, fill = fillVal)) +
    geom_raster() +
    facet_wrap(~label, ncol = 1) +
    scale_fill_viridis_c(name = fillName) +
    labs(x = "Generation (t)", y = "Degree of raising p (Hz)") +
    theme_bw()
}

## save all three plots as PNG files (mean.png, spread.png, density.png)
savePlots <- function(res, outDir = "plots/", refLines = NULL,
                      width = 7, height = 4, dpi = 200) {
  dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(outDir, "mean.png"), meanSdPlot(res, refLines),
         width = width, height = height, dpi = dpi)
  ggsave(file.path(outDir, "spread.png"), spreadPlot(res, refLines),
         width = width, height = height, dpi = dpi)
  ggsave(file.path(outDir, "density.png"), densityPlot(res),
         width = width, height = height * 1.5, dpi = dpi)
  invisible(outDir)
}


## =====================================================================
## RUN: edit the settings below, then run the whole file
## =====================================================================
## (This block runs only when this file is run directly. When another
##  script, e.g. parameter_sweep.R, loads this file just for its
##  functions, it sets SKIP_RUN <- TRUE first, and this block is skipped.)

if (!exists("SKIP_RUN") || !isTRUE(SKIP_RUN)) {

  settings <- list(
    nGens        = 200,
    nExamples    = 100,
    nLearners    = 1000,
    aProportion  = 0.5,     # size of reference group A (proportion)
    aProb        = 0.2,     # P(B-learner's token from A)
    bProb        = 0.2,     # P(A-learner's token from B)
    aWeight      = 0.7,     # weight of A tokens for B-learners
    bWeight      = 0.3,     # weight of B tokens for A-learners
    lambda       = 5,       # outside pressure toward [a] (Hz)
    omega        = 2,       # SD of outside pressure per token
    biasProp     = 1,       # proportion of tokens affected
    lambdaGroups = "B",     # "B" (A shielded) or "both"
    tau          = 10,      # prior SD (Inf = no prior); smaller = stronger pull
    initA        = list(mu = 100, sd = 10),  # reference group: already centralized
    initB        = list(mu = 5,   sd = 10),   # starts near [a]
    bounded      = TRUE,    # p cannot go below 0 ([a])
    seed         = 1
  )

  ## lambda and tau from the command line, e.g. Rscript substance_free.R 10 40
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) == 2) {
    settings$lambda <- as.numeric(args[1])
    settings$tau    <- as.numeric(args[2])
  }

  refLines <- c(0, 200)     # dashed lines at p = 0 ([a]) and p = 200 (central-vowel end)

  ## simulate
  res <- do.call(runSim, settings)

  ## output folder named by the parameter values, e.g.
  ## output/lam5_om2_aP0.2_bP0.2_aW0.7_bW0.3_tau10_lamB_seed1/
  outDir <- file.path("output", paramTag(res$simParamsDf))
  dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

  ## save results
  saveRDS(res, file.path(outDir, "results.rds"))
  write.csv(res$summaryStatsDf, file.path(outDir, "summary_stats.csv"), row.names = FALSE)
  write.csv(res$simParamsDf, file.path(outDir, "params.csv"), row.names = FALSE)

  ## save plots
  savePlots(res, outDir = outDir, refLines = refLines)

  cat("\nDone. Outputs written to:", normalizePath(outDir), "\n")
  cat("  results.rds, summary_stats.csv, params.csv, mean.png, spread.png, density.png\n")
  print(res$simParamsDf[, c("finalMeanA", "finalSdA", "finalMeanB", "finalSdB")])
}