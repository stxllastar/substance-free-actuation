## =====================================================================
## parameter_sweep.R
##
## Parameter sweep + heatmaps for the substance-free model
## (substance_free.R): run runSim() over a grid of two parameters and
## plot the final population mean as a heatmap.
##
## Usage: put this file in the same folder as substance_free.R, then run
## the whole file:
##   - from a terminal:  Rscript parameter_sweep.R 1   (lambda x tau)
##                       Rscript parameter_sweep.R 2 <lambda> <tau>  (aProb x aWeight)
##   - in R / RStudio:   set `sweep` in the SETTINGS section, then
##                       source("parameter_sweep.R")
##
## Outputs (in output/sweep_<xParam>_x_<yParam>/, with _lam<lambda>_tau<tau> for sweep 2):
##   runs/                one .params file per run (writeFinal = TRUE),
##                        named by its parameter values
##   sweep_results.csv    all runs in one table
##   heatmap_finalMeanB.png, heatmap_finalMeanA.png
## =====================================================================

## load the model functions only (skip the RUN section of substance_free.R)
SKIP_RUN <- TRUE
source("substance_free.R")
rm(SKIP_RUN)

## ---------------------------------------------------------------------
## functions
## ---------------------------------------------------------------------

## run runSim() for every combination of xValues and yValues.
## baseSettings: list of runSim() arguments shared by all runs
## xParam, yParam: names of the two runSim() arguments to vary
## nCores: number of parallel workers (forked; on Windows runs sequentially)
runSweep <- function(baseSettings, xParam, xValues, yParam, yValues,
                     runsDir, nCores = 1) {

  grid <- expand.grid(x = xValues, y = yValues)
  dir.create(runsDir, showWarnings = FALSE, recursive = TRUE)

  oneRun <- function(i) {
    args <- baseSettings
    args[[xParam]] <- grid$x[i]
    args[[yParam]] <- grid$y[i]
    args$writeFinal <- TRUE
    args$writeFile  <- FALSE
    args$fPrefix    <- paste0(runsDir, "/")
    args$verbose    <- FALSE
    do.call(runSim, args)$simParamsDf
  }

  cat("Running", nrow(grid), "simulations ...\n")
  t0 <- Sys.time()
  if (nCores > 1 && .Platform$OS.type != "windows") {
    out <- parallel::mclapply(seq_len(nrow(grid)), oneRun, mc.cores = nCores)
  } else {
    out <- lapply(seq_len(nrow(grid)), function(i) {
      cat(sprintf("\r  run %d / %d", i, nrow(grid)))
      oneRun(i)
    })
    cat("\n")
  }
  cat("Done in", format(round(Sys.time() - t0, 1)), "\n")

  do.call(rbind, out)
}

## read all .params files in a folder into one data frame
collectParams <- function(runsDir) {
  files <- list.files(runsDir, pattern = "\\.params$", full.names = TRUE)
  if (length(files) == 0) stop("no .params files in ", runsDir)
  do.call(rbind, lapply(files, read.table, header = TRUE))
}

## heatmap of one outcome over two parameters.
## outcome: 'finalMeanB' or 'finalMeanA'
## For final means, blue = uncentralized (p near 0, [a]) and
## red = centralized (p near pMax).
heatmapPlot <- function(df, xParam, yParam, outcome = "finalMeanB",
                        pMax = 200) {
  titles <- c(finalMeanB = "Final mean of p, group B (rest of population)",
              finalMeanA = "Final mean of p, group A (reference group)")
  axisLabels <- list(aWeight = quote(w[A]), aProb = quote(pi[A]))
  axisLab <- function(p) if (p %in% names(axisLabels)) axisLabels[[p]] else p

  ggplot(df, aes(x = .data[[xParam]], y = .data[[yParam]],
                 fill = .data[[outcome]])) +
    geom_raster() +
    scale_fill_gradientn(colours = c("#2166AC", "white", "#B2182B"),
                         limits = c(0, pMax), oob = scales::squish,
                         name = "p (Hz)") +
    labs(x = axisLab(xParam), y = axisLab(yParam), title = titles[[outcome]]) +
    theme_bw() +
    theme(axis.title = element_text(size = 18))
}
## =====================================================================
## SETTINGS: edit below, then run the whole file
## =====================================================================

## parameters shared by all runs (same defaults as substance_free.R)
baseSettings <- list(
  nGens        = 200,
  nExamples    = 100,
  nLearners    = 1000,
  aProportion  = 0.5,
  aProb        = 0.2,
  bProb        = 0.2,
  aWeight      = 0.7,
  bWeight      = 0.3,
  lambda       = 5,
  omega        = 2,
  biasProp     = 1,
  lambdaGroups = "B",
  tau          = 10,
  initA        = list(mu = 100, sd = 10),  # reference group: already centralized
  initB        = list(mu = 5,   sd = 10),   # starts near [a]
  bounded      = TRUE,    # p cannot go below 0 ([a])
  seed         = 1        # same seed for every run (common random numbers)
)

## which sweep to run 
##   1: outside pressure (lambda) vs strength of the island-norm prior (tau;
##      smaller tau = stronger pull toward the centralized norm)
##   2: exposure to (aProb) and weighting of (aWeight) the reference
##      group's tokens in group B, at a fixed lambda and tau given as arguments

sweep <- 1
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) sweep <- as.integer(args[1])

if (sweep == 1) {
  xParam  <- "tau"                     # prior SD (smaller = stronger pull)
  xValues <- seq(2, 40, by = 2)        # 2 to 40 Hz, steps of 2
  yParam  <- "lambda"                  # mean outside pressure toward [a]
  yValues <- seq(0, 40, by = 4)        # 0 to 40 Hz, steps of 4
} else if (sweep == 2) {
  if (length(args) >= 3) {
    baseSettings$lambda <- as.numeric(args[2])  # fixed outside pressure (Hz)
    baseSettings$tau    <- as.numeric(args[3])  # fixed prior SD (Hz)
  }
  xParam  <- "aWeight"                 # weight of A tokens for B learners
  xValues <- seq(0, 1, by = 0.05)      # 0 to 1, steps of 0.05
  yParam  <- "aProb"                   # P(B learner's token comes from A)
  yValues <- seq(0, 0.5, by = 0.05)    # 0 to 0.5, steps of 0.05
} else {
  stop("sweep must be 1 or 2")
}
nCores <- max(1, parallel::detectCores() - 1)

## =====================================================================
## RUN
## =====================================================================

outDir  <- file.path("output", paste0("sweep_", xParam, "_x_", yParam,
                     if (sweep == 2) paste0("_lam", baseSettings$lambda, "_tau", baseSettings$tau)))
runsDir <- file.path(outDir, "runs")

sweepDf <- runSweep(baseSettings, xParam, xValues, yParam, yValues,
                    runsDir = runsDir, nCores = nCores)

## (alternative: rebuild the table from .params files saved earlier)
## sweepDf <- collectParams(runsDir)

write.csv(sweepDf, file.path(outDir, "sweep_results.csv"), row.names = FALSE)

## colour scale for the heatmaps, in units of p:
##   blue  = p = 0, the unraised vowel [a]
##   red   = p = pMax, the island norm (group A's initial mean)
##   white = halfway between the two

pMax <- baseSettings$initA$mu

for (outcome in c("finalMeanB", "finalMeanA")) {
  ggsave(file.path(outDir, paste0("heatmap_", outcome, ".png")),
         heatmapPlot(sweepDf, xParam, yParam, outcome, pMax = pMax),
         width = 6, height = 5, dpi = 200)
}

cat("\nOutputs written to:", normalizePath(outDir), "\n")