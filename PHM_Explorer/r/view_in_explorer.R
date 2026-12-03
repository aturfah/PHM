#!/usr/bin/env Rscript
## view_in_explorer.R -- converts a saved PHMv2() fit (for example the .rds
## that fitPHMEnsemble() or the scripts in PHM's inst/ensemble/ write to
## CFG$outPath) into a PHM Explorer JSON export, builds a standalone HTML
## page with that export embedded, and opens it -- one command instead of
## exporting and loading the file by hand.
##
## Lives in PHM_Explorer/r/ and finds export_phm_json.R (next to it) and
## src/build.py (one level up) from its own location, so it can be run from
## any directory.
##
## Usage:
##   Rscript view_in_explorer.R <fit.rds> [--scatter=<X.rds>] [--reference=<xy.rds>]
##
## <fit.rds>      Required. A saved PHMv2() result, e.g. from
##                combineDensityReplicates() (whatever CFG$outPath pointed at).
## --scatter=     Optional. The data matrix the fit was run on (CFG$dataPath),
##                or a subsample of its rows. Used to compute each point's
##                posterior probabilities, which shade the scatter panel.
##                Without it you still get a complete, valid export -- just
##                the dendrogram/heatmap, no scatter (see README.md: "A
##                tree-only export is entirely valid."). Without --reference=,
##                the first two columns of X (X[, 1:2]) are plotted; if X has
##                more than 2 columns, use --reference= below to plot a better
##                2D layout (UMAP, t-SNE, PCA, ...) instead.
##
## --reference=   Optional. A data frame for 2D plotting, used only by the Explorer
##                (see README.md, "Launch explorer from command line"). Columns:
##              x, y         required, numeric -- the 2D coordinates to plot;
##                           they replace X as the scatter layout, so this is
##                           how to get a scatter for data with D > 2
##              annotation   optional, categorical -- adds a static scatter
##                           panel, one color per category (NA = unlabeled)
##              id           optional -- if present AND X has rownames, the two
##                           must match exactly, in order
##            Row i must be the same observation as row i of X. That is the
##            caller's responsibility; this script stops with an error only on
##            clear evidence of misalignment (different row counts, or ids that
##            disagree with X's rownames) and then uses NONE of the reference data.
##            The reference data never touches the fit.
##
## Output: <fit.rds>'s own directory gets two new files next to it, named
## after <fit.rds> itself -- e.g. phm_fit.rds -> phm_fit_export.json and
## phm_fit_explorer.html -- so results from different runs never collide
## and nothing is written inside PHM_Explorer itself (in particular,
## index.html -- the app's own default-on-open page -- is never touched).

## PHM_Explorer/ is the parent of the r/ folder this script lives in.
PHM_EXPLORER_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE))
  if (length(f) != 1) stop("run this with Rscript: Rscript view_in_explorer.R <fit.rds> [--scatter=<X.rds>] [--reference=<xy.rds>]")
  dirname(dirname(normalizePath(f)))
})

usage <- "usage: Rscript view_in_explorer.R <fit.rds> [--scatter=<X.rds>] [--reference=<xy.rds>]"
cliArgs <- commandArgs(trailingOnly = TRUE)
flagValue <- function(name) {
  hit <- grepl(paste0("^--", name, "="), cliArgs)
  if (sum(hit) > 1) stop(sprintf("--%s given more than once\n%s", name, usage))
  if (!any(hit)) return(NA_character_)
  v <- sub(paste0("^--", name, "="), "", cliArgs[hit])
  if (!nzchar(v)) stop(sprintf("--%s= needs a file path\n%s", name, usage))
  v
}
xPath <- flagValue("scatter")       # data matrix X -> posteriors for the scatter
refPath <- flagValue("reference")   # 2D coordinates (+ annotation) data frame
isFlag <- grepl("^--", cliArgs)
unknown <- cliArgs[isFlag & !grepl("^--(scatter|reference)=", cliArgs)]
posArgs <- cliArgs[!isFlag]
if (length(unknown) > 0 || length(posArgs) != 1) {
  spaced <- intersect(cliArgs, c("--scatter", "--reference"))
  if (length(spaced) > 0) {
    stop(sprintf("write %s with '=' and no space, e.g. --scatter=<X.rds> --reference=<xy.rds>\n", spaced[1]), usage)
  }
  if (length(posArgs) == 2) {
    stop("the data matrix is now passed as --scatter=<X.rds> (and the 2D plotting data as --reference=<xy.rds>)\n", usage)
  }
  stop(usage)
}
rdsPath <- posArgs[1]

## --- preflight: the same "every problem at once" approach as
## single_machine/check_requirements.R, rather than failing on the first
## thing and making you fix-and-rerun repeatedly ---
problems <- character(0)

if (!file.exists(rdsPath)) {
  problems <- c(problems, sprintf("fit file '%s' not found", rdsPath))
}
if (!is.na(xPath) && !file.exists(xPath)) {
  problems <- c(problems, sprintf("--scatter data matrix file '%s' not found", xPath))
}

if (!is.na(refPath) && !file.exists(refPath)) {
  problems <- c(problems, sprintf("reference data file '%s' not found", refPath))
}

exporterPath <- file.path(PHM_EXPLORER_DIR, "r", "export_phm_json.R")
buildPyPath <- file.path(PHM_EXPLORER_DIR, "src", "build.py")
if (!dir.exists(PHM_EXPLORER_DIR)) {
  problems <- c(problems, sprintf(
    "PHM_EXPLORER_DIR ('%s') does not exist -- keep this script in PHM_Explorer/r/",
    PHM_EXPLORER_DIR))
} else {
  if (!file.exists(exporterPath)) problems <- c(problems, sprintf("missing %s -- keep this script in PHM_Explorer/r/", exporterPath))
  if (!file.exists(buildPyPath)) problems <- c(problems, sprintf("missing %s -- keep this script in PHM_Explorer/r/", buildPyPath))
}

if (!requireNamespace("jsonlite", quietly = TRUE)) {
  problems <- c(problems, "R package 'jsonlite' is not installed: install.packages(\"jsonlite\")")
}
if (nchar(Sys.which("python3")) == 0) {
  problems <- c(problems, "python3 not found on PATH -- needed to run PHM_Explorer/src/build.py")
}

if (length(problems) > 0) {
  cat("view_in_explorer.R: cannot proceed:\n", file = stderr())
  for (p in problems) cat(sprintf("  - %s\n", p), file = stderr())
  quit(status = 1, save = "no")
}

## --- export the fit to JSON ---
source(exporterPath)

fit <- readRDS(rdsPath)
X <- if (!is.na(xPath)) readRDS(xPath) else NULL

## --- optional reference (2D plotting) data: validate before anything is written; on any
## problem, stop and use none of it ---
xy <- NULL
annotation <- NULL
if (!is.na(refPath)) {
  refDat <- readRDS(refPath)
  if (!is.data.frame(refDat) && !is.matrix(refDat)) {
    stop(sprintf("reference data '%s' must be a data frame (or matrix) with columns x and y", refPath))
  }
  refDat <- as.data.frame(refDat, stringsAsFactors = FALSE)
  if (!all(c("x", "y") %in% names(refDat))) {
    stop(sprintf("reference data '%s' must have columns named x and y (found: %s)",
                 refPath, paste(names(refDat), collapse = ", ")))
  }
  if (!is.numeric(refDat$x) || !is.numeric(refDat$y) ||
      !all(is.finite(refDat$x)) || !all(is.finite(refDat$y))) {
    stop("reference data columns x and y must be numeric with no NA/NaN/Inf")
  }
  if (!is.null(X)) {
    if (nrow(refDat) != nrow(X)) {
      stop(sprintf(paste0("reference data has %d rows but X has %d -- they must be the same observations ",
                          "in the same order. Reference data NOT used."), nrow(refDat), nrow(X)))
    }
    if ("id" %in% names(refDat) && !is.null(rownames(X)) &&
        !identical(as.character(refDat$id), rownames(X))) {
      stop("reference data's id column does not match X's rownames (values or order). Reference data NOT used.")
    }
  } else {
    cat("note: no --scatter X given, so reference data alignment with the data cannot be checked (and posterior shading is unavailable)\n")
  }
  xy <- cbind(x = refDat$x, y = refDat$y)
  if ("annotation" %in% names(refDat)) annotation <- refDat$annotation
}

rdsDir <- dirname(normalizePath(rdsPath))
baseName <- sub("\\.rds$", "", basename(rdsPath))
jsonPath <- file.path(rdsDir, sprintf("%s_export.json", baseName))
htmlPath <- file.path(rdsDir, sprintf("%s_explorer.html", baseName))

export_phm_json(fit, X = X, xy = xy, annotation = annotation,
                out_path = jsonPath, label = baseName)
cat(sprintf("wrote %s\n", jsonPath))

## --- build a standalone page with that export as its default dataset ---
buildResult <- system2("python3", c(shQuote(buildPyPath), "--data", shQuote(jsonPath), "--out", shQuote(htmlPath)),
                        stdout = TRUE, stderr = TRUE)
buildStatus <- attr(buildResult, "status")
if (!is.null(buildStatus) && buildStatus != 0) {
  cat(paste(buildResult, collapse = "\n"), "\n", file = stderr())
  stop("build.py failed -- see output above")
}
cat(sprintf("wrote %s\n", htmlPath))

## --- open it ---
sysName <- Sys.info()[["sysname"]]
opened <- FALSE
if (sysName == "Darwin") {
  opened <- (system2("open", shQuote(htmlPath)) == 0)
} else if (sysName == "Linux" && nchar(Sys.which("xdg-open")) > 0) {
  opened <- (system2("xdg-open", shQuote(htmlPath)) == 0)
}

if (opened) {
  cat(sprintf("opened %s in your default browser\n", htmlPath))
} else {
  cat(sprintf("open this file in a browser to view it: %s\n", htmlPath))
}
