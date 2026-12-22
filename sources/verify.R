#!/usr/bin/env Rscript
# Run each script as a separate process. All checks write to a temporary folder.
args <- commandArgs(FALSE)
path <- sub("^--file=", "", grep("^--file=", args, value = TRUE))
stopifnot(length(path)==1L)
root <- dirname(normalizePath(path, winslash="/", mustWork=TRUE))
tmp <- tempfile("lineage_checks_")
dir.create(tmp)
run <- function(script,output=NULL) {
  exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  params <- c("--vanilla",shQuote(file.path(root,script)))
  if (!is.null(output)) params <- c(params,shQuote(file.path(tmp,output)))
  status <- system2(exe,params)
  if (status != 0L) stop("Verification failed in ",script,call.=FALSE)
}
run("lineage20/reconstruct.R")
run("Source_NSTI/reproduce.R","nsti")
rd <- function(path) read.delim(path,stringsAsFactors=FALSE,check.names=FALSE)
original <- file.path(root,"Source_NSTI","results")
tables <- list.files(original,pattern="[.]tsv$")
stopifnot(length(tables)==9L)
for (f in tables) {
  a <- rd(file.path(original,f))
  b <- rd(file.path(tmp,"nsti",f))
  test <- all.equal(a,b,tolerance=1e-9,check.attributes=FALSE)
  if (!isTRUE(test)) stop("NSTI table mismatch in ",f,": ",paste(test,collapse=" / "))
}
run("supplementary_data/redraw_FigureS5.R","s5")
check <- rd(file.path(tmp,"s5","FigureS5_numeric_QA.tsv"))
stopifnot(nrow(check)>0,all(check$max_abs_difference<=check$tolerance))
cat("PASS: all three source analyses, 9 NSTI tables and",
    nrow(check),"Figure S5 checks.\n")
