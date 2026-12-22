# Check the release in place. No installation, statistical refitting or downloads.
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
if (length(args) && !identical(args,"--quick")) stop("Usage: Rscript --vanilla verify.R [--quick]")
if (!file.exists("MANIFEST.tsv")) stop("Run this script in the repository root.")
if (.Platform$OS.type=="windows") {
  invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
  Sys.setenv(LC_ALL="en_US.UTF-8",LANG="en_US.UTF-8")
}
need <- "digest"
if (!length(args)) need <- c(need,"data.table","readxl","ggplot2","patchwork","scales","ragg")
absent <- need[!vapply(need,requireNamespace,logical(1),quietly=TRUE)]
if(length(absent)) stop("Missing R packages: ",paste(absent,collapse=", "))
read_table <- function(f) read.delim(f,stringsAsFactors=FALSE,check.names=FALSE,quote="",fileEncoding="UTF-8")
a <- read_table("MANIFEST.tsv")
stopifnot(nrow(a)>0,!anyDuplicated(a$path), all(file.exists(a$path)),all(a$bytes==file.size(a$path)))
bad <- vapply(a$path, function(z) digest::digest(z,file=TRUE,algo="sha256",serialize=FALSE),
              character(1), USE.NAMES=FALSE)!=a$sha256
if (any(bad)) stop("Checksum mismatch: ",paste(a$path[bad],collapse=", "))
rs <- grep("[.]R$",a$path,value=TRUE)
for (f in rs) invisible(parse(file=f,encoding="UTF-8"))
message("PASS  ",nrow(a)," release files and ",length(rs)," R scripts checked.")
s <- read_table("metadata/samples.tsv")
p <- read_table("metadata/paired_pots.tsv")
stopifnot(nrow(s)==72L,!anyDuplicated(s$sample_id),nrow(p)==36L,!anyDuplicated(p$pot_id),
          identical(sort(unique(s$day)),c(60L,150L)),all(table(s$pot_id,s$day)==1L),
          length(unique(s$cell_id))==24L,all(table(s$cell_id)==3L),
          setequal(s$pot_id,p$pot_id),sum(s$planting==1L)==36L)
for (d in c(60,150)) {
  v <- s[match(p[[paste0("sample_id_day",d)]],s$sample_id),]
  stopifnot(all(v$day==d))
  for (n in c("pot_id","treatment","replicate","planting","condition")) stopifnot(identical(v[[n]],p[[n]]))
}
source("scripts/sample_data.R", encoding="UTF-8")
combined <- sample_data()
stored <- read_fields("metadata/sample_data.tsv")
if (!identical(combined,stored)) stop("The combined sample table differs from the analysis inputs.")
message("PASS  36 paired pots, 72 samples, 180 chemical measurements and 102 functional features.")
if (!length(args)) {
  exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  check_module <- function(mod) {
    wd <- setwd(mod)
    on.exit(setwd(wd))
    message("Checking ",mod," ...")
    status <- system2(exe,c("--vanilla","verify.R"))
    if(status!=0L) stop("Verification failed in ",mod)
  }
  for (mod in c("functional","context","sources")) check_module(mod)
  message("PASS  Archive, metadata and module checks complete. No model was refitted.")
}
