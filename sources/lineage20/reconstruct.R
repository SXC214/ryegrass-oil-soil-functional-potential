#!/usr/bin/env Rscript
# Arithmetic source decomposition adapted from the archived core-17 and
# three-KO extension analyses. No model fitting or genus-level testing.
suppressPackageStartupMessages(library(data.table))
options(stringsAsFactors = FALSE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
stopifnot(length(script) == 1L)
here <- dirname(normalizePath(script, winslash = "/", mustWork = TRUE))
root <- dirname(here)
args <- commandArgs(TRUE)
stopifnot(length(args) <= 1L)
dest <- if (length(args)) args[1] else NULL
if (!is.null(dest)) {
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  stopifnot(dir.exists(dest))
}
read_gz <- function(path) {
  f <- gzfile(path, "rt", encoding = "UTF-8")
  on.exit(close(f))
  as.data.table(read.delim(f, check.names = FALSE, comment.char = ""))
}
check <- function(x,y,tol,label) {
  if (length(x) != length(y) || any(!is.finite(x)) || any(!is.finite(y)) ||
      max(abs(x-y)) > tol) stop("Mismatch in ", label, call. = FALSE)
}
tab <- function(name) fread(file.path(here, name))
md <- fread(file.path(root,"Source_NSTI","inputs","sample_metadata.tsv"))
KOids <- tab("targets.tsv")$KO
tax <- tab("lineages.tsv")
ids <- tax$source_id
samples <- md$sample_id
w <- as.matrix(tab("weights.tsv"), rownames = "cell_id")
storage.mode(w) <- "double"
func <- file.path(dirname(root),"functional","inputs")
full <- readRDS(file.path(func,"predicted_matrices.rds"))
wc <- as.matrix(fread(file.path(func,"contrast_matrix_71.tsv")), rownames = "cell_id")
stopifnot(length(KOids)==20L, length(ids)==810L, nrow(md)==72L,
          !anyDuplicated(samples), !anyDuplicated(ids), !anyDuplicated(KOids),
          uniqueN(md$pot_id)==36L, all(table(md$pot_id,md$day)==1),
          nrow(w)==24L, ncol(w)==71L, all(colSums(w)==0),
          identical(dimnames(w),dimnames(wc)),all(w==wc))
cell <- outer(md$cell_id,rownames(w),"==") * 1
stopifnot(all(rowSums(cell)==1),all(colSums(cell)==3))

# Use day-specific features. The same prediction ID in two batches does
# not identify the same sequence. All 810 lineage IDs are retained.
rows <- data.table(KO=rep(KOids,each=length(ids)),source_id=rep(ids,length(KOids)))
amount <- matrix(0,nrow(rows),length(samples),dimnames=list(NULL,samples))
total <- matrix(NA_real_,length(KOids),length(samples),dimnames=list(KOids,samples))
used <- character()
for (d in c(60L,150L)) {
  tr <- read_gz(file.path(here,sprintf("traits_%d.tsv.gz",d)))
  ab <- read_gz(file.path(here,sprintf("abundance_%d.tsv.gz",d)))
  ss <- md[day==d,sample_id]
  stopifnot(nrow(tr)==if(d==60)6279L else 10725L,
            !anyDuplicated(tr$prediction_id),!anyDuplicated(ab$prediction_id),
            setequal(tr$prediction_id,ab$prediction_id),all(tr$source_id%in%ids),
            setequal(names(ab)[-1],ss))
  Q <- as.matrix(ab[match(tr$prediction_id,ab$prediction_id),..ss])
  G <- as.matrix(tr[,..KOids])
  stopifnot(all(is.finite(G)&G>=0),all(is.finite(Q)&Q>=0))
  used <- union(used,tr$source_id)
  panel <- full[[paste0("KO_",d)]][,ss,drop=FALSE]
  total[,ss] <- panel[KOids,,drop=FALSE]
  check(colSums(panel),md[day==d,full_KO_total],1e-5,"complete KO denominator")
  check(drop(crossprod(tr$NSTI,Q))/colSums(Q),md[day==d,sample_weighted_NSTI],
        1e-10,"sample NSTI")
  for (j in seq_along(KOids)) {
    # Each matrix row is a lineage and each column is one sample.
    g <- rowsum(Q*G[,j],tr$source_id,reorder=FALSE)
    ix <- (j-1L)*length(ids)+match(rownames(g),ids)
    amount[ix,ss] <- g
  }
}
stopifnot(setequal(ids,used))
ref <- tab("reference_totals.tsv")
stopifnot(nrow(ref)==1440L,!anyDuplicated(ref[,.(KO,sample_id)]))
check(total[cbind(match(ref$KO,KOids),match(ref$sample_id,samples))],ref$amount,1e-7,"KO table")
mass <- function(x) rowsum(x,rows$KO,reorder=FALSE)
check(mass(amount),total,1e-7,"1440 sample-KO totals")
cpm <- sweep(amount,2,md$full_KO_total,"/") * 1e6
den <- total[rows$KO,,drop=FALSE]
share <- amount/den
share[den==0] <- NA_real_
check(mass(share)[total>0],rep(1,sum(total>0)),1e-10,"within-KO fractions")
stopifnot(all(is.na(share[den==0])))

# Multiply only the non-zero contrast coefficients. An undefined fraction
# in an unrelated cell must not invalidate the entire batch of contrasts.
means <- function(x) vapply(seq_len(ncol(cell)),function(i)
  rowMeans(x[,cell[,i]==1,drop=FALSE]),numeric(nrow(x)))
contrast <- function(x,weights=w) {
  if (!anyNA(x)) return(x %*% weights)
  out <- vapply(seq_len(ncol(weights)),function(j) {
    use <- weights[,j]!=0
    drop(x[,use,drop=FALSE] %*% weights[use,j])
  },numeric(nrow(x)))
  colnames(out) <- colnames(weights)
  out
}
dc <- contrast(means(cpm))
df <- contrast(means(share))*100
da <- contrast(means(amount))
check(mass(dc),contrast(means(sweep(total,2,md$full_KO_total,"/")*1e6)),
      1e-8,"1420 CPM contrasts")
check(mass(da),contrast(means(total)),1e-7,"1420 amount contrasts")

# Compare the independently reconstructed quantities with the archived
# source sets used for S5 and the NSTI module, including zero contributions.
pos <- function(x) {
  r <- (match(x$KO,KOids)-1L)*length(ids)+match(x$source_id,ids)
  cbind(r,match(x$sample_id,samples))
}
s5 <- read_gz(file.path(root,"supplementary_data","FigS5_all_lineage_samples.tsv.gz"))
stopifnot(nrow(s5)==77760L,all(tax$genus_lineage[match(s5$source_id,ids)]==s5$genus_lineage))
check(amount[pos(s5)],s5$amount,1e-7,"S5 raw contributions")
check(cpm[pos(s5)],s5$contribution_CPM,1e-8,"S5 source CPM")
nsti <- fread(file.path(root,"Source_NSTI","results","per_pot.tsv"))
check(cpm[pos(nsti)],nsti$source_CPM,1e-8,"2160 NSTI source CPM values")
wb <- file.path(dirname(root),"tables","TableS4_genus_source_contributions.xlsx")
sheet <- function(s) as.data.table(readxl::read_excel(wb,sheet=s))
a <- sheet("HB150_M_4KO_ranked")
b <- sheet("Summary_Figure5_sources")
stopifnot(nrow(a)==3240L,nrow(b)==23L)
take <- function(x,z) {
  i <- (match(z$KO,KOids)-1L)*length(ids)+match(z$source_id,ids)
  x[cbind(i,match(z$contrast_id,colnames(x)))]
}
check(take(dc,a),a$delta_contribution_CPM,1e-8,"S4 four-KO CPM contrasts")
check(take(da,a),a$delta_amount,1e-7,"S4 four-KO amounts")
check(take(df,a),a$delta_fraction_pp,1e-8,"S4 four-KO fractions")
# The named S4 summary stores six decimal places.
check(round(take(dc,b),6),b$delta_CPM,1e-10,"S4 named contrasts")

# Repeat the paired-pot deletion check for all five amendment interactions
# and the two other contrasts in Table S4. These are descriptive ranges.
chosen <- union(grep("^M_",colnames(w),value=TRUE),b$contrast_id)
stopifnot(length(chosen)==7L)
lo <- hi <- dc[,chosen,drop=FALSE]
rev <- lo*0
for (pot in unique(md$pot_id)) {
  design <- cell*(md$pot_id!=pot)
  alt <- cpm %*% (sweep(design,2,colSums(design),"/") %*% w[,chosen,drop=FALSE])
  if (identical(pot,md$pot_id[1])) lo <- hi <- alt
  lo <- pmin(lo,alt)
  hi <- pmax(hi,alt)
  rev <- rev + (alt*dc[,chosen,drop=FALSE] < -1e-12)
}
check(take(lo,a),a$LOPO_CPM_min,1e-8,"S4 four-KO deletion minima")
check(take(hi,a),a$LOPO_CPM_max,1e-8,"S4 four-KO deletion maxima")
check(take(rev,a),a$LOPO_CPM_sign_reversals,0,"S4 four-KO sign changes")
check(round(take(lo,b),6),b$deletion_min,1e-10,"S4 named deletion minima")
check(round(take(hi,b),6),b$deletion_max,1e-10,"S4 named deletion maxima")
cat("PASS: 20 KOs x 810 lineages x 72 samples,",nrow(rows)*ncol(w),
    "arithmetic lineage contrasts and 36 paired deletions for 7 contrasts.\n")
if (!is.null(dest)) {
  save_table <- function(x,file) fwrite(x,file.path(dest,paste0(file,".tsv.gz")),
                                        sep="\t",na="NA",compress="gzip")
  stack <- function(m) rows[rep(seq_len(nrow(rows)),ncol(m))]
  x <- stack(cpm)
  x[,`:=`(sample_id=rep(samples,each=nrow(rows)),amount=c(amount),
          contribution_CPM=c(cpm),fraction=c(share))]
  save_table(x,"lineage_samples")
  x <- stack(dc)
  x[,`:=`(contrast_id=rep(colnames(w),each=nrow(rows)),delta_contribution_CPM=c(dc),
          delta_amount=c(da),delta_fraction_pp=c(df))]
  save_table(x,"lineage_contrasts")
  x <- stack(lo)
  x[,`:=`(contrast_id=rep(chosen,each=nrow(rows)),min_CPM=c(lo),
          max_CPM=c(hi),sign_reversals=c(rev))]
  save_table(x,"paired_deletions")
}
