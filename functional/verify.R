# Read-only checks. This script does not fit a statistical model.
if (!l10n_info()[["UTF-8"]] && .Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(data.table);library(readxl);library(digest)})
args <- commandArgs(trailingOnly=TRUE)
if (length(args) && !identical(args,"--results")) stop("Usage: Rscript verify.R [--results]")
for(f in c("prepare.R","run_analysis.R","verify.R")) invisible(parse(file=f))
manifest <- fread("SHA256.tsv")
for(i in seq_len(nrow(manifest))){
  f <- manifest$file[i]
  if (!identical(digest(file=f,algo="sha256"),manifest$sha256[i])) stop("Fingerprint mismatch: ",f)
}
cat("OK  R syntax and",nrow(manifest),"file fingerprints\n")
source("prepare.R")
tab <- function(i,sheet){
  path <- list.files("../tables",paste0("^TableS",i,"_.*[.]xlsx$"),full.names=TRUE)
  ck(paste("Table S",i),length(path)==1)
  as.data.frame(read_excel(path,sheet=sheet,na="NA"))
}
align <- function(d,ref,fields){
  key <- function(t) do.call(paste,c(as.data.frame(t)[fields],sep="|"))
  x <- key(d); y <- key(ref)
  ck(paste("row identifiers",paste(fields,collapse="/")), !anyDuplicated(x) && !anyDuplicated(y) && setequal(x,y))
  as.data.frame(d)[match(y,x),,drop=FALSE]
}
match_fields <- function(d,ref,map,tol=1e-10) {
  for(n in names(map)){
    a <- d[[n]]; b <- ref[[map[[n]]]]
    ck(paste("field",n),!is.null(a) && !is.null(b) && length(a)==length(b))
    if(is.numeric(a)||is.logical(a)){
      a <- as.numeric(a); b <- as.numeric(b)
      ck(paste(n,"NA pattern"),identical(is.na(a),is.na(b)))
      active <- !is.na(a)
      ck(paste(n,"values"),all(is.finite(a[active]) & is.finite(b[active]) &
           abs(a[active]-b[active])<=tol*pmax(1,abs(b[active]))))
    } else ck(n,identical(as.character(a),as.character(b)))
  }
}
same <- function(n) setNames(n,n)
meta <- tab(1,"Sample_metadata")
match_fields(align(md,meta,"sample_id"),meta,
  c(same(c("pot_id","day","planting","treatment","amendment","replicate","condition","cell_id")),dose="dose_mg_per_pot"))
nsti <- tab(1,"Weighted_NSTI_samples")
z <- merge(md,fread("inputs/sample_NSTI.tsv"),by="sample_id")
match_fields(align(z,nsti,"sample_id"),nsti,same(c("weighted_NSTI","day","pot_id","planting","condition")))
pairs <- tab(1,"Weighted_NSTI_paired")
for(t in c(60,150)){
   p <- align(z[day==t],pairs,"pot_id")
   match_fields(p,pairs,c(sample_id=paste0("sample_id_",t),weighted_NSTI=paste0("weighted_NSTI_",t)))
}
cat("OK  S1: 72 sample records and sample-weighted NSTI values in 36 paired pots\n")
status <- c(background="excluded_overlap_or_anaerobic",exclude_defer="excluded_non_target",
      defer_missing_delivery="absent_in_prediction_table",defer_filter="excluded_low_abundance",include="included")
for(typ in names(cand)){
  ref <- tab(2,if(typ=="KO") "KO_screening" else "Pathway_screening")
  names(ref)[1] <- "feature"
  u <- align(cand[[typ]],ref,"feature")
  match_fields(u,ref,c(delivered60="detected_day60",delivered150="detected_day150",
    same(c("nonzero_72","nonzero_60","nonzero_150","mean_CPM","variance_log2")),
    pass_main="pass_main_filter",pass_lenient="pass_lenient_filter",pass_strict="pass_strict_filter",
    pass_legacy="pass_single_stage_filter"))
  ck(paste("selection",typ),identical(unname(status[u$final_decision]),ref$selection_status))
  b <- B[[typ]]
  ck("equivalence filter",setequal(b$main_background,b$legacy_background))
  cp <- file.path("../metadata",paste0(typ,"_candidate_CPM_matrix.tsv"))
  if (file.exists(cp)) {
    cpdata <- as.matrix(fread(cp),rownames="feature")
    target <- b$full_cpm[b$candidate_ids,,drop=FALSE]
    ck("candidate CPM dimensions",identical(dim(cpdata),dim(target)))
    ck("candidate CPM values",isTRUE(all.equal(cpdata[rownames(target),colnames(target)],target,tolerance=1e-10,check.attributes=FALSE)))
    cat("OK  Candidate CPM matrix:",typ,"\n")
  }
  cat("OK  S2:",nrow(u),typ,"entries,",length(b$candidate_ids),"selected,",length(b$main_background),"background features\n")
}
defs <- tab(3,"Contrast_definitions")
match_fields(align(reg,defs,"contrast_id"),defs,c(class="contrast_class",expression="expression"))
# Check signed coefficients from the arithmetic in the table, without evaluating text as R code.
for(j in seq_len(ncol(C))){
  expr <- gsub("[[:space:]]","",reg$expression[j])
  tokens <- regmatches(expr,gregexpr("D[0-9]+_P[01]_[A-Za-z0-9]+|[-+()]",expr))[[1]]
  ck("contrast syntax",identical(paste(tokens,collapse=""),expr))
  v <- setNames(numeric(nrow(C)),rownames(C))
  mult <- 1; op <- 1
  for(x in tokens){
    if(x=="("){ mult<-c(mult,tail(mult,1)*op); op<-1 }
    else if(x==")") mult<-head(mult,-1)
    else if(x=="-") op <- -1
    else if(x=="+") op <- 1
    else {ck("known cell",x%in%names(v)); v[x]<-v[x]+op*tail(mult,1); op<-1}
  }
  ck(colnames(C)[j],length(mult)==1 && all(v==C[,j]))
}
s <- tab(3,"All71_results")
ck("S3 dimensions",nrow(s)==7242 && all(table(s$feature,s$contrast_id)==1) && length(unique(s$feature))==102 &&
   setequal(s$contrast_id,reg$contrast_id) && all(reg$expression[match(s$contrast_id,reg$contrast_id)]==s$expression))
summary0 <- fread("reference/model_run_summary.tsv")
for(typ in names(B)){
  z <- s[s$type==typ,]
  b <- B[[typ]]
  info <- summary0[type==typ & model=="main"]
  ck(typ,setequal(z$feature,b$candidate_ids) && nrow(z)==info$tests && info$background==length(b$main_background) &&
       all(abs(z$within_pot_correlation-info$rho)<1e-12))
}
map <- c(same(c("effect","SE","CI_low","CI_high","AveExpr","t","P","q","n_features_family","n_tests_family",
             "sensitivity_q_min","sensitivity_q_max","all_sensitivity_significant","sensitivity_sign_changes",
             "lopo_min","lopo_max","largest_impact_pot")),
    consensus_correlation="within_pot_correlation",sensitivity_models="n_sensitivity_checks",
    sensitivity_missing="sensitivity_not_retained",max_abs_shift="lopo_max_abs_shift",
    sign_changes="lopo_sign_reversals",main_significant="main_FDR_significant",
    stable_significant="robust_significant",robustness_class="robustness_status")
keys <- c("type","feature","contrast_id")
d <- read.delim("reference/complete_main_results_7242.tsv.gz",check.names=FALSE)
match_fields(align(d,s,keys),s,map)
cat("OK  S3: 71 signed contrasts and",length(map),"fields for all 7242 archived results\n")
if("--results"%in%args){
  d <- fread("results/tables/complete_main_results_7242.tsv")
  match_fields(align(d,s,keys),s,map,tol=1e-7)
  cat("OK  Recomputed results agree with S3\n")
} else cat("No model fitted. Recomputed results were not requested.\n")
