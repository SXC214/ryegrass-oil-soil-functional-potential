# Reconstruct the analysis input matrices without fitting any model.
# Adapted from the archived filtering and design code.
suppressPackageStartupMessages(library(data.table))
options(stringsAsFactors=FALSE)
ck <- function(id,ok) if (!isTRUE(ok)) stop("Check failed: ",id,call.=FALSE)
cpm <- function(m,den) sweep(m,2,den,"/")*1e6
md <- fread("inputs/sample_metadata.tsv")
mats <- readRDS("inputs/predicted_matrices.rds")
conditions <- c("none","HB150","HB350","HB550","PHB500","PHB1500")
cell_levels <- paste0("D",rep(c(60,150),each=12),"_P",rep(rep(0:1,each=6),2),"_",rep(conditions,4))
X <- model.matrix(~0+factor(md$cell_id,levels=cell_levels))
colnames(X) <- cell_levels
rownames(X) <- md$sample_id
C <- as.matrix(fread("inputs/contrast_matrix_71.tsv"),rownames="cell_id")
storage.mode(C) <- "double"
reg <- fread("inputs/contrast_registry_71.tsv")
ck("design", nrow(md)==72L && uniqueN(md$sample_id)==72L && uniqueN(md$pot_id)==36L && qr(X)$rank==24L)
ck("three pots per cell", all(md[,.N,by=cell_id]$N==3L))
ck("paired pots", all(md[,.(ok=.N==2L&&setequal(day,c(60,150))&&uniqueN(condition)==1L&&uniqueN(planting)==1L),by=pot_id]$ok))
ck("contrast matrix",ncol(C)==71L && identical(rownames(C),colnames(X)) &&
   identical(colnames(C),reg$contrast_id) && all(colSums(C)==0) && all(C %in% -1:1))
cand <- B <- list()
for(typ in c("KO","MetaCyc")){
  a <- mats[[paste0(typ,"_60")]]
  b <- mats[[paste0(typ,"_150")]]
  ck(paste(typ,"sample IDs"),setequal(colnames(a),md[day==60,sample_id]) &&
     setequal(colnames(b),md[day==150,sample_id]) && ncol(a)==36 && ncol(b)==36)
  ck(paste(typ,"predictions"),all(is.finite(a)&a>=0) && all(is.finite(b)&b>=0) &&
     !anyDuplicated(rownames(a)) && !anyDuplicated(rownames(b)))
  shared <- intersect(rownames(a),rownames(b))
  m <- cbind(a[shared,],b[shared,])[,md$sample_id]
  den <- c(colSums(a),colSums(b))[md$sample_id]
  shared_den <- colSums(m)
  z <- cpm(m,den)
  v <- apply(log2(z+1),1,var)
  ds <- data.table(feature=shared,nonzero_72=rowSums(m>0),nonzero_60=rowSums(m[,md$day==60]>0),
    nonzero_150=rowSums(m[,md$day==150]>0),mean_CPM=rowMeans(z),variance_log2=v)
  ds[,pass_main:=nonzero_72>=12 & mean_CPM>=1 & variance_log2>1e-12]
  ds[,pass_lenient:=nonzero_72>=6 & mean_CPM>=0.1 & variance_log2>1e-12]
  ds[,pass_strict:=nonzero_72>=24 & mean_CPM>=5 & variance_log2>1e-12]
  ds[,pass_legacy:=pmax(nonzero_60,nonzero_150)>=6 & mean_CPM>=1 & variance_log2>1e-12]
  d <- fread(file.path("inputs",paste0(typ,"_candidates.tsv")),encoding="UTF-8")
  d[,delivered60:=feature %in% rownames(a)]
  d[,delivered150:=feature %in% rownames(b)]
  d <- merge(d,ds,by="feature",all.x=TRUE,sort=FALSE)
  d[,final_decision:=fcase(biological_decision=="background","background",
      biological_decision=="exclude_defer","exclude_defer",!delivered60|!delivered150,"defer_missing_delivery",
      is.na(pass_main)|!pass_main,"defer_filter",default="include")]
  ids <- d[final_decision=="include",feature]
  cand[[typ]] <- d
  B[[typ]] <- list(raw=m,full_cpm=z,full_denominator=den,shared_denominator=shared_den,
    main_background=ds[pass_main==TRUE,feature],lenient_background=ds[pass_lenient==TRUE,feature],
    strict_background=ds[pass_strict==TRUE,feature],legacy_background=ds[pass_legacy==TRUE,feature],
    candidate_ids=ids)
}
ann <- rbindlist(lapply(names(cand),function(t) {
  z <- cand[[t]]
  z[,.(type=t,feature,group,label=if(t=="KO")annotation else description)]
}))
