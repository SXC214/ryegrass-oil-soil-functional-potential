# Source tables for Table 1 and supplementary Figures S1-S4 and S7.
# Run Rscript figures/supplement_data.R from the repository root.
# Existing model estimates, diagnostics and multiplicity adjustments are retained.
if (.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(data.table);library(readxl)})
out <- file.path("generated","supplement")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
sheet <- function(number,name) {
  p <- list.files("tables",pattern=paste0("^TableS",number,"_.*[.]xlsx$"),full.names=TRUE)
  stopifnot(length(p)==1L)
  as.data.table(read_excel(p,sheet=name,na=c("","NA")))
}
write_data <- function(d,name,expected,keys) {
  stopifnot(nrow(d)==expected,!anyDuplicated(d,by=keys))
  path <- file.path(out,paste0(name,".tsv"))
  fwrite(d,path,sep="\t",quote="auto",na="NA",eol="\n")
  reread <- fread(path,encoding="UTF-8")
  stopifnot(identical(names(d),names(reread)),nrow(reread)==expected)
  cat(sprintf("%-28s %4d rows\n",name,expected))
}
conds <- c("none","HB150","HB350","HB550","PHB500","PHB1500")
s <- sheet(3,"All71_results")
s[,sheet_row:=.I+1L]
s[,c("day","planting"):=lapply(.SD,as.integer),.SDcols=c("day","planting")]
s[,status:=fcase(robust_significant==1,"All checks",main_FDR_significant==1,"Main FDR only",default="No main FDR support")]
s[,contrast_description:=NULL] # Retain the signed expression and original ID.
stopifnot(nrow(s)==7242L,all(table(s$feature,s$contrast_id)==1L),all(is.finite(s$effect)),
  all((s$robustness_status=="supported_all_checks")==as.logical(s$robust_significant)),
  all((s$q<0.05)==as.logical(s$main_FDR_significant)))
meta <- fread("metadata/samples.tsv")
stopifnot(nrow(meta)==72L,!anyDuplicated(meta$sample_id),all(table(meta$pot_id,meta$day)==1L),
          setequal(meta$condition,conds),all(table(meta$cell_id)==3L))

# Table 1 uses all 102 features, whereas Figure S1 shows a fixed subset.
p <- s[contrast_class=="P"]
stopifnot(nrow(p)==1224L)
counts <- p[,.(n_tested=.N,n_main_FDR=sum(main_FDR_significant),n_stable=sum(robust_significant),
  n_stable_positive=sum(robust_significant==1 & effect>0),
  n_stable_negative=sum(robust_significant==1 & effect<0)),by=.(condition,day,type)]
ref <- sheet(3,"Planting_counts_by_cond")
setorderv(counts,c("condition","day","type"))
setorderv(ref,c("condition","day","type"))
stopifnot(isTRUE(all.equal(as.data.frame(counts),as.data.frame(ref),check.attributes=FALSE)),
          all(counts$n_stable==counts$n_stable_positive+counts$n_stable_negative))
counts <- counts[order(match(condition,conds),day,type)]
counts[,display:=sprintf("%d (%d/%d)",n_stable,n_stable_positive,n_stable_negative)]
wide <- dcast(counts,condition~day+type,value.var="display")
wide <- wide[match(conds,condition),c("condition","60_KO","60_MetaCyc","150_KO","150_MetaCyc"),with=FALSE]
setnames(wide,2:5,c("D60_KO","D60_MetaCyc","D150_KO","D150_MetaCyc"))
wide[condition=="none",condition:="None"]
write_data(wide,"Table1",6L,"condition")
write_data(counts,"Table1_counts",24L,c("condition","day","type"))

# Display sequence follows the published panels. Pairs of gene symbols denote a single KO.
genes <- c(K05549="benA/xylX",K05550="benB/xylY",K05784="benC/xylZ",K03381="catA",
  K01856="catB",K03464="catC",K01055="pcaD",K00481="pobA",K00448="pcaG",
  K01692="paaF/echA",K00019="bdhA",K01028="scoA",K01029="scoB",K00496="alkB",
  K00164="sucA",K01825="fadB",K14727="pcaL",K00055="Aryl-alcohol DH",K00249="acd",
  K02554="mhpD",K03379="chnB")
paths <- c("CATECHOL-ORTHO-CLEAVAGE-PWY"="Catechol ortho / beta-ketoadipate",
  "PWY-5417"="Catechol ortho III (PWY-5417)","PROTOCATECHUATE-ORTHO-CLEAVAGE-PWY"="Protocatechuate ortho",
  "PWY-5178"="Toluene IV (PWY-5178)")
labels <- c(setNames(paste(genes,names(genes)),names(genes)),paths)
ids1 <- c(names(genes)[1:17],names(paths)[1:3])
s1 <- p[feature %in% ids1]
s1[,":="(display_label=unname(labels[feature]),display_row=match(feature,ids1),
         facet_order=match(condition,conds),display_column=match(day,c(60,150)))]
s1[,heatmap_symbol:=fcase(robust_significant==1,"filled",main_FDR_significant==1,"open",default="none")]
setorder(s1,facet_order,display_row,display_column)
stopifnot(all(table(s1$feature,s1$condition,s1$day)==1L),uniqueN(s1[type=="KO",feature])==17,
  uniqueN(s1[type=="MetaCyc",feature])==3,any(s1$main_FDR_significant==0),!anyNA(s1$display_label))
write_data(s1,"FigureS1",240L,c("feature","contrast_id"))

# Figure S2: four sets of paired trajectories and their untransformed arithmetic means.
ko <- fread("metadata/KO_candidate_CPM_matrix.tsv")
stopifnot(identical(names(ko)[-1],meta$sample_id),!anyDuplicated(ko$feature))
selected <- data.table(feature=c("K05550","K05550","K00496","K00496"),
  gene=c("benB","benB","alkB","alkB"),condition=c("none","HB150","none","PHB500"),
  panel_row=c(1,1,2,2),panel_column=c(1,2,1,2))
selected[,panel:=paste(gene,"|",feature,"/",ifelse(condition=="none","No addition",condition))]
long <- melt(ko[feature %in% selected$feature],id.vars="feature",
    variable.name="sample_id",value.name="CPM",variable.factor=FALSE)
s2 <- merge(merge(long,meta,by="sample_id"),selected,by=c("feature","condition"))
setorder(s2,panel_row,panel_column,planting,pot_id,day)
stopifnot(all(is.finite(s2$CPM)),all(s2[, .N,by=.(panel,pot_id)]$N==2L),
  all(s2[, .N,by=.(panel,planting,day)]$N==3L))
means <- s2[,.(n_pots=.N,mean_CPM=mean(CPM)),by=.(panel_row,panel_column,panel,feature,gene,
  condition,planting,planting_status,day)]
write_data(s2,"FigureS2_samples",48L,c("feature","sample_id"))
write_data(means,"FigureS2_means",16L,c("panel","planting","day"))

# Figure S3: preserve every displayed comparison irrespective of support.
hb <- c(names(genes)[1:7],names(paths)[c(1,2,4)])
dose <- c("HB350_vs_HB150","HB550_vs_HB150","HB550_vs_HB350")
a_ids <- paste0("D_D60_P1_",dose)
b_ids <- c(paste0("DT_P1_",dose),paste0("PDT_",dose))
c_ids <- c("K00055","K00249","K01028","K01029","K01692","K02554","K03379","K14727")
d_ids <- c("D_D60_P1_PHB1500_vs_PHB500","D_D150_P1_PHB1500_vs_PHB500","PD_D150_PHB1500_vs_PHB500")
heat <- function(letter,ids) {
  d <- s[feature%in%hb & contrast_id%in%ids]
  stopifnot(nrow(d)==length(hb)*length(ids))
  d[,":="(panel=letter,display_row=match(feature,hb),display_column=match(contrast_id,ids),
    display_label=unname(labels[feature]),column_label=paste(
       fcase(contrast_class=="DT","DT P1",contrast_class=="PDT","PDT",default="D P1 day 60"),
       high_level,"-",low_level),
    heatmap_symbol=fcase(robust_significant==1,"filled",main_FDR_significant==1,"open",default="none"))]
  d
}
phb <- s[contrast_id=="PDT_PHB1500_vs_PHB500"]
phb[,displayed_in_panel_C:=feature%in%c_ids]
stopifnot(setequal(phb[robust_significant==1,feature],c_ids))
pc <- phb[displayed_in_panel_C==TRUE]
pc[,":="(panel="C",display_row=match(feature,c_ids),display_column=1L,display_label=unname(labels[feature]))]
pc[,displayed_in_panel_C:=NULL]
pd <- s[feature=="K00496" & contrast_id%in%d_ids]
pd[,":="(panel="D",display_row=match(contrast_id,d_ids),display_column=1L)]
pd[,display_label:=c("D: planted, day 60","D: planted, day 150","PD: day 150")[display_row]]
s3 <- rbindlist(list(heat("A",a_ids),heat("B",b_ids),pc,pd),use.names=TRUE,fill=TRUE)
setorder(s3,panel,display_row,display_column)
stopifnot(all(as.integer(table(s3$panel))==c(30,60,8,3)),!anyNA(s3$display_label),
  sum(pd$main_FDR_significant==0)==2L)
write_data(s3,"FigureS3",101L,c("panel","feature","contrast_id"))
write_data(phb,"FigureS3_all_PHB_PDT",102L,"feature")

# Figure S4. Display rankings in A-D use the absolute value of the arithmetic M.
# Read the full precision from the ranked sheet and check the rounded summary.
s4 <- sheet(4,"Summary_Figure5_sources")
ranked <- sheet(4,"HB150_M_4KO_ranked")
top <- ranked[rank_abs_M<=5]
stopifnot(nrow(ranked)==3240L,all(table(ranked$KO)==810L),all(table(top$KO)==5L),
  all(top$LOPO_n==36),all(top$top5_selected==1))
panel_key <- c(K05550="A",K01856="B",K03464="C",K01055="D")
s4[,panel:=fcase(contrast_id=="PT_PHB500","E",contrast_id=="D_D60_P1_HB350_vs_HB150","F",
                 default=unname(panel_key[KO]))]
s4[,display_row:=seq_len(.N),by=panel]
s4[panel=="E",display_row:=match(source_id,c("G0058","G0059"))]
s4[,gene_label:=ifelse(KO=="K05550","benB/xylY",gene)]
s4[,summary_row:=.I+1L]
setorder(s4,panel,display_row)
stopifnot(identical(as.integer(table(s4$panel)),c(5L,5L,5L,5L,2L,1L)),
          !anyNA(s4$display_row),all(s4[panel%in%LETTERS[1:4],contrast_id]=="M_HB150_vs_none"))
id4 <- function(d) paste(d$KO,d$contrast_id,d$source_id)
index <- match(id4(s4)[1:20],id4(top))
stopifnot(!anyNA(index),all(s4$display_row[1:20]==top$rank_abs_M[index]))
# Full-precision values in E and F are obtained from the archived sample-level
# contributions. The 36 omissions below are arithmetic summaries, with no fit.
per_sample_path <- "sources/Source_NSTI/inputs/archive_comparison.tsv.gz"
a <- as.data.table(read.delim(per_sample_path,check.names=FALSE))
a <- merge(a,meta[,.(day,sample_id,pot_id,planting,condition)],by=c("day","sample_id"))
stopifnot(!anyDuplicated(a,by=c("sample_id","KO","source_id")))
get_contrast <- function(k,g,panel_id){
  d <- a[KO==k & source_id==g]
  stopifnot(nrow(d)==72L)
  if(panel_id=="E") {
    d <- d[condition=="PHB500"]
    d[,weight:=(2*planting-1)*ifelse(day==150,1,-1)]
  } else {
    stopifnot(panel_id=="F")
    d <- d[day==60 & planting==1 & condition%in%c("HB350","HB150")]
    d[,weight:=ifelse(condition=="HB350",1,-1)]
  }
  # Each cell contributes its equally weighted mean across the retained pots.
  calculate <- function(drop) {
    m <- d[pot_id!=drop,.(value=mean(archived_source_CPM)*weight[1]),by=.(day,condition,planting)]
    sum(m$value)
  }
  omitted <- vapply(unique(meta$pot_id),calculate,numeric(1))
  c(calculate(""),min(omitted),max(omitted))
}
extra <- t(vapply(21:23,function(i)get_contrast(s4$KO[i],s4$source_id[i],s4$panel[i]),numeric(3)))
exact <- rbind(as.matrix(top[index,.(delta_contribution_CPM,LOPO_CPM_min,LOPO_CPM_max)]),extra)
ref4 <- as.matrix(s4[,.(delta_CPM,deletion_min,deletion_max)])
stopifnot(all(abs(exact-ref4)<5.01e-7))
s4[,":="(delta_CPM=exact[,1],deletion_min=exact[,2],deletion_max=exact[,3],
         n_omissions=36L,range_type="leave-one-pot-out minimum and maximum")]
write_data(s4,"FigureS4",23L,c("KO","contrast_id","source_id"))

# Figure S7. Reuse the adjusted coordinates and main HC3 slopes from Table S6.
model <- sheet(6,"All8_regression_models")
point <- sheet(6,"Adjusted_scatter_data")
diag <- sheet(6,"Influence_diagnostics")
setorder(model,test_id)
stopifnot(identical(model$test_id,sprintf("CF%02d",1:8)),all(model$model_setting=="main"),
  all(model$covariance_estimator=="HC3"),all(model$q>=0.05),all(model$CI_low<=0 & model$CI_high>=0),
  identical(model$feature,c("K00496","K05550","K03381","PWY-5415","K00019","K05549","K05550","K00481")),
  identical(model$chemical_variable,c(rep("TPH",4),"OA01","OA23","OA23","OA26")))
model[,":="(panel=rep(c("A","B"),each=4),display_row=rep(1:4,2),
   display_label=c("alkB","benB","catA","PWY-5415","3HB / bdhA","Benzoate / benA","Benzoate / benB","4HBA / pobA"),
   chemical_label=c(rep("TPH",4),"3-hydroxybutyrate","Benzoate","Benzoate","4-hydroxybenzoate"),
   x_units=ifelse(domain=="TPH","TPH decrease in percentage points per unit change in log2(CPM + 1)",
                            "Change in log2(CPM + 1) per unit log2 acid concentration change"))]
selected <- c(CF01="C",CF05="D",CF07="E",CF08="F")
stopifnot(nrow(point)==216L,nrow(diag)==216L,!anyDuplicated(point,by=c("test_id","pot_id")),
          !anyDuplicated(diag,by=c("test_id","pot_id")))
pts <- merge(point[test_id%in%names(selected)],diag[,.(test_id,pot_id,leverage,threshold_leverage,
  exceeds_leverage_cutoff)],by=c("test_id","pot_id"))
pts <- merge(pts,model[,.(test_id,feature,chemical_label,gene_or_pathway,slope,n,q)],by="test_id")
pts[,":="(panel=unname(selected[test_id]),intercept=0,
          point_label=ifelse(exceeds_leverage_cutoff==1,pot_id,""),
          planting_status=ifelse(planting==1,"Planted","Unplanted"),
          point_shape=ifelse(planting==1,"triangle","circle"),
          x_variable=ifelse(test_id=="CF01","adjusted change in log2(CPM + 1)","adjusted log2 concentration ratio"),
          y_variable=ifelse(test_id=="CF01","adjusted TPH decrease (percentage points)","adjusted change in log2(CPM + 1)"))]
setorder(pts,panel,pot_id)
stopifnot(identical(as.integer(table(pts$panel)),c(36L,18L,18L,18L)),all(pts[panel!="C",planting]==1),
          all(is.finite(pts$adjusted_x)&is.finite(pts$adjusted_y)),
          identical(pts[point_label!="",point_label],"E1_T1_3"),pts[point_label!="",panel]=="F")
write_data(model,"FigureS7_models",8L,"test_id")
write_data(pts,"FigureS7_scatter",90L,c("test_id","pot_id"))
cat("Checked all source tables. No model fitting or multiple-testing adjustment was performed.\n")
