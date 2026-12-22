#!/usr/bin/env Rscript
# Rebuild all eight Figure S5 panels from per-sample lineage amounts and denominators.
# Usage from the extracted package: Rscript supplementary_data/redraw_FigureS5.R output_folder
# The reference table and workbook are used for QA only. Neither supplies plotted values.
options(stringsAsFactors=FALSE, digits=17)
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
all_args <- commandArgs(FALSE)
script_arg <- sub("^--file=", "", grep("^--file=",all_args,value=TRUE))
if(length(script_arg)!=1L) stop("Run this file with Rscript.")
data_dir <- dirname(normalizePath(script_arg, winslash="/", mustWork=TRUE))
user_args <- commandArgs(TRUE)
if(length(user_args)>1L) stop("Expected at most one argument: the output folder.")
output <- if(length(user_args)) user_args[1] else file.path(getwd(),"FigureS5_redraw")
dir.create(output, showWarnings=FALSE, recursive=TRUE)
output <- normalizePath(output,winslash="/",mustWork=TRUE)
if (output %in% normalizePath(c(data_dir,dirname(data_dir)),winslash="/"))
  stop("Choose a separate output directory.")
from_data <- function(filename) file.path(data_dir,filename)
read_data <- function(filename) {
  path <- from_data(filename)
  con <- if(endsWith(path,".gz")) gzfile(path,"rt",encoding="UTF-8") else file(path,"rt",encoding="UTF-8")
  on.exit(close(con))
  as.data.table(utils::read.delim(con,check.names=FALSE,na.strings="NA",stringsAsFactors=FALSE))
}
save_tsv <- function(x,name) fwrite(x,file.path(output,name),sep="\t",na="NA")
required <- c("data.table","ggplot2","patchwork","scales","ragg","readxl")
invisible(lapply(required,loadNamespace))
assess <- list()
check_numeric <- function(label, observed, expected, tolerance) {
  if(length(observed)!=length(expected)||anyNA(observed)||anyNA(expected)||
     !all(is.finite(observed))||!all(is.finite(expected))) stop("Incomplete comparison: ",label)
  error <- max(abs(observed-expected))
  assess[[length(assess)+1L]] <<- data.table(check=label,n_values=length(observed),max_abs_difference=error,tolerance=tolerance)
  if(error>tolerance) stop(label,": ",format(error, digits=12)," > ",tolerance)
}
compare_by_key <- function(type, measured, expected, key, columns, tolerance) {
  if(anyDuplicated(measured[,..key]) || anyDuplicated(expected[,..key]) ||
     !fsetequal(measured[,..key],expected[,..key]))stop("Different identities in ",type)
  x <- merge(measured,expected,by=key,suffixes=c("_measured","_expected"))
  for(i in seq_along(columns)){
    nm <- columns[i]
    check_numeric(paste(type,nm,sep="."),x[[paste0(nm,"_measured")]],x[[paste0(nm,"_expected")]],tolerance[i])
  }
}
x <- read_data("FigS5_all_lineage_samples.tsv.gz")
stopifnot(nrow(x)==77760L,uniqueN(x$pot_id)==12L,uniqueN(x$sample_id)==24L,uniqueN(x$KO)==4L,
          uniqueN(x$source_id)==810L,uniqueN(x$cell_id)==8L,all(x$amount>=0),all(x$total_KO>0),all(x$full_total>0),
          !anyDuplicated(x[,.(KO,source_id,sample_id)]),all(x[,uniqueN(source_id),by=.(KO,sample_id)]$V1==810L),
          all(unique(x[,.(pot_id,day)])[,uniqueN(day),by=pot_id]$V1==2L),
          all(unique(x[,.(pot_id,cell_id)])[,uniqueN(pot_id),by=cell_id]$V1==3L))
# Derive both metrics anew from each sample's amount. The share and CPM have different denominators.
x[,c("raw_fraction","raw_CPM"):=.(amount/total_KO,amount/full_total*1e6)]
check_numeric("per_sample_fraction_from_amount",x$raw_fraction,x$fraction,1e-11)
check_numeric("per_sample_CPM_from_amount",x$raw_CPM,x$contribution_CPM,1e-9)
mass <- x[,.(amount_sum=sum(amount),KO_total=unique(total_KO),fraction_sum=sum(raw_fraction),
             total_CPM=unique(total_KO/full_total)*1e6,source_CPM_sum=sum(raw_CPM)),by=.(KO,sample_id)]
stopifnot(nrow(mass)==96L)
check_numeric("each_sample_KO_mass",mass$amount_sum,mass$KO_total,1e-8)
check_numeric("each_sample_KO_share",mass$fraction_sum,rep(1,nrow(mass)),1e-11)
check_numeric("each_sample_KO_CPM",mass$source_CPM_sum,mass$total_CPM,1e-9)
line <- x[,.(n_pots=uniqueN(pot_id),mean_amount=mean(amount),sd_amount=stats::sd(amount),
            mean_CPM=mean(raw_CPM),sd_CPM=stats::sd(raw_CPM),
            mean_fraction=mean(raw_fraction),sd_fraction=stats::sd(raw_fraction)),by=.(KO,source_id,cell_id)]
stopifnot(nrow(line)==25920L,all(line$n_pots==3L))
# The selected set was frozen for this figure. Verify its original rule across all eight cells.
ranking<-line[,.(mean_CPM_8cells=mean(mean_CPM),n_cells=.N),by=.(KO,source_id)][order(KO,-mean_CPM_8cells,source_id)]
ranking[,rank_8cells:=seq_len(.N),by=KO]
selected<-read_data("FigS5_selected_sources.tsv")
stopifnot(all(ranking$n_cells==8L),nrow(selected)==20L,all(selected[, .N,by=KO]$N==5L))
compare_by_key("original_top_five",ranking[rank_8cells<=5],selected,c("KO","source_id"),
               c("rank_8cells","mean_CPM_8cells"),c(0,1e-9))
x[,display_source:="Other"]
x[selected,on=.(KO,source_id),display_source:=i.source_id]
# Sum the 805 remainder lineages WITHIN each sample before computing the between-pot SD.
display_samples<-x[,.(n_lineages=.N,source_amount=sum(amount),total_KO=unique(total_KO),full_total=unique(full_total)),
                   by=.(KO,gene,cell_id,condition,planting,day,sample_id,pot_id,display_source)]
display_samples[,c("fraction","contribution_CPM"):=.(source_amount/total_KO,source_amount/full_total*1e6)]
stopifnot(nrow(display_samples)==576L,all(display_samples[display_source=="Other",n_lineages]==805L),
          all(display_samples[display_source!="Other",n_lineages]==1L))
cells<-display_samples[,.(n_pots=uniqueN(pot_id),n_lineages=unique(n_lineages),
       mean_amount=mean(source_amount),sd_amount=stats::sd(source_amount),
       mean_CPM=mean(contribution_CPM),sd_CPM=stats::sd(contribution_CPM),
       mean_fraction=mean(fraction),sd_fraction=stats::sd(fraction)),
       by=.(KO,gene,cell_id,condition,planting,day,display_source)]
stopifnot(nrow(cells)==192L,all(cells$n_pots==3L))
share_check<-cells[,.(fraction_sum=sum(mean_fraction)),by=.(KO,cell_id)]
check_numeric("each_cell_share",share_check$fraction_sum,rep(1,nrow(share_check)),1e-11)
# Check every displayed record and both axes against the independently archived plotting table.
key<-c("KO","cell_id","display_source")
reference<-read_data("FigS5_plot_reference.tsv")
compare_by_key("archived_plot_reference",cells,reference,key,c("mean_CPM","mean_fraction"),c(1e-9,1e-11))
wb<-file.path(dirname(dirname(data_dir)),"tables","TableS4_genus_source_contributions.xlsx")
sheet <- function(name) as.data.table(readxl::read_excel(wb,sheet=name))
s4_members<-sheet("FigS5_source_members")
if ("full_lineage" %in% names(s4_members)) setnames(s4_members, "full_lineage", "genus_lineage")
member_key<-c("KO","source_id","genus_lineage","display_source")
stopifnot(nrow(s4_members)==3240L,fsetequal(unique(x[,..member_key]),s4_members[,..member_key]))
cell_metrics<-c("n_pots","mean_amount","sd_amount","mean_CPM","sd_CPM","mean_fraction","sd_fraction")
cell_tols<-c(0,1e-8,1e-8,1e-9,1e-9,1e-11,1e-11)
compare_by_key("S4_lineage_cells",line,sheet("FigS5_all_lineage_cells"),c("KO","cell_id","source_id"),cell_metrics,cell_tols)
compare_by_key("S4_display_samples",display_samples,sheet("FigS5_display_samples"),
               c("KO","sample_id","display_source"),c("n_lineages","source_amount","total_KO","full_total","contribution_CPM","fraction"),c(0,1e-8,1e-8,1e-6,1e-9,1e-11))
compare_by_key("S4_display_cells",cells,sheet("FigS5_display_cells"),key,c("n_lineages",cell_metrics),c(0,cell_tols))
save_tsv(cells[order(KO,condition,planting,day,display_source)],"FigureS5_rebuilt_cells.tsv")

colours<-read_data("FigS5_source_colors.tsv")
palette<-setNames(colours$hex,colours$source_id)
source_labels<-setNames(colours$display_label,colours$source_id)
legend_order<-colours[source_id%in%cells$display_source,source_id]
source(from_data("validate_categorical_palette.R"),local=TRUE,encoding="UTF-8")
validate_categorical_palette(palette,categories=legend_order,reuse_policy="forbid",
       scope="Source lineage identity across all eight Figure S5 panels")
cells[,display_source:=factor(display_source,levels=names(palette))]
cells[,cell_group:=factor(paste(ifelse(condition=="none","None","HB150"),paste0("P",planting)),
                  levels=c("None P0","None P1","HB150 P0","HB150 P1"))]
genes<-c(K05550="benB/xylY",K01856="catB",K03464="catC",K01055="pcaD")
plots<-list()
layers<-list()
theme_set(theme_minimal(base_size=10,base_family="sans")+
  theme(panel.grid.minor=element_blank(),plot.title=element_text(face="bold",size=12),
        strip.text=element_text(face="bold",size=10),legend.position="bottom",
        axis.title=element_text(size=10),plot.margin=margin(8,10,8,8)))
for(ko in names(genes)){
  d<-cells[KO==ko]
  for(metric in c("mean_fraction","mean_CPM")){
    p<-ggplot(d,aes(factor(day),.data[[metric]],fill=display_source))+
      geom_col(width=.73,show.legend=TRUE)+facet_grid(~cell_group)+
      scale_fill_manual(values=palette,limits=legend_order,breaks=legend_order,drop=FALSE,
             labels=function(z)unname(source_labels[z]),name=NULL)+
      guides(fill=guide_legend(ncol=3,byrow=TRUE))+
      labs(title=paste(genes[[ko]],ko),x=NULL,y=if(metric=="mean_fraction")"Mean within-KO fraction" else "Mean contribution CPM")+
      theme(panel.grid.major.x=element_blank(),axis.text.x=element_text(size=9),strip.text=element_text(size=8.5),
            legend.text=element_text(size=9),legend.key.size=grid::unit(.35,"cm"))
    if(metric=="mean_fraction"){
      p<-p+scale_y_continuous(labels=scales::label_percent(),breaks=c(0,.25,.5,.75,1),
                 expand=expansion(mult=c(0,.02)))+coord_cartesian(ylim=c(0,1))
    }else{p<-p+scale_y_continuous(expand=expansion(mult=c(0,.04)))}
    index<-length(plots)+1L;plots[[index]]<-p
    rendered<-ggplot_build(p)
    segments<-as.data.table(rendered$data[[1]])
    layout<-as.data.table(rendered$layout$layout)
    segments[layout,on="PANEL",cell_group:=i.cell_group]
    segments[,display_source:=names(palette)[match(toupper(fill),toupper(palette))]]
    segments[,day:=c(60L,150L)[as.integer(x)]]
    segments[,KO:=ko]
    segments[,cell_id:=paste0("D",day,"_",sub("^.* P","P",cell_group),"_",ifelse(grepl("^None",cell_group),"none","HB150"))]
    segments[,height:=ymax-ymin]
    expected<-reference[KO==ko,.(KO,cell_id,display_source,height=get(metric))]
    compare_by_key(paste0("rendered_",ko,"_",metric),segments,expected,key,"height",if(metric=="mean_fraction")1e-11 else 1e-9)
    layers[[index]]<-data.table(panel=index,KO=ko,metric=metric,facets=uniqueN(segments$PANEL),
                               bars=uniqueN(segments[,.(PANEL,x)]),segments=nrow(segments))
  }
}
layer_report<-rbindlist(layers)
stopifnot(nrow(layer_report)==8L,all(layer_report$facets==4L),all(layer_report$bars==8L),all(layer_report$segments==48L))
p<-wrap_plots(plots,ncol=2,guides="collect")&theme(legend.position="bottom")
ggsave(file.path(output,"FigureS5_redraw.pdf"),p,width=13.8,height=13.5,units="in",device=grDevices::cairo_pdf,bg="white")
ggsave(file.path(output,"FigureS5_redraw.png"),p,width=13.8,height=13.5,units="in",dpi=600,device=ragg::agg_png,bg="white")
save_tsv(rbindlist(assess),"FigureS5_numeric_QA.tsv")
save_tsv(layer_report,"FigureS5_rendered_panels.tsv")
writeLines(capture.output(utils::sessionInfo()),file.path(output,"sessionInfo.txt"))
cat("Rebuilt",nrow(x),"lineage records into 576 sample groups and 192 plotted summaries.\n")
print(rbindlist(assess)[grepl("^archived_plot_reference",check)])
cat("PDF, 600-dpi PNG and numeric/layer checks were written to the output directory.\n")

