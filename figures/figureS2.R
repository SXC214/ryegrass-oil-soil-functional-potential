# Figure S2. Paired predicted KO abundances and untransformed arithmetic means.
# From the repository root, first run Rscript --vanilla figures/supplement_data.R
# Then run Rscript --vanilla figures/figureS2.R
if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(ggplot2);library(data.table)})
input <- file.path("generated","supplement")
output <- file.path("generated","figures")
preview <- file.path("generated","qa")
dir.create(output,showWarnings=FALSE,recursive=TRUE)
dir.create(preview,showWarnings=FALSE,recursive=TRUE)
files <- file.path(input,c("FigureS2_samples.tsv","FigureS2_means.tsv"))
if (!all(file.exists(files))) stop("First run Rscript --vanilla figures/supplement_data.R from the repository root.")
raw <- fread(files[1])
av <- fread(files[2])
panels <- c("benB | K05550 / No addition","benB | K05550 / HB150",
            "alkB | K00496 / No addition","alkB | K00496 / PHB500")
# Colour identifies planting status across all four panels. Different statuses
# must have different colours. The dark lines connect group means.
plants <- c(Unplanted="#A65F3B",Planted="#267A67")
stopifnot(nrow(raw)==48L,nrow(av)==16L,all(is.finite(raw$CPM) & raw$CPM>=0),
  setequal(raw$panel,panels),setequal(av$panel,panels),setequal(raw$day,c(60,150)),
  setequal(raw$planting_status,names(plants)),!anyDuplicated(unname(plants)),
  !anyDuplicated(raw,by=c("panel","pot_id","day")),all(raw[, .N,by=.(panel,pot_id,planting)]$N==2L),
  !anyDuplicated(av,by=c("panel","day","planting_status")))
check <- merge(av,raw[,.(pot_count=uniqueN(pot_id),expected=mean(CPM)),by=.(panel,day,planting_status)],
               by=c("panel","day","planting_status"))
stopifnot(nrow(check)==16L,all(check$pot_count==3L),all(check$n_pots==3L),
          max(abs(check$expected-check$mean_CPM))<1e-9)
setorder(raw,panel_row,day,-planting,panel_column,replicate)
setorder(av,panel_row,day,-planting,panel_column)
for (d in list(raw,av)) {
  d[,plant:=factor(planting_status,levels=names(plants))]
  d[,panel:=factor(panel,levels=panels)]
}
p <- ggplot(raw,aes(day,CPM,color=plant))+
  geom_line(aes(group=pot_id),alpha=.4,linewidth=.5)+
  geom_point(size=2,alpha=.65)+
  geom_line(data=av,aes(day,mean_CPM,group=plant),inherit.aes=FALSE,color="#242F3A",linewidth=.8)+
  geom_point(data=av,aes(day,mean_CPM,color=plant),inherit.aes=FALSE,shape=18,size=3.7)+
  facet_wrap(~panel,ncol=2,scales="free_y")+
  scale_x_continuous(breaks=c(60,150),limits=c(55,155))+
  scale_color_manual(values=plants,drop=FALSE)+
  labs(x="Day",y="Predicted KO CPM",color="Planting")+
  theme_bw(base_size=11,base_family="sans")+
  theme(panel.grid.minor=element_blank(),strip.background=element_rect(fill="#EEF2F5"),
        legend.position="bottom",plot.title.position="plot",plot.margin=margin(10,15,10,10))
ggsave(file.path(output,"FigureS2.png"),p,width=9.8,height=6.6,dpi=600,device=ragg::agg_png,bg="white")
ggsave(file.path(output,"FigureS2.pdf"),p,width=9.8,height=6.6,device=grDevices::cairo_pdf,bg="white")
ggsave(file.path(preview,"FigureS2_preview.png"),p,width=9.8,height=6.6,dpi=125,device=ragg::agg_png,bg="white")
cat("Figure S2: 48 paired observations and 16 arithmetic means, 5880 x 3960 pixels at 600 dpi.\n")
