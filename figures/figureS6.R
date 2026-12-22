# Archived day-150 direct-neighbor panels for Figure S6.
options(stringsAsFactors=FALSE,encoding="UTF-8",warn=1)
if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(data.table);library(igraph);library(ggplot2);library(ggrepel)})
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(),value=TRUE)[1]),winslash="/")))
args <- commandArgs(trailingOnly=TRUE)
out_dir <- if(length(args)) args[1] else file.path(root,"generated")
for(k in c("figures","qa"))dir.create(file.path(out_dir,k),recursive=TRUE,showWarnings=FALSE)
rd <- function(f)fread(file.path(root,"context","data",f))
N <- rd("FigureS6_nodes.tsv")
E <- rd("FigureS6_edges.tsv")
C <- rd("candidate80.tsv")
stopifnot(identical(as.integer(table(E$panel)),c(2L,8L,3L,2L)),
          all(E$rho>.6 & E$p_estimate<.05),
          all(E$q_raw_BH_network>=.05 & E$q_guard_BH_network>=.05))
gpal<-c("Mycobacterium"="#009E73","Gordonia"="#D55E00","Neighbor"="#8B90A0")
th<-theme_void(base_size=10,base_family="sans")+theme(plot.title=element_text(face="bold",size=12,hjust=.5),plot.subtitle=element_text(size=9,hjust=.5,color="#4B5F70"),legend.position="bottom",legend.text=element_text(size=8),legend.title=element_text(size=9),plot.margin=margin(8,12,8,12))
# Exact target-incident edges only, with all true names; other neighbor-neighbor edges omitted.
targets<-C[is_target==TRUE,genus_id]
ego<-function(id,title){
 ee<-E[network_id==id & (from%in%targets | to%in%targets)];vi<-union(targets,union(ee$from,ee$to));nd<-copy(N[network_id==id & genus_id%in%vi & eligible==TRUE]);g<-graph_from_data_frame(ee[,.(from,to)],directed=FALSE,vertices=data.frame(name=nd$genus_id));set.seed(10)
 xy<-layout_with_fr(g,niter=2000,weights=NA);xy<-sweep(xy,2,colMeans(xy));xy<-xy/max(abs(xy));nd[,`:=`(x=xy[match(genus_id,V(g)$name),1],y=xy[match(genus_id,V(g)$name),2],role=ifelse(is_target,genus,"Neighbor"))]
 ee[,`:=`(x=nd$x[match(from,nd$genus_id)],y=nd$y[match(from,nd$genus_id)],xend=nd$x[match(to,nd$genus_id)],yend=nd$y[match(to,nd$genus_id)])]
 nd[,label:=gsub("^unclassified_([a-z])_","Uncl. \\1.\n",genus)]
 nd[nchar(genus)>40,label:=gsub("-","-\n",label,fixed=TRUE)]
 ggplot()+geom_segment(data=ee,aes(x=x,y=y,xend=xend,yend=yend,linewidth=rho),color="#8798A6",alpha=.8)+geom_point(data=nd,aes(x,y,fill=role),shape=21,size=5,color="white")+
 geom_text_repel(data=nd,aes(x,y,label=label),size=3.2,seed=20,max.overlaps=Inf,box.padding=.7,min.segment.length=0)+scale_fill_manual(values=gpal,name=NULL)+scale_linewidth_continuous(range=c(.4,1),guide="none")+coord_equal(xlim=c(-1.35,1.35),ylim=c(-1.35,1.35),clip="off")+labs(title=title,subtitle=paste0("Day 150 | ",nrow(ee)," target-incident nominal edges | target BH edges = 0"))+th
}
ep<-list(ego("P0_HB_SET_D150","A  HB | Unplanted"),ego("P1_HB_SET_D150","B  HB | Planted"),ego("P0_PHB_SET_D150","C  PHB | Unplanted"),ego("P1_PHB_SET_D150","D  PHB | Planted"))
p<-cowplot::plot_grid(cowplot::plot_grid(plotlist=lapply(ep,function(z)z+theme(legend.position="none")),ncol=2),cowplot::get_legend(ep[[1]]),ncol=1,rel_heights=c(1,.07))
ggsave(file.path(out_dir,"figures","FigureS6.png"),p,width=12.8,height=10.8,dpi=600,bg="white",limitsize=FALSE)
ggsave(file.path(out_dir,"qa","FigureS6_preview.png"),p,width=12.8,height=10.8,dpi=160,bg="white",limitsize=FALSE)
ggsave(file.path(out_dir,"figures","FigureS6.pdf"),p,width=12.8,height=10.8,device=cairo_pdf,limitsize=FALSE)
cat("Figure S6 rebuilt with 2, 8, 3 and 2 nominal target-incident edges.\n")
