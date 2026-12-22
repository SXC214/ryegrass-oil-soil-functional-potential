# Figure S7. Archived plotting code adapted to the three Table S6 worksheets.
# Run Rscript figures/figureS7.R from the repository root. No model is fitted.
# Optionally supply an output directory in place of generated/.
if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
options(stringsAsFactors=FALSE,encoding="UTF-8")
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
root <- dirname(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(),value=TRUE)[1]),winslash="/")))
args <- commandArgs(trailingOnly=TRUE)
out <- if(length(args)) args[1] else file.path(root,"generated")
for (k in c("figures","qa"))dir.create(file.path(out,k),recursive=TRUE,showWarnings=FALSE)
book <- file.path(root,"tables","TableS6_chemistry_associations.xlsx")
rd <- function(sheet)as.data.table(readxl::read_excel(book,sheet=sheet,na="NA"))
p <- rd("All8_regression_models")
sc <- rd("Adjusted_scatter_data")
diag <- rd("Influence_diagnostics")
setnames(p,"slope","effect")
setnames(diag,"exceeds_leverage_cutoff","flag_leverage")
stopifnot(nrow(p)==8L,setequal(p$test_id,sprintf("CF%02d",1:8)),
          all(p$model_setting=="main" & p$covariance_estimator=="HC3"),
          nrow(sc)==216L,nrow(diag)==216L,
          !anyDuplicated(sc[,.(test_id,pot_id)]),!anyDuplicated(diag[,.(test_id,pot_id)]),
          setequal(paste(sc$test_id,sc$pot_id),paste(diag$test_id,diag$pot_id)),
          all(is.finite(c(p$effect,p$q,p$CI_low,p$CI_high,sc$adjusted_x,sc$adjusted_y))))
for (i in seq_len(nrow(p))) stopifnot(sc[test_id==p$test_id[i],.N]==p$n[i])
# Archived six-condition palette in its original order.
pal <- c(none="#676767", HB150="#0072B2", HB350="#009E73", HB550="#D55E00",
         PHB500="#CC79A7", PHB1500="#9B7900")
conditions <- names(pal)
stopifnot(setequal(sc$condition,conditions),!anyDuplicated(pal))
theme_set(theme_bw(base_family='Arial',base_size=9)+theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#EDF0F2',linewidth=.25),panel.border=element_rect(colour='#ADB8C0',linewidth=.35),axis.text=element_text(colour='#233447',size=8.5),axis.title=element_text(size=9),legend.position='bottom',legend.text=element_text(size=8.5),legend.title=element_text(size=8.5),legend.key.height=grid::unit(9,'pt'),legend.key.width=grid::unit(11,'pt'),plot.tag=element_text(face='bold',size=15),plot.tag.position=c(0,1),plot.margin=margin(8,8,5,7)))
qfmt<-function(q)formatC(q,digits=3,format='f')
forest<-function(ids,labels,axis,tag) {
  d<-p[match(ids,test_id)];d[,row:=factor(seq_len(.N),levels=rev(seq_len(.N)))];d[,q_label:=paste0('q = ',qfmt(q))]
  xr<-range(c(0,d$CI_low,d$CI_high));span<-diff(xr)
  ggplot(d,aes(effect,row))+geom_vline(xintercept=0,colour='#9DA7AE',linewidth=.4)+
    geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.13,linewidth=.65,colour='#30475D')+
    geom_point(size=2.5,colour='#203F58')+
    geom_text(aes(x=xr[2]+.08*span,label=q_label),hjust=0,size=2.8,colour='#3F5262')+
    scale_y_discrete(labels=parse(text=rev(labels)))+
    scale_x_continuous(breaks=scales::breaks_pretty(n=4)(xr),expand=expansion(mult=c(.02,0)))+
    coord_cartesian(xlim=c(xr[1]-.03*span,xr[2]+.65*span),clip='off')+
    labs(x=axis,y=NULL,tag=tag)+theme(panel.grid.major.y=element_blank(),axis.text.y=element_text(size=9))
}
short<-c(CF01='alkB',CF02='benB',CF03='catA',CF04='PWY-5415',CF05='3HB / bdhA',CF06='Benzoate / benA',CF07='Benzoate / benB',CF08='4HBA / pobA')
gene<-c(CF01='alkB',CF02='benB',CF03='catA',CF04='PWY-5415',CF05='bdhA',CF06='benA',CF07='benB',CF08='pobA')
acidlabel<-c(CF05='3-hydroxybutyrate',CF06='Benzoate',CF07='Benzoate',CF08='4-hydroxybenzoate')
scatter<-function(id,tag,with_title=FALSE) {
  d<-copy(sc[test_id==id]);a<-p[test_id==id];d[,`:=`(condition=factor(condition,levels=conditions),plant=factor(ifelse(planting==1,'Planted','Unplanted'),levels=c('Unplanted','Planted')))]
  lab<-paste0('n = ',a$n,'; q = ',qfmt(a$q))
  xlab<-if(a$domain=='TPH') {
    if(id=='CF04')bquote(atop('Adjusted change in log2(CPM + 1)',.(gene[[id]]))) else bquote(atop('Adjusted change in log2(CPM + 1)',italic(.(gene[[id]]))))
  } else paste0('Adjusted log2 concentration change\n',acidlabel[[id]])
  ylab<-if(a$domain=='TPH')'Adjusted TPH decrease\n(percentage points)' else bquote(atop('Adjusted change in log2(CPM + 1)',italic(.(gene[[id]]))))
  ggplot(d,aes(adjusted_x,adjusted_y))+geom_hline(yintercept=0,colour='#D2D8DD',linewidth=.3)+geom_vline(xintercept=0,colour='#D2D8DD',linewidth=.3)+
    geom_abline(intercept=0,slope=a$effect,linewidth=.6,colour='#233447')+
    geom_point(aes(colour=condition,shape=plant),size=2.4,stroke=.45,show.legend=TRUE)+
    geom_text(data=d[pot_id%in%diag[test_id==id&flag_leverage==TRUE,pot_id]],aes(label=pot_id),hjust=1.08,vjust=-.8,size=2.4,colour='#384B5B')+
    annotate('text',x=-Inf,y=Inf,label=lab,hjust=-.05,vjust=1.35,size=3,colour='#25384A')+
    scale_colour_manual(values=pal,breaks=conditions,labels=c('None',conditions[-1]),drop=FALSE,name='Addition')+
    scale_shape_manual(values=c(Unplanted=16,Planted=17),limits=c('Unplanted','Planted'),drop=FALSE,name='Planting')+
    scale_x_continuous(expand=expansion(mult=c(.09,.08)))+scale_y_continuous(expand=expansion(mult=c(.08,.23)))+
    guides(colour=guide_legend(order=1,nrow=2,byrow=TRUE,override.aes=list(shape=16,size=2.7)),shape=guide_legend(order=2,nrow=1,override.aes=list(colour='#233447',size=2.7)))+
    labs(x=xlab,y=ylab,tag=tag,title=if(with_title)paste0(id,': ',short[[id]]) else NULL)+theme(plot.title=element_text(size=9))
}
A<-forest(sprintf('CF%02d',1:4),c('italic(alkB)','italic(benB)','italic(catA)','"PWY-5415"'),'TPH decrease (percentage points)\nper unit change in log2(CPM + 1)','A')
B<-forest(sprintf('CF%02d',5:8),c('"3HB / "*italic(bdhA)','"Benzoate / "*italic(benA)','"Benzoate / "*italic(benB)','"4HBA / "*italic(pobA)'),'Change in log2(CPM + 1)\nper unit log2 acid change','B')
fig<-(A+B)/(scatter('CF01','C')+scatter('CF05','D'))/(scatter('CF07','E')+scatter('CF08','F'))+plot_layout(heights=c(.90,1,1),guides='collect')&theme(legend.position='bottom')
ggsave(file.path(out,'figures/FigureS7.pdf'),fig,width=220,height=244,units='mm',device=cairo_pdf,bg='white')
ggsave(file.path(out,'figures/FigureS7.png'),fig,width=220,height=244,units='mm',dpi=600,bg='white',limitsize=FALSE)
ggsave(file.path(out,'qa/FigureS7_preview.png'),fig,width=220,height=244,units='mm',dpi=230,bg='white',limitsize=FALSE)
cat("Figure S7 rebuilt from CF01-CF08 effects and CF01, CF05, CF07, CF08 adjusted scatters.\n")
