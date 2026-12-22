# Figures S1 and S3. Run supplement_data.R once from the repository root.
options(stringsAsFactors=FALSE,scipen=999)
if(.Platform$OS.type=="windows") invisible(Sys.setlocale("LC_CTYPE",".UTF-8"))
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})
O <- "generated"
stopifnot(file.exists(file.path(O,"supplement","FigureS3.tsv")))
for(n in c("figures","qa/previews")) dir.create(file.path(O,n),recursive=TRUE,showWarnings=FALSE)
get_data <- function(num) {
  d <- read.delim(file.path(O,"supplement",paste0("FigureS",num,".tsv")),fileEncoding="UTF-8")
  d$stable_significant <- as.logical(d$robust_significant)
  d$main_significant <- as.logical(d$main_FDR_significant)
  d$class <- d$contrast_class
  d$status <- factor(d$status,levels=c('All checks','Main FDR only','No main FDR support'))
  d[order(d$sheet_row),]
}
Pall <- get_data(1)
X <- get_data(3)
stopifnot(nrow(Pall)==240,nrow(X)==101,all(Pall$class=="P"),all(!is.na(X$status)))
node_labels <- c(K05549='benA/xylX  K05549',K05550='benB/xylY  K05550',K05784='benC/xylZ  K05784',K03381='catA  K03381',K01856='catB  K01856',K03464='catC  K03464',K01055='pcaD  K01055',K00481='pobA  K00481',K00448='pcaG  K00448',K01692='paaF/echA  K01692',K00019='bdhA  K00019',K01028='scoA  K01028',K01029='scoB  K01029',K00496='alkB  K00496',K00164='sucA  K00164',K01825='fadB  K01825',K14727='pcaL  K14727',K01637='aceA  K01637',K01821='praC/xylH  K01821',K00446='dmpB/xylE  K00446',K00055='Aryl-alcohol DH  K00055',K00249='acd  K00249',K02554='mhpD  K02554',K03379='chnB  K03379',`CATECHOL-ORTHO-CLEAVAGE-PWY`='Catechol ortho / beta-ketoadipate',`PWY-5417`='Catechol ortho III (PWY-5417)',`PROTOCATECHUATE-ORTHO-CLEAVAGE-PWY`='Protocatechuate ortho',`PWY-5415`='Catechol meta I (PWY-5415)',`PWY-5178`='Toluene IV (PWY-5178)')
lookup <- function(x) unname(node_labels[x])
status_cols <- c('All checks'='#087E8B','Main FDR only'='#BA7017','No main FDR support'='#7C858D')
theme_set(theme_minimal(base_size=10,base_family='sans')+theme(panel.grid.minor=element_blank(),plot.title=element_text(face='bold',size=12),strip.text=element_text(face='bold',size=10),legend.position='bottom',axis.title=element_text(size=10),plot.margin=margin(8,10,8,8)))
savefig <- function(p,id,w,h){ggsave(file.path(O,'figures',paste0(id,'.pdf')),p,width=w,height=h,device=cairo_pdf,bg='white');ggsave(file.path(O,'figures',paste0(id,'.png')),p,width=w,height=h,dpi=600,device=ragg::agg_png,bg='white');ggsave(file.path(O,'qa/previews',paste0(id,'.png')),p,width=w,height=h,dpi=125,device=ragg::agg_png,bg='white')}
beta_scale <- function(lim) scale_fill_gradient2(low='#2166AC',mid='#F8F8F5',high='#B2182B',midpoint=0,limits=c(-lim,lim),name='Effect on log2(CPM + 1)')
heat <- function(d,features,xcol,title,lim,xlevels=NULL){d$row<-factor(lookup(d$feature),levels=rev(lookup(features)));d$xx<-if(is.null(xlevels))factor(d[[xcol]]) else factor(d[[xcol]],levels=xlevels);ggplot(d,aes(xx,row,fill=effect))+geom_tile(color='white',linewidth=.45)+geom_point(data=d[d$main_significant,],aes(shape=status),size=2.1,stroke=.6,color='#151515')+scale_shape_manual(values=c('All checks'=16,'Main FDR only'=1),drop=FALSE,name='Support')+beta_scale(lim)+labs(x=NULL,y=NULL,title=title)+theme(panel.grid=element_blank(),axis.text=element_text(color='#222222'),legend.key.width=unit(.65,'cm'))}
forest <- function(d,title,lab){d$row<-factor(lab,levels=rev(lab));present<-levels(droplevels(d$status));ggplot(d,aes(effect,row,color=status))+geom_vline(xintercept=0,color='#B8BDC3',linetype=2,linewidth=.4)+geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.16,linewidth=.65)+geom_point(aes(shape=status),size=2.7)+scale_color_manual(values=status_cols,breaks=present,name='Support')+scale_shape_manual(values=c('All checks'=16,'Main FDR only'=1,'No main FDR support'=16),breaks=present,name='Support')+labs(title=title,x='Effect on log2(CPM + 1)',y=NULL)+theme(panel.grid.major.y=element_blank())}
# Figure S1
f2ids <- names(node_labels)[1:17]
f2ids <- c(f2ids,'CATECHOL-ORTHO-CLEAVAGE-PWY','PWY-5417','PROTOCATECHUATE-ORTHO-CLEAVAGE-PWY')
f2<-Pall
f2$condition<-factor(f2$condition,levels=c('none','HB150','HB350','HB550','PHB500','PHB1500'));f2$day_label<-paste0('D',f2$day)
p2<-heat(f2,f2ids,'day_label','',ceiling(max(abs(f2$effect))),c('D60','D150'))+facet_grid(~condition,labeller=as_labeller(c(none='None',HB150='HB150',HB350='HB350',HB550='HB550',PHB500='PHB500',PHB1500='PHB1500')))+theme(panel.spacing.x=unit(.12,'cm'),axis.text.x=element_text(size=9),axis.text.y=element_text(size=9.5))
savefig(p2,'FigureS1',11.4,8.4)
# Figure 4: different dose estimands are kept in separate panels.
hbids<-c('K05549','K05550','K05784','K03381','K01856','K03464','K01055','CATECHOL-ORTHO-CLEAVAGE-PWY','PWY-5417','PWY-5178')
pairs<-c('HB350_vs_HB150','HB550_vs_HB150','HB550_vs_HB350')
f4a<-X[X$feature%in%hbids & X$contrast_id%in%paste0('D_D60_P1_',pairs),];f4a$display_x<-gsub('_vs_',' - ',sub('D_D60_P1_','',f4a$contrast_id));f4a$panel<-'A'
f4b<-X[X$feature%in%hbids & X$contrast_id%in%c(paste0('DT_P1_',pairs),paste0('PDT_',pairs)),];f4b$display_x<-paste0(ifelse(f4b$class=='DT','DT P1\n','PDT\n'),gsub('_vs_','\n- ',sub('^(DT_P1_|PDT_)','',f4b$contrast_id)));f4b$panel<-'B'
f4c<-X[X$contrast_id=='PDT_PHB1500_vs_PHB500' & X$stable_significant,];f4c<-f4c[order(match(f4c$feature,c('K00055','K00249','K01028','K01029','K01692','K02554','K03379','K14727'))),];f4c$display_x<-lookup(f4c$feature);f4c$panel<-'C';stopifnot(nrow(f4c)==8)
f4d<-X[X$feature=='K00496' & X$contrast_id%in%c('D_D60_P1_PHB1500_vs_PHB500','D_D150_P1_PHB1500_vs_PHB500','PD_D150_PHB1500_vs_PHB500'),];f4d<-f4d[match(c('D_D60_P1_PHB1500_vs_PHB500','D_D150_P1_PHB1500_vs_PHB500','PD_D150_PHB1500_vs_PHB500'),f4d$contrast_id),];f4d$display_x<-c('D: planted, day 60','D: planted, day 150','PD: day 150');f4d$panel<-'D'
lim4<-ceiling(max(abs(c(f4a$effect,f4b$effect))))
pa<-heat(f4a,hbids,'display_x','A  HB dose difference | planted, day 60',lim4,gsub('_vs_',' - ',pairs))+theme(axis.text.x=element_text(angle=30,hjust=1,size=9))
pb<-heat(f4b,hbids,'display_x','B  HB dose interactions | time and planting',lim4,unique(f4b$display_x))+theme(axis.text.x=element_text(size=8))
pc<-forest(f4c,'C  PHB1500 - PHB500 | PDT',f4c$display_x)
pd<-forest(f4d,'D  PHB1500 - PHB500 | alkB',f4d$display_x)
pc<-pc+theme(legend.position='none');pd<-pd+theme(legend.position='none')
savefig((pa|pb)/(pc|pd)+plot_layout(heights=c(1.3,1),guides='collect'),'FigureS3',14,11.5)
