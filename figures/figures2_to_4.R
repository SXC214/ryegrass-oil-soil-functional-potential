# Rebuild Figures 2 to 4 from Table S3 and the sample-level data.
options(stringsAsFactors=FALSE,scipen=999)
if(.Platform$OS.type=="windows") invisible(Sys.setlocale('LC_CTYPE','.UTF-8'))
suppressPackageStartupMessages({library(ggplot2);library(dplyr);library(tidyr);library(patchwork)})
ROOT <- dirname(dirname(normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]),winslash='/')))
OUT <- file.path(ROOT,'generated')
for(n in c('figures','qa','data')) dir.create(file.path(OUT,n),recursive=TRUE,showWarnings=FALSE)
results <- as.data.frame(readxl::read_excel(file.path(ROOT,'tables/TableS3_all71_functional_results.xlsx'),
    sheet='All71_results',na=c("","NA")))
stopifnot(nrow(results)==7242L)
results <- results %>% mutate(stable_significant=as.logical(robust_significant),
  main_significant=as.logical(main_FDR_significant),class=contrast_class,
  high=high_level,low=low_level,day=as.numeric(day),planting=as.numeric(planting),
  status=ifelse(stable_significant,'All checks',ifelse(main_significant,'Main FDR only','No main FDR support')))
rtsv <- function(p) read.delim(p,check.names=FALSE,quote='"',encoding='UTF-8')
write_tsv <- function(d,p) write.table(d,p,sep='\t',row.names=FALSE,quote=TRUE,na='NA',fileEncoding='UTF-8')
read_ko_samples <- function(project_root,features) {
  input <- file.path(project_root,'metadata')
  k <- rtsv(file.path(input,'KO_candidate_CPM_matrix.tsv'))
  names(k)[1] <- 'feature'
  m <- rtsv(file.path(input,'samples.tsv'))
  stopifnot(all(features %in% k$feature),identical(names(k)[-1],m$sample_id),!anyDuplicated(m$sample_id))
  k %>% filter(feature %in% features) %>% pivot_longer(-feature,names_to='sample_id',values_to='CPM') %>%
    left_join(m,by='sample_id')
}
conditions <- c('none','HB150','HB350','HB550','PHB500','PHB1500')
condition_labels <- c(none='None',HB150='HB150',HB350='HB350',HB550='HB550',PHB500='PHB500',PHB1500='PHB1500')
status_cols <- c('All checks'='#087E8B','Main FDR only'='#BA7017','No main FDR support'='#7C858D')
plant_cols <- c(Unplanted='#AAB4BE',Planted='#287D8E')
phase_cols <- c('Day 60'='#4477AA','Day 150'='#CC6677')
theme_set(theme_minimal(base_size=9,base_family='sans')+
  theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='#E5E7EB',linewidth=.3),
    plot.title=element_text(face='bold',size=10,hjust=0),strip.text=element_text(face='bold',size=9),
    axis.text=element_text(size=8,colour='#263342'),axis.title=element_text(size=9),
    legend.position='bottom',legend.text=element_text(size=8),legend.title=element_text(size=8),
    plot.background=element_rect(fill='white',colour=NA),panel.background=element_rect(fill='white',colour=NA),
    plot.margin=margin(6,6,6,6)))
build_figure2 <- function(project_root,out_dir) {
  features <- c(K05549='benA/xylX',K03464='catC',K01055='pcaD',K00481='pobA',
    K00448='pcaG',K00019='bdhA',K01028='scoA',K00496='alkB')
  raw <- read_ko_samples(project_root,names(features)) %>%
    filter(condition %in% c('none','HB150','PHB500')) %>%
    mutate(value=log2(CPM+1),plant=factor(ifelse(planting==1,'Planted','Unplanted'),levels=c('Unplanted','Planted')),
      condition=factor(condition,levels=c('none','HB150','PHB500')),
      day=factor(day,levels=c(60,150),labels=c('Day 60','Day 150')),
      node=factor(feature,levels=rev(names(features))))
  means <- raw %>% group_by(feature,node,condition,day,plant) %>%
    summarise(n=n(),mean=mean(value),sd=sd(value),.groups='drop')
  frozen <- subset(results, contrast_class=='P')
  tests <- frozen %>% filter(feature %in% names(features),condition %in% c('none','HB150','PHB500')) %>%
    mutate(node=factor(feature,levels=rev(names(features))),condition=factor(condition,levels=c('none','HB150','PHB500')),
      day=factor(day,levels=c(60,150),labels=c('Day 60','Day 150')),
      support=ifelse(stable_significant,'All checks',ifelse(main_significant,'Main FDR only','No main FDR support')))
  test_checks <- means %>% select(feature,condition,day,plant,mean) %>%
    pivot_wider(names_from=plant,values_from=mean) %>% mutate(display_difference=Planted-Unplanted) %>%
    left_join(tests %>% select(feature,condition,day,effect),by=c('feature','condition','day'))
  stopifnot(nrow(raw)==288,nrow(means)==96,nrow(tests)==48,all(means$n==3),
    max(abs(test_checks$display_difference-test_checks$effect))<1e-7)
  write_tsv(raw,file.path(out_dir,'data/Figure2_samples.tsv'))
  write_tsv(means,file.path(out_dir,'data/Figure2_means_SD.tsv'))
  write_tsv(tests,file.path(out_dir,'data/Figure2_frozen_P_tests.tsv'))
  write_tsv(test_checks,file.path(out_dir,'qa/Figure2_display_vs_frozen_effect.tsv'))
  xmax <- ceiling(max(means$mean+means$sd))
  p <- ggplot(means,aes(mean,node,fill=plant)) +
    geom_col(position=position_dodge(width=.8),width=.7,orientation='y') +
    geom_errorbar(aes(xmin=pmax(0,mean-sd),xmax=mean+sd),orientation='y',
      position=position_dodge(width=.8),width=.13,linewidth=.35,colour='#364152') +
    geom_point(data=tests[tests$main_significant,],aes(x=xmax+.6,y=node,shape=support),
      inherit.aes=FALSE,size=1.9,colour='#162936',stroke=.55) +
    scale_fill_manual(values=plant_cols,name=NULL) +
    scale_shape_manual(values=c('All checks'=16,'Main FDR only'=1),breaks=c('All checks','Main FDR only'),name='Planting contrast') +
    scale_y_discrete(labels=features,expand=expansion(add=.65)) +
    scale_x_continuous(limits=c(0,xmax+1.1),breaks=seq(0,xmax,3),expand=expansion(mult=0)) +
    facet_grid(day~condition,labeller=labeller(condition=condition_labels)) +
    labs(x=expression('Mean predicted abundance  [log'[2]*'(CPM + 1)]'),y=NULL) +
    guides(fill=guide_legend(order=1),shape=guide_legend(order=2)) +
    theme(panel.grid.major.y=element_blank(),panel.spacing=unit(4,'mm'),axis.text.y=element_text(size=8.3),
      legend.position='bottom',legend.box='vertical',legend.margin=margin(0,0,0,0),
      legend.text=element_text(size=8),strip.background=element_rect(fill='#F1F4F6',colour=NA))
  list(plot=p,width=7.2,height=7.3,
    checks=list(sample_rows=nrow(raw),cell_rows=nrow(means),frozen_contrasts=nrow(tests),max_effect_error=max(abs(test_checks$display_difference-test_checks$effect))))
}

build_figure3 <- function(project_root,out_dir) {
  d <- subset(results,contrast_class=='M' & (stable_significant |
    (feature=='K03381' & condition=='HB150') | (feature %in% c('K00496','K00446') & condition=='PHB500')))
  labels <- c(K05550='benB/xylY',K01856='catB',K03464='catC',K01055='pcaD',
    'CATECHOL-ORTHO-CLEAVAGE-PWY'='Catechol ortho / beta-ketoadipate',
    'PWY-5417'='Catechol ortho III (PWY-5417)',K03381='catA',K01637='aceA',
    K01821='praC/xylH','PWY-5415'='Catechol meta I (PWY-5415)',K00496='alkB',K00446='dmpB/xylE')
  d$node <- factor(d$feature,levels=rev(names(labels)))
  d$condition <- factor(d$condition,levels=c('HB150','HB350','PHB500'),
    labels=c('A  HB150 vs no amendment','B  HB350 vs no amendment','C  PHB500 vs no amendment'))
  stopifnot(nrow(d)==12,sum(d$stable_significant)==9,!anyNA(d$node))
  write_tsv(d,file.path(out_dir,'data/Figure3_frozen_M.tsv'))
  panels <- lapply(seq_along(levels(d$condition)),function(i) {
    group <- levels(d$condition)[i]
    z <- d[d$condition==group,]
    z$node <- droplevels(z$node)
    ggplot(z,aes(effect,node,colour=status)) +
    geom_vline(xintercept=0,colour='#7C858D',linetype='dashed',linewidth=.45) +
    geom_errorbar(aes(xmin=CI_low,xmax=CI_high),orientation='y',width=.18,linewidth=.65) +
    geom_point(size=2.4) +
    scale_colour_manual(values=status_cols,breaks=c('All checks','No main FDR support'),name=NULL) +
    scale_y_discrete(labels=labels,expand=expansion(add=.65)) +
    scale_x_continuous(limits=c(-3.2,3.2),breaks=-3:3) +
    labs(title=group,x=if(i==3)expression('Difference in planting-by-time effect  [log'[2]*'(CPM + 1)]') else NULL,y=NULL) +
    guides(colour=if(i==3)guide_legend() else 'none') +
    theme(panel.grid.major.y=element_blank(),axis.text.y=element_text(size=8.5),
      axis.text.x=if(i==3)element_text() else element_blank(),
      plot.margin=margin(6,5,4,5))
  })
  p <- wrap_plots(panels,ncol=1,heights=c(7.8,2.8,3.8),guides='collect') & theme(legend.position='bottom')
  list(plot=p,width=7.2,height=6.4,
    checks=list(rows=nrow(d),robust=sum(d$stable_significant),contextual=sum(!d$main_significant)))
}
# Figure 4: presentation-only dose profiles using frozen sample CPM and 71-contrast results.
# Read-only analytical inputs; no model, P value, q value or interval is recomputed.
build_figure4 <- function(project_root, out_dir) {
  suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
  project_root <- normalizePath(project_root, winslash='/', mustWork=TRUE)
  out_dir <- normalizePath(out_dir, winslash='/', mustWork=TRUE)
  data_dir <- file.path(out_dir, 'data')
  dir.create(data_dir, recursive=TRUE, showWarnings=FALSE)
  frozen <- file.path(project_root, 'metadata')
  read_tsv <- function(path) read.delim(path, check.names=FALSE, quote='"', encoding='UTF-8')
  write_tsv <- function(x, name) write.table(x, file.path(data_dir, name), sep='\t', quote=TRUE,
                                           row.names=FALSE, na='NA', fileEncoding='UTF-8')
  cpm <- read_tsv(file.path(frozen, 'KO_candidate_CPM_matrix.tsv'))
  metadata <- read_tsv(file.path(frozen, 'samples.tsv'))
  result <- results
  spec <- data.frame(panel=LETTERS[1:5],
                     feature=c('K05550','K05784','K14727','K01028','K00496'),
                     gene=c('benB/xylY','benC/xylZ','pcaL','scoA','alkB'),
                     material=c('HB','HB','PHB','PHB','PHB'), stringsAsFactors=FALSE)
  stopifnot(nrow(metadata)==72L, length(unique(metadata$pot_id))==36L,
            all(spec$feature %in% cpm$feature), !anyDuplicated(cpm$feature),
            setequal(names(cpm)[-1], metadata$sample_id))
  phase_cols <- c('Day 60'='#4477AA', 'Day 150'='#CC6677')
  stopifnot(!anyDuplicated(phase_cols))
  write_tsv(data.frame(category=names(phase_cols), hex=unname(phase_cols),
                       meaning='sampling day', scope='Figure4', reuse_policy='forbid'),
            'Figure4_day_colors.tsv')
  pts <- cpm %>% filter(feature %in% spec$feature) %>%
    pivot_longer(-feature, names_to='sample_id', values_to='CPM') %>%
    left_join(metadata, by='sample_id') %>% left_join(spec, by='feature') %>%
    filter((material=='HB' & condition %in% c('HB150','HB350','HB550')) |
             (material=='PHB' & condition %in% c('PHB500','PHB1500'))) %>%
    mutate(log2_CPM1=log2(CPM+1),
           phase=factor(paste('Day',day), levels=names(phase_cols)),
           plant_label=factor(ifelse(planting==1,'Planted','Unplanted'),
                              levels=c('Unplanted','Planted')),
           dose_value=as.numeric(gsub('[^0-9]','',condition)))
  # Describe each independently replicated cell on the exact model response scale.
  means <- pts %>% group_by(panel,feature,gene,material,plant_label,planting,day,phase,condition,dose_value) %>%
    summarise(mean_log2_CPM1=mean(log2_CPM1), mean_CPM=mean(CPM), n=n(), .groups='drop')
  stopifnot(nrow(pts)==144L, nrow(means)==48L, all(means$n==3L),
            all(is.finite(pts$log2_CPM1)), all(pts$CPM>=0))
  # The existing 71-contrast family is retained; these are display selections only.
  requested <- data.frame(
    panel=c('A','A','B','B','C','D','E','E'),
    feature=c('K05550','K05550','K05784','K05784','K14727','K01028','K00496','K00496'),
    contrast_id=c('D_D60_P1_HB350_vs_HB150','PDT_HB550_vs_HB150',
                  'D_D60_P1_HB350_vs_HB150','DT_P1_HB350_vs_HB150',
                  'PDT_PHB1500_vs_PHB500','PDT_PHB1500_vs_PHB500',
                  'PD_D150_PHB1500_vs_PHB500','D_D150_P1_PHB1500_vs_PHB500'))
  annotations <- requested %>% left_join(result, by=c('feature','contrast_id'))
  stopifnot(nrow(annotations)==8L, !anyNA(annotations$q),
            all(annotations$stable_significant[annotations$contrast_id!='D_D150_P1_PHB1500_vs_PHB500']),
            !annotations$main_significant[annotations$contrast_id=='D_D150_P1_PHB1500_vs_PHB500'])
  # Verify that the displayed descriptive means reproduce the frozen contrast estimates.
  # This is arithmetic reconciliation, not fitting or recalculating statistical tests.
  cm <- function(feature, day, planting, condition) {
    z <- means$mean_log2_CPM1[means$feature==feature & means$day==day &
                             means$planting==planting & means$condition==condition]
    stopifnot(length(z)==1L)
    z
  }
  profile_contrast <- function(r) {
    d <- function(day,planting) cm(r$feature,day,planting,r$high)-cm(r$feature,day,planting,r$low)
    switch(r$class,
           D=d(r$day,r$planting),
           DT=d(150,r$planting)-d(60,r$planting),
           PD=d(r$day,1)-d(r$day,0),
           PDT=(d(150,1)-d(60,1))-(d(150,0)-d(60,0)))
  }
  annotations$display_means_contrast <- vapply(seq_len(nrow(annotations)),
                                               function(i) profile_contrast(annotations[i,]),numeric(1))
  annotations$reconciliation_error <- annotations$display_means_contrast-annotations$effect
  stopifnot(max(abs(annotations$reconciliation_error))<1e-8)
  fq <- function(x) formatC(x, format='g', digits=3)
  getq <- function(feat,id) fq(annotations$q[annotations$feature==feat & annotations$contrast_id==id])
  labels <- c(
    paste0('Day 60, planted: 350-150, q = ',getq('K05550','D_D60_P1_HB350_vs_HB150'),
           '; planting x dose x time (550-150), q = ',getq('K05550','PDT_HB550_vs_HB150')),
    paste0('Planted: day 60, 350-150, q = ',getq('K05784','D_D60_P1_HB350_vs_HB150'),
           '; dose x time (350-150), q = ',getq('K05784','DT_P1_HB350_vs_HB150')),
    paste0('Planting x dose x time (1500-500): q = ',getq('K14727','PDT_PHB1500_vs_PHB500')),
    paste0('Planting x dose x time (1500-500): q = ',getq('K01028','PDT_PHB1500_vs_PHB500')),
    paste0('Day 150, 1500-500: planting x dose q = ',getq('K00496','PD_D150_PHB1500_vs_PHB500'),
           '; planted direct dose q = ',getq('K00496','D_D150_P1_PHB1500_vs_PHB500')))
  labels <- gsub(' x ',' \u00d7 ',labels,fixed=TRUE)
  labels <- gsub('-','\u2212',labels,fixed=TRUE)
  names(labels) <- spec$panel
  base_theme <- theme_minimal(base_size=9, base_family='sans') +
    theme(panel.grid.minor=element_blank(), panel.grid.major.x=element_blank(),
          panel.grid.major.y=element_line(color='#E5E7EB',linewidth=.3),
          plot.title=element_text(size=10,face='bold',margin=margin(b=4)),
          plot.caption=element_text(size=7.3,hjust=0,color='#404953',margin=margin(t=4)),
          axis.text=element_text(size=8,color='#26323E'), axis.title=element_text(size=8.5),
          strip.text=element_text(size=8.5,face='bold',color='#26323E'),
          strip.background=element_rect(fill='#F0F3F5',color=NA),
          panel.spacing.x=grid::unit(15,'pt'), legend.position='bottom',
          legend.title=element_blank(), legend.text=element_text(size=8.5),
          plot.margin=margin(4,7,4,7), plot.background=element_rect(fill='white',color=NA))
  plots <- lapply(seq_len(nrow(spec)),function(i) {
    s <- spec[i,]
    d <- pts[pts$feature==s$feature,]
    m <- means[means$feature==s$feature,]
    ds <- sort(unique(d$dose_value))
    d$x <- match(d$dose_value,ds)
    m$x <- match(m$dose_value,ds)
    # Fixed visual offsets keep all three pots visible; no sample is displaced on y.
    d$x_dot <- d$x + (as.numeric(d$replicate)-2)*.045 + ifelse(d$day==60,-.025,.025)
    ggplot(m,aes(x,mean_log2_CPM1,color=phase,group=phase)) +
      geom_line(linewidth=.62) +
      geom_point(data=d,aes(x=x_dot,y=log2_CPM1,shape=phase),size=1.35,
                 stroke=.45,alpha=.70,show.legend=FALSE) +
      geom_point(aes(shape=phase),size=2.35,stroke=.55) +
      facet_grid(~plant_label) +
      scale_x_continuous(breaks=seq_along(ds),labels=ds,
                         limits=c(.72,length(ds)+.28),expand=expansion(mult=0)) +
      scale_y_continuous(breaks=scales::breaks_pretty(3),expand=expansion(mult=c(.15,.18))) +
      scale_color_manual(values=phase_cols,limits=names(phase_cols),drop=FALSE) +
      scale_shape_manual(values=c('Day 60'=16,'Day 150'=17),limits=names(phase_cols),drop=FALSE) +
      labs(title=paste0(s$panel,'  ',s$gene,'  |  ',s$feature,'  |  ',s$material),
           x=paste0(s$material,' dose (mg/pot)'), y='log2(CPM + 1)',caption=labels[[s$panel]]) +
      base_theme
  })
  plot <- wrap_plots(c(plots,list(guide_area())),ncol=1,
                     heights=c(rep(1,5),.18),guides='collect') &
    theme(legend.position='bottom',legend.margin=margin(1,0,1,0))
  write_tsv(pts,'Figure4_sample_points.tsv')
  write_tsv(means,'Figure4_cell_means.tsv')
  write_tsv(annotations,'Figure4_frozen_annotations.tsv')
  write_tsv(spec,'Figure4_display_selection.tsv')
  checks <- data.frame(check=c('sample_points','group_means','three_pots_per_cell',
                               'frozen_q_annotations','profile_contrast_reconciliation',
                               'no_model_refit','all_day_colours_unique'),
                       passed=c(nrow(pts)==144L,nrow(means)==48L,all(means$n==3L),
                                nrow(annotations)==8L,max(abs(annotations$reconciliation_error))<1e-8,
                                TRUE,!anyDuplicated(phase_cols)),
                       detail=c('144 observed sample-KO values','48 cell summaries',
                                '3 independent pots per dose x planting x day cell',
                                '8 contrasts from Table S3 with the original BH adjustment',
                                paste('Max mean-contrast error',format(max(abs(annotations$reconciliation_error)),scientific=TRUE)),
                                'Only log2 transformation and descriptive arithmetic means',
                                'Day 60 #4477AA; Day 150 #CC6677'))
  write_tsv(checks,'Figure4_checks.tsv')
  list(plot=plot,width=7.2,height=9.2,checks=checks)
}

for (i in 2:4) {
  obj <- get(paste0('build_figure',i))(ROOT,OUT)
  ggsave(file.path(OUT,'qa',paste0('Figure',i,'_preview.png')),obj$plot,width=obj$width,height=obj$height,dpi=150,device=ragg::agg_png,bg='white')
  for (ext in c('.png','.pdf')){
    dev <- if(ext=='.png') ragg::agg_png else grDevices::cairo_pdf
    ggsave(file.path(OUT,'figures',paste0('Figure',i,ext)),obj$plot,width=obj$width,
            height=obj$height,dpi=600,device=dev,bg='white')
  }
  message("Figure ",i," written")
}

