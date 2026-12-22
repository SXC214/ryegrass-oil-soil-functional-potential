# Table S6. Portable entry point for the archived association analysis.
options(stringsAsFactors=FALSE, encoding="UTF-8")
suppressPackageStartupMessages({library(data.table);library(sandwich);library(lmtest)})
out <- "generated/S6"
for(d in c("data","models","qa"))dir.create(file.path(out,d),recursive=TRUE,showWarnings=FALSE)
wt <- function(x,name,folder="data") fwrite(x,file.path(out,folder,paste0(name,".tsv")),sep="\t",na="NA")
md <- fread("data/metadata.tsv")
reg <- fread("data/tests.tsv")
fv <- fread("data/function.tsv")
chem <- fread("data/chemistry.tsv")
tph <- chem[indicator=="TPH"]
acid <- chem[indicator!="TPH"]
acid[,concentration_mg_kg:=value]
stopifnot(nrow(reg)==8, nrow(fv)==504, nrow(acid)==108, !anyDuplicated(fv[,.(feature,sample_id)]))
checks <- list()
ck <- function(label, passed, detail='') {
  checks[[length(checks)+1L]] <<- data.table(check=label,passed=isTRUE(passed),detail=detail)
  if(!isTRUE(passed)) {wt(rbindlist(checks),'numeric_checks','qa');stop(label,': ',detail)}
}
conditions <- c('none','HB150','HB350','HB550','PHB500','PHB1500')
ck('72 observations 36 paired pots',nrow(md)==72&&uniqueN(md$pot_id)==36&&!anyDuplicated(md$sample_id)&&all(md[,.N,by=.(pot_id,day)]$N==1)&&all(md[,.N,by=cell_id]$N==3))
pair <- merge(md[day==60,.(pot_id,sample_60=sample_id,planting,condition,treatment,replicate)],md[day==150,.(pot_id,sample_150=sample_id,planting150=planting,condition150=condition,treatment150=treatment)],by='pot_id')
ck('paired treatment identities',nrow(pair)==36&&all(pair$planting==pair$planting150)&&all(pair$condition==pair$condition150)&&all(pair$treatment==pair$treatment150))
pair[,c('planting150','condition150','treatment150'):=NULL]
setorder(pair,pot_id)
ck('TPH complete unique and percent',nrow(tph)==72&&!anyDuplicated(tph[,.(pot_id,day)])&&all(tph$unit=='%')&&all(is.finite(tph$value))&&all(tph$value>=0))
tpw <- dcast(tph,pot_id~day,value.var='value');setnames(tpw,c('60','150'),c('TPH60','TPH150'))
pair <- merge(pair,tpw,by='pot_id');pair[,`:=`(TPH_loss_pp=TPH60-TPH150,TPH_loss_relative_percent=(TPH60-TPH150)/TPH60*100)]
center<-function(x)x-mean(x)
build_data<-function(test,variant='main') {
  ff<-fv[feature==test$feature]; val<-if(variant=='S3')'CPM_common' else 'CPM';off<-switch(variant,S1=.1,S2=10,1)
  vv<-dcast(ff,pot_id~day,value.var=val);setnames(vv,c('60','150'),c('CPM60','CPM150'))
  dd<-merge(copy(pair),vv,by='pot_id');dd[,`:=`(F60=log2(CPM60+off),F150=log2(CPM150+off))];dd[,delta_F:=F150-F60]
  if(test$domain=='acid') {
    aa<-acid[indicator==test$chemical];ap<-dcast(aa,pot_id~day,value.var='concentration_mg_kg');setnames(ap,c('60','150'),c('A60','A150'))
    dd<-merge(dd[planting==1],ap,by='pot_id');ck(paste('positive acid',test$id,variant),nrow(dd)==18&&all(dd$A60>0)&all(dd$A150>0))
    dd[,`:=`(delta_log_acid=log2(A150/A60),A60_log=log2(A60))]
    dd[,`:=`(delta_log_acid_c=center(delta_log_acid),A60_c=center(A60_log))]
    dd[,condition6:=factor(condition,levels=conditions)]
  }
  dd[,`:=`(treatment12=factor(treatment),TPH60_c=center(TPH60),delta_F_c=center(delta_F),F60_c=center(F60),test_id=test$id,feature=test$feature,feature_type=test$feature_type,chemical=test$chemical,domain=test$domain)]
  dd
}
formula_for<-function(test,variant='main') {
  if(test$domain=='TPH') {
    if(variant=='S4')TPH_loss_pp~treatment12+TPH60_c+delta_F_c+F60_c else TPH_loss_pp~treatment12+TPH60_c+delta_F_c
  } else {
    if(variant=='S4')delta_F~condition6+delta_log_acid_c+A60_c+F60_c else delta_F~condition6+delta_log_acid_c
  }
}
extract_fit<-function(test,variant='main',dd=NULL) {
  if(is.null(dd))dd<-build_data(test,variant)
  f<-formula_for(test,variant);term<-if(test$domain=='TPH')'delta_F_c' else 'delta_log_acid_c'
  warnings<-character()
  z<-tryCatch(withCallingHandlers({
    fit<-stats::lm(f,data=dd,na.action=na.fail,x=TRUE,y=TRUE)
    if(fit$rank!=ncol(fit$x))stop('rank-deficient model')
    V<-if(variant=='S5')stats::vcov(fit) else sandwich::vcovHC(fit,type='HC3')
    ct<-lmtest::coeftest(fit,vcov.=V,df=stats::df.residual(fit))
    ci<-lmtest::coefci(fit,parm=term,vcov.=V,df=stats::df.residual(fit),level=.95)
    row<-data.table(test_id=test$id,domain=test$domain,chemical=test$chemical,feature=test$feature,label=test$label,variant=variant,n=nrow(dd),parameters=fit$rank,residual_df=stats::df.residual(fit),effect=unname(ct[term,1]),SE=unname(ct[term,2]),t=unname(ct[term,3]),P=unname(ct[term,4]),CI_low=unname(ci[1,1]),CI_high=unname(ci[1,2]),formula=paste(deparse(f),collapse=' '),covariance=if(variant=='S5')'OLS' else 'HC3',status='estimated',error=NA_character_)
    list(fit=fit,data=dd,row=row,V=V,term=term)
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)list(fit=NULL,data=dd,row=data.table(test_id=test$id,domain=test$domain,chemical=test$chemical,feature=test$feature,label=test$label,variant=variant,n=nrow(dd),parameters=NA_integer_,residual_df=NA_integer_,effect=NA_real_,SE=NA_real_,t=NA_real_,P=NA_real_,CI_low=NA_real_,CI_high=NA_real_,formula=paste(deparse(f),collapse=' '),covariance=if(variant=='S5')'OLS' else 'HC3',status='nonestimable',error=conditionMessage(e))))
  z$row[,warnings:=paste(unique(warnings),collapse='; ')];z
}
cat('Fitting 8 primary associations after input and normalization checks.\n');flush.console()
mainfits<-setNames(lapply(seq_len(nrow(reg)),function(i)extract_fit(reg[i])),reg$id)
primary<-rbindlist(lapply(mainfits,`[[`,'row'),fill=TRUE);primary[,q:=p.adjust(P,method='BH',n=8)]
ck('8 prespecified primary tests retained',nrow(primary)==8&&identical(primary$test_id,reg$id))
wt(primary,'association_primary_all8');saveRDS(mainfits,file.path(out,'models/primary_models.rds'))
wt(rbindlist(lapply(mainfits,`[[`,'data'),fill=TRUE),'paired_analysis_table')

# Diagnostics and FWL-adjusted scatter values are obtained with package functions.
diagrows<-list();scatter<-list();fwlcheck<-list()
for(id in names(mainfits)) {
  z<-mainfits[[id]];if(is.null(z$fit))next
  fit<-z$fit;dd<-z$data;n<-nrow(dd);p<-fit$rank
  diagrows[[id]]<-data.table(test_id=id,pot_id=dd$pot_id,treatment=dd$treatment,condition=dd$condition,planting=dd$planting,fitted=fitted(fit),residual=residuals(fit),standardized_residual=rstandard(fit),studentized_residual=rstudent(fit),leverage=hatvalues(fit),cook_distance=cooks.distance(fit),threshold_leverage=2*p/n,threshold_cook=4/n)
  diagrows[[id]][,`:=`(flag_leverage=leverage>threshold_leverage,flag_cook=cook_distance>threshold_cook,flag_studentized=abs(studentized_residual)>3)]
  if(dd$domain[1]=='TPH') {
    xx<-resid(lm(delta_F_c~treatment12+TPH60_c,data=dd));yy<-resid(lm(TPH_loss_pp~treatment12+TPH60_c,data=dd))
  } else {
    xx<-resid(lm(delta_log_acid_c~condition6,data=dd));yy<-resid(lm(delta_F~condition6,data=dd))
  }
  pf<-lm(yy~0+xx);beta<-unname(coef(pf)[1])
  ck(paste('FWL plot slope equals full model',id),abs(beta-z$row$effect)<1e-10)
  fwlcheck[[id]]<-data.table(test_id=id,full_slope=z$row$effect,plot_slope=beta,difference=beta-z$row$effect)
  scatter[[id]]<-data.table(test_id=id,pot_id=dd$pot_id,treatment=dd$treatment,condition=dd$condition,planting=dd$planting,adjusted_x=xx,adjusted_y=yy)
}
diagnostics<-rbindlist(diagrows);wt(diagnostics,'diagnostic_points');wt(rbindlist(scatter),'adjusted_scatter_all8');wt(rbindlist(fwlcheck),'partial_plot_slope_check','qa')
diagnostic_summary<-diagnostics[,.(n=.N,n_high_leverage=sum(flag_leverage),n_Cook_flag=sum(flag_cook),n_studentized_flag=sum(flag_studentized),max_leverage=max(leverage),max_Cook=max(cook_distance),max_abs_studentized=max(abs(studentized_residual)),flagged_pots=paste(pot_id[flag_leverage|flag_cook|flag_studentized],collapse='; ')),by=test_id]
wt(diagnostic_summary,'diagnostic_summary')

cat('Primary models and diagnostics saved. Running fixed sensitivities.\n');flush.console()
sensitivityfits<-list();sr<-list()
for(v in paste0('S',1:5)) {
  fits<-setNames(lapply(seq_len(nrow(reg)),function(i)extract_fit(reg[i],v)),reg$id)
  tab<-rbindlist(lapply(fits,`[[`,'row'),fill=TRUE);tab[,q:=p.adjust(P,method='BH',n=8)]
  sr[[v]]<-tab;sensitivityfits[[v]]<-fits
}
sens<-rbindlist(sr);wt(sens,'association_sensitivity_all8');saveRDS(sensitivityfits,file.path(out,'models/sensitivity_models.rds'))
# Leave-one-pot-out checks estimate only slopes: no new P-value search.
loo<-list()
for(i in seq_len(nrow(reg))) {
  test<-reg[i];z<-mainfits[[test$id]];dd<-z$data;term<-if(test$domain=='TPH')'delta_F_c' else 'delta_log_acid_c'
  for(pot in dd$pot_id) {
    subset<-dd[pot_id!=pot]
    row<-tryCatch({fit<-lm(formula_for(test),data=subset,na.action=na.fail,x=TRUE);if(fit$rank!=ncol(fit$x))stop('rank deficient');data.table(test_id=test$id,removed_pot=pot,n=nrow(subset),slope=unname(coef(fit)[term]),status='estimated',error=NA_character_)},error=function(e)data.table(test_id=test$id,removed_pot=pot,n=nrow(subset),slope=NA_real_,status='nonestimable',error=conditionMessage(e)))
    loo[[length(loo)+1L]]<-row
  }
}
loo<-rbindlist(loo);loo<-merge(loo,primary[,.(test_id,main_effect=effect)],by='test_id');loo[,`:=`(slope_change=slope-main_effect,sign_changed=sign(slope)!=sign(main_effect))]
ck('216 prespecified leave-one-pot-out fits retained',nrow(loo)==216);wt(loo,'leave_one_pot_out')
loosummary<-loo[,.(n_removals=.N,n_estimated=sum(status=='estimated'),min_slope=min(slope,na.rm=TRUE),max_slope=max(slope,na.rm=TRUE),any_sign_change=any(sign_changed,na.rm=TRUE),largest_influence_pot=removed_pot[which.max(abs(slope_change))],largest_abs_change=max(abs(slope_change),na.rm=TRUE)),by=test_id]
wt(loosummary,'leave_one_pot_out_summary')
robust<-merge(primary[,.(test_id,feature,chemical,main_effect=effect,main_CI_low=CI_low,main_CI_high=CI_high,main_q=q)],loosummary,by='test_id')
for(v in paste0('S',1:5)) {ss<-sens[variant==v,.(test_id,effect,q,status)];setnames(ss,c('effect','q','status'),paste0(v,c('_effect','_q','_status')));robust<-merge(robust,ss,by='test_id')}
wt(robust,'robustness_summary')
