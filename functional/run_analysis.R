# Portable edition of the archived 71-contrast analysis. Run from functional/.
source("prepare.R")
suppressPackageStartupMessages({library(limma);library(nlme);library(emmeans)})
O <- "results"
if (dir.exists(O)) stop("Move the previous results/ directory before starting a new run.")
for (subdir in c("data","tables","qa")) dir.create(file.path(O,subdir),recursive=TRUE)
wt <- function(x,p) fwrite(x,file.path(O,p),sep="\t",na="NA",quote="auto")
for (typ in names(cand)) wt(cand[[typ]],paste0("data/",typ,"_screening.tsv"))
allresults<-list();mainfit<-list();runs<-list();warnlogs<-list()
extract<-function(f,ids,typ,tag,offset,denominator,rule,rho){
 tab<-rbindlist(lapply(seq_len(ncol(C)),function(j){
  tt<-as.data.table(limma::topTable(f,coef=j,number=Inf,sort.by="none",adjust.method="none",confint=.95),keep.rownames="feature")
  tt<-tt[feature%in%ids]
  # Extract limma's posterior SE factors for auditing; tests and CIs come from limma.
  ii<-match(tt$feature,rownames(f$coefficients))
  tt[,SE:=f$stdev.unscaled[ii,j]*sqrt(f$s2.post[ii])]
  tt[,contrast_id:=colnames(C)[j]];tt
 }))
 setnames(tab,c("logFC","CI.L","CI.R","P.Value"),c("effect","CI_low","CI_high","P"))
 tab[,q:=stats::p.adjust(P,method="BH",n=length(ids)*ncol(C))]
 tab<-merge(tab,reg,by="contrast_id",all.x=TRUE,sort=FALSE)
 tab[,`:=`(type=typ,model=tag,offset=offset,denominator=denominator,filter_rule=rule,
   consensus_correlation=rho,n_features_family=length(ids),n_tests_family=length(ids)*ncol(C),
   effect_scale="contrast of mean log2(CPM+offset)",CI_type="pointwise_moderated_95CI")]
 ck(paste(typ,tag,"complete_family",sep="_"),nrow(tab)==length(ids)*71L&&!anyNA(tab$P)&&all(is.finite(tab$effect))&&all(is.finite(tab$SE)))
 tab
}
fit_sens<-function(typ,tag,offset,denominator,rule){
 cat("MODEL ",typ," ",tag,"\n",sep="");flush.console()
 b<-B[[typ]];bg<-b[[paste0(rule,"_background")]]
 ids<-cand[[typ]][biological_decision=="include"&get(paste0("pass_",rule))==TRUE,feature]
 z<-if(denominator=="full")b$full_cpm else cpm(b$raw,b$shared_denominator)
 Y<-log2(z[bg,,drop=FALSE]+offset);warns<-character()
 ans<-withCallingHandlers({
  cr<-limma::duplicateCorrelation(Y,X,block=md$pot_id,trim=.15)
  ck(paste(typ,tag,"rho",sep="_"),is.finite(cr$consensus.correlation)&&abs(cr$consensus.correlation)<.99)
  f0<-limma::lmFit(Y,X,block=md$pot_id,correlation=cr$consensus.correlation)
  f<-limma::eBayes(limma::contrasts.fit(f0,C),trend=TRUE,robust=TRUE)
  list(table=extract(f,ids,typ,tag,offset,denominator,rule,cr$consensus.correlation),
       cr=cr,f0=f0,f=f,Y=Y,ids=ids,z=z)
 },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")})
 warnlogs[[paste(typ,tag)]]<<-data.table(type=typ,model=tag,warning=if(length(warns))unique(warns)else"none")
 runs[[paste(typ,tag)]]<<-data.table(type=typ,model=tag,background=nrow(Y),candidates=length(ids),tests=nrow(ans$table),
   rho=ans$cr$consensus.correlation,significant=sum(ans$table$q<.05))
 ans
}
for(typ in names(B)){
 # Rebuild the original full-background base fit with the same settings used for the cached design.
 a <- fit_sens(typ,"main",1,"full","main")
 ck(paste0(typ,"_candidate_set"),setequal(a$ids,cand[[typ]][final_decision=="include",feature]))
 mainfit[[typ]]<-a;allresults[[paste(typ,"main")]]<-a$table
 wt(a$table,paste0("data/",typ,"_main_71.tsv"))
 for(s in list(list("offset_0.1",.1,"full","main"),list("offset_10",10,"full","main"),
              list("common_denominator",1,"common","main"),list("filter_lenient",1,"full","lenient"),
              list("filter_strict",1,"full","strict"))){
  z<-fit_sens(typ,s[[1]],s[[2]],s[[3]],s[[4]])
  allresults[[paste(typ,s[[1]])]]<-z$table
 }
 ck(paste0(typ,"_legacy_background_equal"),setequal(B[[typ]]$legacy_background,B[[typ]]$main_background))
 ck(paste0(typ,"_legacy_ids_equal"),setequal(cand[[typ]][biological_decision=="include"&pass_legacy==TRUE,feature],a$ids))
 leg<-copy(a$table);leg[,`:=`(model="legacy_filter_equivalent",filter_rule="legacy")]
 allresults[[paste(typ,"legacy")]]<-leg
 residual<-a$Y-a$f0$coefficients%*%t(X)
 dg<-data.table(feature=rownames(a$Y),mean_log=rowMeans(a$Y),sigma=a$f0$sigma,posterior_sigma=sqrt(a$f$s2.post),
  individual_rho=tanh(a$cr$atanh.correlations),rms60=sqrt(rowMeans(residual[,md$day==60]^2)),
  rms150=sqrt(rowMeans(residual[,md$day==150]^2)))
 dg[,rms150_over60:=rms150/rms60];wt(dg,paste0("qa/",typ,"_feature_diagnostics.tsv"))
 reslong<-as.data.table(as.table(residual[a$ids,,drop=FALSE]))
 setnames(reslong,c("feature","sample_id","residual"));reslong[,`:=`(feature=as.character(feature),sample_id=as.character(sample_id))]
 wt(merge(reslong,md,by="sample_id"),paste0("qa/",typ,"_candidate_residuals.tsv"))
 wt(data.table(feature=a$ids,as.data.table(a$z[a$ids,,drop=FALSE])),paste0("data/",typ,"_candidate_CPM_matrix.tsv"))
 cat("LOPO ",typ,"\n");flush.console()
 lopo<-rbindlist(lapply(unique(md$pot_id),function(pot){
  ix<-md$pot_id!=pot
  ff<-limma::contrasts.fit(limma::lmFit(a$Y[a$ids,ix,drop=FALSE],X[ix,,drop=FALSE],block=md$pot_id[ix],correlation=a$cr$consensus.correlation),C)
  z<-as.data.table(as.table(ff$coefficients));setnames(z,c("feature","contrast_id","lopo_effect"))
  z[,`:=`(feature=as.character(feature),contrast_id=as.character(contrast_id),removed_pot=pot)];z
 }))
 ck(paste0(typ,"_LOPO_complete"),nrow(lopo)==length(a$ids)*71L*36L&&!anyNA(lopo$lopo_effect))
 lopo<-merge(lopo,a$table[,.(feature,contrast_id,main_effect=effect)],by=c("feature","contrast_id"))
 fwrite(lopo,file.path(O,paste0("data/",typ,"_leave_one_pot_effects.tsv.gz")),sep="\t",compress="gzip")
 inf<-lopo[,.(lopo_min=min(lopo_effect),lopo_max=max(lopo_effect),
  max_abs_shift=max(abs(lopo_effect-main_effect)),sign_changes=sum(sign(lopo_effect)!=sign(main_effect)),
  largest_impact_pot=removed_pot[which.max(abs(lopo_effect-main_effect))]),by=.(feature,contrast_id)]
 wt(inf,paste0("qa/",typ,"_influence_summary.tsv"))
}
results<-rbindlist(allresults,fill=TRUE)
wt(results,"data/all_limma_models_71.tsv.gz")
wt(rbindlist(runs),"qa/model_run_summary.tsv");wt(rbindlist(warnlogs),"qa/model_warnings.tsv")
alt<-list();altqa<-list()
for(typ in names(mainfit)){
 a<-mainfit[[typ]]
 for(id in a$ids){
  cat("GLS ",typ," ",id,"\n");flush.console()
  dat<-data.frame(y=as.numeric(a$Y[id,]),cell=factor(md$cell_id,levels=cell_levels),pot=factor(md$pot_id),day=factor(md$day))
  warns<-character()
  ans<-tryCatch(withCallingHandlers({
   fg<-nlme::gls(y~0+cell,data=dat,correlation=nlme::corCompSymm(form=~1|pot),
    weights=nlme::varIdent(form=~1|day),method="REML",control=nlme::glsControl(msMaxIter=200,returnObject=TRUE))
   em<-emmeans::emmeans(fg,~cell,mode="satterthwaite")
   cells<-as.character(as.data.frame(em)$cell);Cc<-C[cells,,drop=FALSE]
   cons<-setNames(lapply(seq_len(ncol(Cc)),function(i)Cc[,i]),colnames(Cc))
   z<-as.data.table(summary(emmeans::contrast(em,method=cons),infer=c(TRUE,TRUE),adjust="none",level=.95))
   setnames(z,c("contrast","estimate","lower.CL","upper.CL","p.value"),c("contrast_id","effect","CI_low","CI_high","P"))
   if(any(!is.finite(z$P))||any(!is.finite(z$effect)))stop("non-finite GLS inference")
   if(any(grepl("converg|iteration limit",warns,ignore.case=TRUE)))stop(paste("GLS convergence warning:",paste(warns,collapse=";")))
   z[,`:=`(feature=id,type=typ,model="GLS_day_variance",n_features_family=length(a$ids),n_tests_family=length(a$ids)*71L)]
   altqa[[paste(typ,id)]]<-data.table(type=typ,feature=id,status="fit_complete",
    rho=as.numeric(coef(fg$modelStruct$corStruct,unconstrained=FALSE)),
    day_scale=as.numeric(coef(fg$modelStruct$varStruct,unconstrained=FALSE)),
    warning=if(length(warns))paste(unique(warns),collapse=";")else"none")
   z
  },warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e){
   altqa[[paste(typ,id)]]<<-data.table(type=typ,feature=id,status="failed",rho=NA_real_,day_scale=NA_real_,warning=conditionMessage(e))
   data.table(contrast_id=colnames(C),effect=NA_real_,CI_low=NA_real_,CI_high=NA_real_,P=NA_real_,SE=NA_real_,df=NA_real_,
    feature=id,type=typ,model="GLS_day_variance",n_features_family=length(a$ids),n_tests_family=length(a$ids)*71L)
  })
  alt[[paste(typ,id)]]<-ans
 }
}
alt<-rbindlist(alt,fill=TRUE)
alt[,q:=stats::p.adjust(P,"BH",n=.N),by=type]
alt<-merge(alt,reg,by="contrast_id",all.x=TRUE)
wt(alt,"data/GLS_day_variance_all_71.tsv");wt(rbindlist(altqa),"qa/GLS_diagnostics.tsv")
main<-results[model=="main"]
sens<-rbindlist(list(results[model!="main",.(type,feature,contrast_id,model,effect,q)],
                     alt[,.(type,feature,contrast_id,model,effect,q)]))
ss<-merge(sens,main[,.(type,feature,contrast_id,main_effect=effect)],by=c("type","feature","contrast_id"))
sm<-ss[,.(sensitivity_models=uniqueN(model),sensitivity_q_min=if(all(is.na(q)))NA_real_ else min(q,na.rm=TRUE),
 sensitivity_q_max=if(all(is.na(q)))NA_real_ else max(q,na.rm=TRUE),
 all_sensitivity_significant=all(is.finite(q)&q<.05),
 sensitivity_sign_changes=sum(sign(effect)!=sign(main_effect),na.rm=TRUE),
 sensitivity_missing=sum(!is.finite(q)|!is.finite(effect))),by=.(type,feature,contrast_id)]
st<-merge(main,sm,by=c("type","feature","contrast_id"),all.x=TRUE)
infs<-rbindlist(lapply(names(mainfit),function(t){z<-fread(file.path(O,paste0("qa/",t,"_influence_summary.tsv")));z[,type:=t];z}))
st<-merge(st,infs,by=c("type","feature","contrast_id"),all.x=TRUE)
st[,main_significant:=q<.05]
st[,stable_significant:=main_significant & all_sensitivity_significant & sensitivity_models==7L &
   sensitivity_missing==0L & sensitivity_sign_changes==0L & sign_changes==0L]
st[,robustness_class:=fcase(!main_significant,"not_FDR_supported",
 stable_significant,"supported_all_checks",sensitivity_missing>0,"sensitivity_fit_failed",
 sign_changes>0,"single_pot_direction_sensitive",sensitivity_sign_changes>0,"model_direction_sensitive",
 sensitivity_models<7,"filter_membership_sensitive",default="FDR_support_sensitive")]
st<-merge(st,ann,by=c("type","feature"),all.x=TRUE)
ck("7242_main_rows",nrow(st)==7242L&&!anyNA(st$stable_significant))
ck("510_new_rows",nrow(st[class=="M"])==510L)
wt(st,"tables/complete_main_results_7242.tsv")
if (any(rbindlist(altqa)$status!="fit_complete")) stop("GLS failures: see results/qa/GLS_diagnostics.tsv")
writeLines(capture.output(sessionInfo()),file.path(O,"qa/R_sessionInfo_models.txt"))
cat("Analysis complete. Run Rscript verify.R --results to check the recomputed table.\n")
