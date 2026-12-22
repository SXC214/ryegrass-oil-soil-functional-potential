# Table S5. Portable entry point for the archived network analysis.
options(stringsAsFactors=FALSE,encoding="UTF-8",warn=1)
suppressPackageStartupMessages({library(data.table);library(coin);library(igraph)})
source("correlation_helper.R")
O <- "generated/S5"
protocol <- list(lopo=list(enabled=TRUE, scope="material", node_policy="main_eligible_then_recheck"))
for(d in c("results","results/network_by_dataset","qa"))dir.create(file.path(O,d),recursive=TRUE,showWarnings=FALSE)
counts <- readRDS("data/counts.rds")
rel <- sweep(counts,1,rowSums(counts),"/")
meta <- fread("data/metadata.tsv")
cand <- fread("data/candidate80.tsv")
inv <- fread("data/inventory.tsv")
mem <- fread("data/membership.tsv")
fl <- fread("data/filter.tsv")
oldtests <- as.data.table(readRDS("data/inherited_pairs.rds"))
oldcache <- readRDS("data/inherited_cache.rds")
cache <- list2env(oldcache,hash=TRUE,parent=emptyenv())
oldkeys <- names(oldcache)
wt<-function(x,f)fwrite(x,file.path(O,f),sep="\t",quote=TRUE,na="NA",compress=if(grepl("[.]gz$",f))"gzip"else"none")
setorder(cand,candidate_order);nodes<-cand$genus_id;oldnodes<-cand[is_original78==TRUE,genus_id];targets<-cand[is_target==TRUE,genus_id]
stopifnot(length(nodes)==80,length(oldnodes)==78,length(targets)==2,nrow(inv)==12,nrow(counts)==72,ncol(counts)==807,identical(dimnames(counts),dimnames(rel)),all(is.finite(counts)),all(counts>=0),all(is.finite(rel)),all(rel>=0))
stopifnot(max(abs(rel-sweep(counts,1,rowSums(counts),"/")))<1e-15)
pairkey<-function(a,b)paste(pmin(a,b),pmax(a,b),sep="|")
oldtests[,pair_id:=pairkey(from,to)];setkey(oldtests,network_id,pair_id)
newcache_index<-list();newcounter<-0L
vars<-c(nominal="selected_nominal",precision_guard="selected_precision_guard",BH_raw="selected_BH_raw",BH_guard="selected_BH_guard")
results<-list();metrics<-list();summaries<-list();filter_records<-list();cache_usage<-list();repro_checks<-list();graphs<-list();start<-Sys.time()

# Descriptive eligibility, independently checked against the frozen input module.
filter_nodes<-function(id,samples,stage="main",omit=NA_character_,base_eligible=nodes){
 X<-rel[samples,nodes,drop=FALSE];C<-counts[samples,nodes,drop=FALSE];n<-length(samples)
 z<-copy(cand);z[,`:=`(network_id=id,stage=stage,omitted_pot=omit,n=n,nonzero=colSums(C>0),required_nonzero=ceiling(.7*n),unique_relative_n=vapply(seq_len(ncol(X)),function(j)length(unique(X[,j])),integer(1)),relative_variance=apply(X,2,stats::var),count_variance=apply(C,2,stats::var),mean_relative_pct=100*colMeans(X))]
 z[,`:=`(coverage_pass=nonzero>=required_nonzero,variation_pass=relative_variance>0,count_variation_audit=count_variance>0,in_base_eligible=genus_id%in%base_eligible)]
 z[,eligible:=coverage_pass & variation_pass & in_base_eligible]
 z[,exclude_reason:=fifelse(!in_base_eligible,"not_eligible_in_full_sample_network",fifelse(!coverage_pass,"coverage_below_70pct",fifelse(!variation_pass,"no_count_or_relative_variation","eligible")))]
 if(stage=="main"){
  q<-fl[network_id==id];q<-q[match(z$genus_id,q$genus_id)]
  stopifnot(identical(z$eligible,q$eligible),all(z$nonzero==q$nonzero),all(z$required_nonzero==q$required_nonzero))
 }
 z
}

# Package-backed tests; cache re-use keeps a pair's P unchanged between78/80 families.
compute_pairs<-function(id,samples,eligible,stage="main",omit=NA_character_){
 X<-rel[samples,eligible,drop=FALSE];n<-length(samples)
 stopifnot(length(eligible)>=2,n>=5)
 pm<-utils::combn(eligible,2);rr<-stats::cor(X,method="spearman")
 ranks<-apply(X,2,rank,ties.method="average");sig<-vapply(seq_along(eligible),function(j)paste(sort(ranks[,j]),collapse=","),character(1));names(sig)<-eligible
 oldsub<-oldtests[.(id)];oldidx<-match(pairkey(pm[1,],pm[2,]),oldsub$pair_id)
 out<-vector("list",ncol(pm));usage<-c(frozen_pair=0L,old_cache=0L,new_cache=0L,new_package_test=0L)
 for(j in seq_len(ncol(pm))){
  a<-pm[1,j];b<-pm[2,j];rho<-unname(rr[a,b]);key<-paste(n,paste(sort(c(sig[a],sig[b])),collapse="|"),format(rho,digits=14),sep=";")
  if(stage=="main" && !is.na(oldidx[j])){
   q<-oldsub[oldidx[j]];stopifnot(abs(rho-q$rho)<1e-12,is.finite(q$p_estimate));z<-as.list(q[,.(rho,p_estimate,p_guard,mc_lower,mc_upper,mc_B,method)]);seed<-q$seed;origin<-"frozen_pair"
  }else if(exists(key,envir=cache,inherits=FALSE)){
   e<-get(key,envir=cache);z<-e$result;seed<-e$seed;origin<-if(key%in%oldkeys)"old_cache"else"new_cache"
  }else{
   newcounter<<-newcounter+1L;seed<-20261030L+newcounter
   z<-pair_spearman(X[,a],X[,b],seed=seed,B=99999L)
   assign(key,list(result=z,seed=seed),envir=cache)
   newcache_index[[newcounter]]<<-data.table(cache_key=key,seed=seed,first_network=id,first_stage=stage,omitted_pot=omit,from=a,to=b,method=z$method)
   origin<-"new_package_test"
  }
  z$rho<-rho;usage[origin]<-usage[origin]+1L
  out[[j]]<-data.table(network_id=id,stage=stage,omitted_pot=omit,from=a,to=b,pair_id=pairkey(a,b),n=n,as.data.table(z),seed=seed,cache_key=key,P_origin=origin)
 }
 cache_usage[[length(cache_usage)+1]]<<-data.table(network_id=id,stage=stage,omitted_pot=omit,n=n,eligible_nodes=length(eligible),pairs=ncol(pm),frozen_pair=usage[1],old_cache=usage[2],new_cache=usage[3],new_package_test=usage[4])
 rbindlist(out)
}

summarize_family<-function(raw,filter,candidate_set){
 ids<-if(candidate_set=="local78")oldnodes else nodes
 nb<-copy(filter[genus_id%in%ids]);nb[,candidate_set:=candidate_set]
 eligible<-nb[eligible==TRUE,genus_id]
 p<-copy(raw[from%in%eligible & to%in%eligible]);p[,candidate_set:=candidate_set]
 stopifnot(nrow(p)==choose(length(eligible),2),all(is.finite(p$p_estimate)),all(is.finite(p$p_guard)))
 p[,`:=`(q_raw_BH_network=stats::p.adjust(p_estimate,method="BH"),q_guard_BH_network=stats::p.adjust(p_guard,method="BH"))]
 p[,`:=`(selected_nominal=rho>.6 & p_estimate<.05,selected_precision_guard=rho>.6 & p_guard<.05,selected_BH_raw=rho>.6 & q_raw_BH_network<.05,selected_BH_guard=rho>.6 & q_guard_BH_network<.05)]
 r<-inv[network_id==nb$network_id[1]];id<-r$network_id
 ns<-list();nms<-list();gs<-list()
 for(v in names(vars)){
  ee<-p[get(vars[[v]])==TRUE,.(from,to)]
  g<-igraph::graph_from_data_frame(as.data.frame(ee),directed=FALSE,vertices=data.frame(name=eligible))
  deg<-igraph::degree(g);bet<-igraph::betweenness(g,directed=FALSE,normalized=TRUE,weights=NA);betraw<-igraph::betweenness(g,directed=FALSE,normalized=FALSE,weights=NA);core<-igraph::coreness(g);maxc<-max(core)
  zz<-copy(nb);zz[,`:=`(variant=v,degree=unname(deg[genus_id]),betweenness_raw=unname(betraw[genus_id]),betweenness_normalized=unname(bet[genus_id]),coreness=unname(core[genus_id]))]
  zz[,highest_core_member:=fifelse(eligible,coreness==maxc & maxc>0,NA)]
  zz[,status:=fifelse(!eligible,paste0("not_estimated_",exclude_reason),fifelse(degree==0,"estimated_isolate","estimated_connected"))]
  zz[,`:=`(group_id=r$group_id,network_tier=r$network_tier,material=r$material,planting=r$planting,day=r$day)]
  nms[[v]]<-zz;gs[[v]]<-g
  ns[[v]]<-data.table(network_id=id,group_id=r$group_id,network_tier=r$network_tier,material=r$material,planting=r$planting,day=r$day,stage=nb$stage[1],omitted_pot=nb$omitted_pot[1],candidate_set=candidate_set,variant=v,n=nb$n[1],candidate_nodes=length(ids),eligible_nodes=length(eligible),excluded_nodes=length(ids)-length(eligible),tested_pairs=nrow(p),edges=igraph::ecount(g),density=igraph::edge_density(g,loops=FALSE),components=igraph::components(g)$no,isolated_nodes=sum(deg==0),max_coreness=maxc,highest_core_nodes=sum(zz$highest_core_member,na.rm=TRUE),clustering=igraph::transitivity(g,type="global",isolates="zero"),MC_pair_tests=sum(p$mc_B>0),MC_interval_crosses_05=sum(p$mc_B>0 & p$mc_lower<.05 & p$mc_upper>=.05))
 }
 list(pairs=p,nodes=rbindlist(nms),summary=rbindlist(ns),graphs=gs)
}
for(id in inv$network_id){
 samples<-mem[network_id==id,sample_id];stopifnot(length(samples)==inv[network_id==id,n],!anyDuplicated(samples))
 f<-filter_nodes(id,samples);filter_records[[id]]<-f
 p<-compute_pairs(id,samples,f[eligible==TRUE,genus_id])
 for(cs in c("local78","local80")){
  z<-summarize_family(p,f,cs);key<-paste(id,cs,sep="__");results[[key]]<-z$pairs;metrics[[key]]<-z$nodes;summaries[[key]]<-z$summary;graphs[[key]]<-z$graphs
 }
 saveRDS(p,file.path(O,"results/network_by_dataset",paste0("main__",id,".rds")))
 cat("Main",id,"n=",length(samples),"eligible80=",sum(f$eligible),"new cache tests=",newcounter,"\n");flush.console()
}
P<-rbindlist(results);NM<-rbindlist(metrics);NS<-rbindlist(summaries);NF<-rbindlist(filter_records)
# Every shared pair keeps exactly the same unadjusted P/rho/MC between families.
cp<-merge(P[candidate_set=="local78"],P[candidate_set=="local80"],by=c("network_id","pair_id"),suffixes=c("_78","_80"))
stopifnot(all(cp$rho_78==cp$rho_80),all(cp$p_estimate_78==cp$p_estimate_80),all(cp$p_guard_78==cp$p_guard_80))
wt(P,"results/network_pair_tests.tsv.gz");saveRDS(P,file.path(O,"results/network_pair_tests.rds"));wt(NM,"results/network_node_metrics.tsv");wt(NS,"results/network_summary.tsv");wt(NF,"results/network_filter_main.tsv");saveRDS(graphs,file.path(O,"results/network_graphs.rds"))
wt(NM[highest_core_member==TRUE],"results/network_highest_core_members.tsv")
wt(NM[candidate_set=="local80" & is_target==TRUE],"results/network_target_nodes.tsv")
for(v in names(vars))wt(P[get(vars[[v]])==TRUE],paste0("results/network_edges_",v,".tsv"))
# LOPO is conditional on the main eligible set, with the70% rule rechecked at n-1.
if(isTRUE(protocol$lopo$enabled)){
 stopifnot(identical(protocol$lopo$node_policy,"main_eligible_then_recheck"))
 lopo_ids<-if(identical(protocol$lopo$scope,"material"))inv[network_tier=="material",network_id]else inv$network_id
 LM<-list();LS<-list();LF<-list();LE<-list();LT<-list()
 for(id in lopo_ids){
  mm<-mem[network_id==id];maineligible<-NF[network_id==id & eligible==TRUE,genus_id]
  for(pot in mm$pot_id){
   sm<-mm[pot_id!=pot,sample_id];f<-filter_nodes(id,sm,stage="LOPO",omit=pot,base_eligible=maineligible);p<-compute_pairs(id,sm,f[eligible==TRUE,genus_id],stage="LOPO",omit=pot)
   LP<-list()
   for(cs in c("local78","local80")){
    z<-summarize_family(p,f,cs);key<-paste(id,pot,cs,sep="__");LM[[key]]<-z$nodes;LS[[key]]<-z$summary;LP[[cs]]<-z$pairs
    zz<-copy(z$pairs);zz<-zz[selected_nominal|selected_precision_guard|selected_BH_raw|selected_BH_guard];LE[[key]]<-zz
    LT[[key]]<-z$pairs[from%in%targets | to%in%targets]
   }
   LF[[paste(id,pot)]]<-f
   saveRDS(rbindlist(LP),file.path(O,"results/network_by_dataset",paste0("LOPO__",id,"__",pot,".rds")))
  }
  cat("LOPO",id,"done; new unique tests",newcounter,"\n");flush.console()
 }
 lnm<-rbindlist(LM);lns<-rbindlist(LS);lnf<-rbindlist(LF);lne<-rbindlist(LE)
 wt(lnm,"results/network_lopo_node_metrics.tsv.gz");wt(lns,"results/network_lopo_summary.tsv");wt(lnf,"results/network_lopo_filter.tsv.gz");wt(lne,"results/network_lopo_selected_edges.tsv.gz")
 wt(lnm[candidate_set=="local80" & is_target==TRUE],"results/network_lopo_target_nodes.tsv")
 lt<-rbindlist(LT);wt(lt,"results/network_lopo_target_pair_tests.tsv.gz")
 retains<-list()
 for(v in names(vars)){
  a<-lt[,.(estimable_deletions=.N,selected_deletions=sum(get(vars[[v]]))),by=.(network_id,candidate_set,pair_id,from,to)]
  b<-P[network_id%in%lopo_ids & (from%in%targets | to%in%targets),.(network_id,candidate_set,pair_id,main_selected=get(vars[[v]]))]
  a<-merge(b,a,by=c("network_id","candidate_set","pair_id"),all.x=TRUE);a[,`:=`(variant=v,total_deletions=inv$n[match(network_id,inv$network_id)])]
  a[is.na(estimable_deletions),`:=`(estimable_deletions=0L,selected_deletions=0L)]
  a[,`:=`(unestimated_deletions=total_deletions-estimable_deletions,selection_fraction_when_estimable=fifelse(estimable_deletions>0,selected_deletions/estimable_deletions,NA_real_),selected_fraction_all_deletions=selected_deletions/total_deletions)]
  retains[[v]]<-a
 }
 wt(rbindlist(retains),"results/network_lopo_target_edge_retention.tsv")
 lr<-lnm[,.(deletions=.N,eligible_deletions=sum(eligible),degree_min=if(any(eligible))min(degree[eligible])else NA_real_,degree_max=if(any(eligible))max(degree[eligible])else NA_real_,coreness_min=if(any(eligible))min(coreness[eligible])else NA_real_,coreness_max=if(any(eligible))max(coreness[eligible])else NA_real_,betweenness_min=if(any(eligible))min(betweenness_normalized[eligible])else NA_real_,betweenness_max=if(any(eligible))max(betweenness_normalized[eligible])else NA_real_,highest_core_deletions=sum(highest_core_member,na.rm=TRUE)),by=.(network_id,candidate_set,variant,genus_id,genus,is_target)]
 wt(lr,"results/network_lopo_node_ranges.tsv")
 # Whole-pot identity checked across both days; not a bootstrap interval or difference test.
 lpair<-lnf[,.(days=paste(sort(unique(inv$day[match(network_id,inv$network_id)])),collapse=",")),by=.(group_id=inv$group_id[match(network_id,inv$network_id)],omitted_pot)]
 stopifnot(all(lpair$days=="60,150"));wt(lpair,"qa/network_lopo_pairing.tsv")
}
saveRDS(as.list(cache),file.path(O,"results/network_test_cache.rds"));wt(rbindlist(newcache_index),"results/network_new_cache_index.tsv");wt(rbindlist(cache_usage),"qa/network_cache_usage.tsv")
source("sources.R")
sc <- source_context()
wt(sc$coverage,"results/source_coverage.tsv")
wt(sc$targets,"results/target_contributions.tsv")
