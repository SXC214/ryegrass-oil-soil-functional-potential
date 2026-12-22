# Read-only checks. No model fits, permutation tests or network estimation.
suppressPackageStartupMessages({library(data.table);library(readxl)})
for (f in c("network.R","correlation_helper.R","chemistry.R","sources.R")) invisible(parse(file=f))
source("sources.R")
source("figureS6_data.R")
sheets <- function(i) {
  f <- list.files("../tables",paste0("^TableS",i,"_.*[.]xlsx$"),full.names=TRUE)
  stopifnot(length(f)==1L)
  function(s) as.data.table(read_excel(f,sheet=s,na="NA"))
}
S5 <- sheets(5)
S6 <- sheets(6)
compare <- function(x,y,keys,values) {
  cols <- c(keys,values)
  x <- copy(x[,..cols]); y <- copy(y[,..cols])
  stopifnot(nrow(x)==nrow(y),!anyDuplicated(x[,..keys]),!anyDuplicated(y[,..keys]))
  setorderv(x,keys);setorderv(y,keys)
  for (j in cols) {
    a <- x[[j]]; b <- y[[j]]
    same <- identical(is.na(a),is.na(b))
    if (same && !all(is.na(a))) {
      same <- if(is.character(a)||is.character(b)) identical(as.character(a),as.character(b)) else
        all(abs(a-b) <= 1e-9*pmax(1,abs(b)),na.rm=TRUE)
    }
    if(!same)stop("Mismatch in ",j," (key ",paste(keys,collapse=", "),")")
  }
}
md <- fread("data/metadata.tsv")
mat <- readRDS("data/counts.rds")
cand <- fread("data/candidate80.tsv")
cand[,node_id:=sprintf("N%02d",candidate_order)]
inv <- fread("data/inventory.tsv")
mem <- fread("data/membership.tsv")
fl <- fread("data/filter.tsv")
pp <- readRDS("data/inherited_pairs.rds")
cache <- readRDS("data/inherited_cache.rds")
stopifnot(nrow(md)==72L,uniqueN(md$pot_id)==36L,all(md[,.N,by=pot_id]$N==2L),
          identical(dim(mat),c(72L,807L)),all(mat>=0),all(rowSums(mat)>0),
          setequal(colnames(mat),fread("data/taxonomy.tsv")$genus_id),
          setequal(rownames(mat),md$sample_id),nrow(pp)==36036L,
          length(cache)>0,all(is.finite(pp$p_estimate)),nrow(inv)==12L,
          nrow(fl)==960L,nrow(cand)==80L,sum(cand$is_target)==2L)
compare(cand,S5("Candidate80_nodes_key"),"node_id",c("candidate_order","full_lineage","genus"))
ns <- S5("Network_summary")
stopifnot(nrow(ns)==96L,all(ns$tested_pairs==choose(ns$eligible_nodes,2)))
for(id in inv$network_id) {
  sm <- mem[network_id==id,sample_id]
  xx <- mat[sm,cand$genus_id,drop=FALSE]
  rel <- sweep(xx,1,rowSums(mat[sm,,drop=FALSE]),"/")
  nz <- colSums(xx>0)
  keep <- nz>=ceiling(.7*length(sm)) & apply(rel,2,var)>0
  v <- fl[network_id==id][match(cand$genus_id,genus_id)]
  stopifnot(length(sm)==inv[network_id==id,n],all(v$nonzero==nz),
            all(v$eligible==keep),all(v$required_nonzero==ceiling(.7*length(sm))),
            all(ns[network_id==id & candidate_pool=="base78",eligible_nodes]==sum(keep&cand$is_original78)),
            all(ns[network_id==id & candidate_pool=="full80",eligible_nodes]==sum(keep)))
}
sc <- source_context()
compare(sc$coverage,S5("Core_KO_network_coverage"),c("KO","network_id"),names(sc$coverage)[3:7])
compare(sc$targets,S5("Network_context_summary"),c("KO","network_id","source_id"),names(sc$targets)[4:6])
cat("S5 candidate identities, eligibility, pair families and KO source summaries passed.\n")
fe <- fread("data/FigureS6_edges.tsv")
fn <- fread("data/FigureS6_nodes.tsv")
stopifnot(identical(as.integer(table(fe$panel)),c(2L,8L,3L,2L)),
          identical(as.integer(table(fn$panel)),c(4L,10L,5L,4L)),
          all(fe$rho>.6 & fe$p_estimate<.05),
          all(fe$q_raw_BH_network>=.05 & fe$q_guard_BH_network>=.05),
          !anyDuplicated(fe[,.(network_id,from,to)]),!anyDuplicated(fn[,.(network_id,genus_id)]))
targets <- cand[is_target==TRUE,genus_id]
stopifnot(all(fe$from%in%targets | fe$to%in%targets),
          all(fn$node_id==cand$node_id[match(fn$genus_id,cand$genus_id)]),
          all(fn$genus==cand$genus[match(fn$genus_id,cand$genus_id)]))
for (id in unique(fe$network_id)) {
  ee <- fe[network_id==id]
  vv <- fn[network_id==id]
  endpoints <- c(ee$from,ee$to)
  stopifnot(setequal(vv$genus_id,union(targets,endpoints)))
  for (g in targets) stopifnot(vv[genus_id==g,degree]==sum(endpoints==g))
}
compare(fn[is_target==TRUE],S5("Target_nodes_metrics")[variant=="nominal" & network_id%in%fe$network_id],
        c("network_id","node_id"),c("genus","degree","coreness"))
cat("Figure S6 nominal edges, node identities and full-network target metrics passed.\n")
reg <- fread("data/tests.tsv")
chem <- fread("data/chemistry.tsv")
fv <- fread("data/function.tsv")
den <- fread("data/denominators.tsv")
x <- merge(fv,den,by.x=c("feature_type","sample_id"),by.y=c("type","sample_id"))
stopifnot(nrow(chem)==180L,nrow(x)==504L,all(x[, .N,by=feature]$N==72),
          max(abs(1e6*x$raw_prediction/x$full_total-x$CPM))<1e-8,
          max(abs(1e6*x$raw_prediction/x$common_total-x$CPM_common))<1e-8,
          !anyDuplicated(chem[,.(pot_id,day,indicator)]),!anyDuplicated(x[,.(feature,sample_id)]),
          all(chem[indicator!="TPH",pot_id]%in%md[planting==1,pot_id]),
          all(chem[indicator!="TPH",value]>0),all(chem[indicator=="TPH",unit]=="%"))
m <- S6("All8_regression_models")
compare(reg[,.(test_id=id,domain,feature,chemical_variable=chemical)],m,"test_id",c("domain","feature","chemical_variable"))
loo <- S6("Leave_one_pot_out")
stopifnot(nrow(m)==8L,all(m$n==ifelse(m$domain=="TPH",36,18)),
          max(abs(m$q-p.adjust(m$P,"BH")))<1e-9,nrow(loo)==216L,
          nrow(S6("Sensitivity_analyses"))==40L)
compare(loo[,.(n_deletions=.N,slope_min=min(slope),slope_max=max(slope),n_sign_changes=sum(sign_changed)),by=test_id],
        S6("Leave_one_pot_summary"),"test_id",c("n_deletions","slope_min","slope_max","n_sign_changes"))
cat("S6 paired inputs, normalizations, eight tests and deletion summaries passed.\n")
# Compare existing result files with the released workbooks on request.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)) {
  stopifnot(args[1]=="--results", length(args)%in%c(1,3))
  nd <- if(length(args)==3)args[2] else "generated/S5/results"
  cd <- if(length(args)==3)args[3] else "generated/S6/data"
  d6 <- figureS6_data(nd)
  compare(d6$nodes,fn,c("network_id","node_id"),setdiff(names(fn),c("network_id","node_id")))
  compare(d6$edges,fe,c("network_id","from","to"),setdiff(names(fe),c("network_id","from","to")))
  cat("Figure S6 edge and node extraction from network results passed.\n")
  N <- function(f) {
    z <- fread(file.path(nd,paste0(f,".tsv")))
    z[,candidate_pool:=sub("^local78","base78",sub("^local80","full80",candidate_set))]
    z
  }
  C <- function(f)fread(file.path(cd,paste0(f,".tsv")))
  compare(N("network_summary"),ns,c("network_id","candidate_pool","variant"),
          c("n","eligible_nodes","tested_pairs","edges","density","components",
            "isolated_nodes","max_coreness","highest_core_nodes","clustering","MC_pair_tests"))
  node <- function(g)cand$node_id[match(g,cand$genus_id)]
  for(lopo in c(FALSE,TRUE)) {
    t1 <- if(lopo)N("network_lopo_target_nodes") else N("network_target_nodes")
    t1[,node_id:=node(genus_id)]
    t2 <- S5(if(lopo)"LOPO_target_nodes" else "Target_nodes_metrics")
    compare(t1,t2,c("network_id","candidate_pool","variant","node_id",if(lopo)"omitted_pot"),
            c("nonzero","eligible","mean_relative_pct","degree","coreness",
              "highest_core_member","betweenness_normalized","betweenness_raw"))
  }
  e <- N("network_edges_BH_guard")
  e[,from_node:=node(from)]; e[,to_node:=node(to)]
  setnames(e,c("rho","p_estimate","p_guard","q_raw_BH_network","q_guard_BH_network"),
             c("spearman_rho","P_estimate","P_upper_99CI","q_BH_raw","q_BH_guard"))
  compare(e,S5("Target_edges_BH_guard"),c("network_id","candidate_pool","from_node","to_node"),
          c("n","spearman_rho","P_estimate","P_upper_99CI","q_BH_raw","q_BH_guard"))
  l <- N("network_lopo_target_edge_retention")
  l[,from_node:=node(from)];l[,to_node:=node(to)]
  compare(l,S5("LOPO_target_edge_ret"),c("network_id","candidate_pool","variant","from_node","to_node"),
          c("main_selected","total_deletions","estimable_deletions","selected_deletions","unestimated_deletions"))
  cat("S5 network, node, edge and deletion result comparisons passed.\n")
  for(main in c(TRUE,FALSE)){
    a <- C(if(main)"association_primary_all8" else "association_sensitivity_all8")
    setnames(a,c("variant","effect"),c("model_setting","slope"))
    compare(a,S6(if(main)"All8_regression_models" else "Sensitivity_analyses"),
            c("test_id","model_setting"),c("feature","n","residual_df","slope","SE","t","CI_low","CI_high","P","q"))
  }
  compare(C("adjusted_scatter_all8"),S6("Adjusted_scatter_data"),c("test_id","pot_id"),c("adjusted_x","adjusted_y"))
  compare(C("diagnostic_points"),S6("Influence_diagnostics"),c("test_id","pot_id"),
          c("fitted","residual","standardized_residual","studentized_residual","leverage","cook_distance"))
  compare(C("leave_one_pot_out"),loo,c("test_id","removed_pot"),c("n","slope","main_effect","slope_change","sign_changed"))
  cat("S6 coefficients, scatter points, diagnostics and deletion result comparisons passed.\n")
}
