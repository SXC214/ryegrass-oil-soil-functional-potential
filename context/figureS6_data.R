# Select the day-150 target-incident edges and plotted vertices from S5 outputs.
# Run from context/ with Rscript figureS6_data.R after network.R, if desired.
figureS6_data <- function(results="generated/S5/results") {
  read <- function(x) data.table::fread(file.path(results,x),na.strings="NA")
  ids <- c("P0_HB_SET_D150","P1_HB_SET_D150","P0_PHB_SET_D150","P1_PHB_SET_D150")
  N <- read("network_node_metrics.tsv")[candidate_set=="local80" & variant=="nominal" &
                                        network_id%in%ids & eligible==TRUE]
  targets <- unique(N[is_target==TRUE,genus_id])
  E <- read("network_edges_nominal.tsv")[candidate_set=="local80" & network_id%in%ids &
                                         (from%in%targets | to%in%targets)]
  key <- function(id,g)paste(id,g,sep="/")
  visible <- unique(c(key(E$network_id,E$from),key(E$network_id,E$to)))
  N <- N[is_target==TRUE | key(network_id,genus_id)%in%visible]
  N[,node_id:=sprintf("N%02d",candidate_order)]
  E[,from_node:=N$node_id[match(from,N$genus_id)]]
  E[,to_node:=N$node_id[match(to,N$genus_id)]]
  columns <- c("rho","p_estimate","p_guard","q_raw_BH_network","q_guard_BH_network")
  stopifnot(identical(as.integer(table(factor(E$network_id,levels=ids))),c(2L,8L,3L,2L)),
            nrow(N[is_target==TRUE])==8L,all(E$rho>.6 & E$p_estimate<.05),
            all(E$q_raw_BH_network>=.05 & E$q_guard_BH_network>=.05),
            !anyNA(E[,..columns]),!anyNA(E$from_node),!anyNA(E$to_node))
  list(edges=E[,.(panel=LETTERS[match(network_id,ids)],network_id,n,from_node,to_node,from,to,
                  rho,p_estimate,p_guard,q_raw_BH_network,q_guard_BH_network,method,mc_B)],
       nodes=N[,.(panel=LETTERS[match(network_id,ids)],network_id,node_id,genus_id,genus,
                  is_target,eligible,degree,coreness)])
}
if(sys.nframe()==0L) {
  suppressPackageStartupMessages(library(data.table))
  x <- figureS6_data()
  dir.create("generated/S5/figure",recursive=TRUE,showWarnings=FALSE)
  for(i in names(x))fwrite(x[[i]],paste0("generated/S5/figure/FigureS6_",i,".tsv"),sep="\t")
}
