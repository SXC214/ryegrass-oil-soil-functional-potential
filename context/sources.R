# Reconstruct summary inputs from nonzero predicted contributions and target zeros.
source_context <- function() {
  x <- fread("data/sources.tsv")
  m <- fread("data/membership.tsv")[network_tier=="material",.(network_id,sample_id,day)]
  k <- fread("data/source_key.tsv")
  cand <- fread("data/candidate80.tsv")
  fl <- fread("data/filter.tsv")[eligible==TRUE,.(network_id,genus_id,eligible)]
  stopifnot(!anyDuplicated(x[,.(sample_id,source_id)]), !anyDuplicated(k$source_id),
            identical(k$genus_id[match(x$source_id,k$source_id)],x$genus_id),
            all(x$amount>=0),all(x$full_total>0),all(x$total_KO>0),
            max(abs(x[,sum(amount/total_KO),by=sample_id]$V1-1))<1e-10)
  x <- merge(x,m,by="sample_id")
  x <- merge(x,fl,by=c("network_id","genus_id"),all.x=TRUE)
  x[,share:=100*amount/total_KO]
  x[,in80:=!is.na(eligible)]
  x[,in78:=in80 & genus_id %in% cand[is_original78==TRUE,genus_id]]
  per_sample <- x[,.(p78=sum(share[in78]),p80=sum(share[in80])),by=.(KO,network_id,sample_id)]
  coverage <- per_sample[,.(n=.N,base78_source_coverage_pct=mean(p78),
                          full80_source_coverage_pct=mean(p80),
                          added_target_genera_share_pct=mean(p80-p78),
                          unrepresented_share_pct=mean(100-p80)),by=.(KO,network_id)]
  targets <- x[day==150 & genus_id %in% cand[is_target==TRUE,genus_id],
             .(n_pots=.N,mean_contribution_CPM=mean(1e6*amount/full_total),
               mean_source_share_pct=mean(share)),by=.(KO,network_id,source_id)]
  list(coverage=coverage,targets=targets)
}
