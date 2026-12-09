# Joint multivariable LDSC. Retain the full block-jackknife sampling covariance.
options(warn=1)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2, args[2] %in% c('main','odd','even'))
conf <- jsonlite::fromJSON(args[1],simplifyVector=FALSE)
traits <- Filter(function(x) isTRUE(x$enabled),conf$traits)
ids <- vapply(traits,function(x) x$id,'')
stopifnot(!anyDuplicated(ids), all(grepl('^[A-Za-z][A-Za-z0-9_]*$',ids)))
files <- file.path('data/munged',paste0(ids,'.sumstats.gz'))
stopifnot(all(file.exists(files)))
# All analyses use untransformed observed/effective-N scale; standardised genetic
# regression and R2 are invariant to positive diagonal rescaling. No absolute
# liability-scale h2 is reported for the clinical or latent-factor GWAS.
# GenomicSEM uses NA prevalence for continuous/untransformed scale.
prev <- rep(NA_real_,length(ids))
out <- file.path('results',args[2]); dir.create(out,recursive=TRUE,showWarnings=FALSE)
ld <- 'data/reference/eur_w_ld_chr/'
stopifnot(all(file.exists(paste0(ld,1:22,'.l2.ldscore.gz'))))
sel <- switch(args[2],main=FALSE,odd='ODD',even='EVEN')
fit <- GenomicSEM::ldsc(traits=files,sample.prev=prev,population.prev=prev,
  ld=ld,wld=ld,trait.names=ids,n.blocks=200,ldsc.log=file.path(out,'ldsc'),stand=FALSE,select=sel)
stopifnot(all(dim(fit$S)==length(ids)), all(dim(fit$V)==length(ids)*(length(ids)+1)/2))
# GenomicSEM's V uses column-major lower triangle (including diagonal).
S <- fit$S; dimnames(S) <- list(ids,ids)
pairs <- which(lower.tri(S,diag=TRUE),arr.ind=TRUE)
labels <- paste(ids[pairs[,1]],ids[pairs[,2]],sep=':')
V <- fit$V; dimnames(V) <- list(labels,labels)
write.csv(S,file.path(out,'S.csv')); write.csv(V,file.path(out,'V.csv'))
I <- fit$I; dimnames(I) <- list(ids,ids); write.csv(I,file.path(out,'intercepts.csv'))
saveRDS(fit,file.path(out,'ldsc.rds'))
file.copy(args[1],file.path(out,'traits.used.json'),overwrite=TRUE)
writeLines(capture.output(sessionInfo(),packageDescription('GenomicSEM')[c('Version','RemoteSha')]),file.path(out,'sessionInfo.txt'))
