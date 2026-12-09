ref <- Sys.getenv('GENOMICSEM_REF',unset='')
if (!grepl('^[0-9a-fA-F]{40}$',ref)) stop('Set GENOMICSEM_REF to exact 40-character RemoteSha from original environment; no unpinned master install.')
remotes::install_github('GenomicSEM/GenomicSEM',ref=ref,upgrade='never',dependencies=NA)
print(packageDescription('GenomicSEM')[c('Version','RemoteSha')])
