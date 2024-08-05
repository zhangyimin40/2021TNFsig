library(stringr)

#load functions and data from GDC_signature_survival_analysis
mapIdsMSigDB <- function(msigcol, column = 'ENSEMBL') {
  allgenes = unique(unlist(lapply(msigcol, geneIds)))
  gmap = mapIds(org.Hs.eg.db, allgenes, column, 'SYMBOL')
  
  #convert Ids
  msigcol = lapply(msigdb, function(x) {
    if (length(geneIds(x)) < 1)
      return(x)
    geneIds(x) = unique(gmap[geneIds(x)])
    return(x)
  })
  msigcol = GeneSetCollection(msigcol)
  
  return(msigcol)
}

#add Custom MYC signature
henderson_myc = c('AIMP2','APEX1','BMP7','CCND2','DKC1','EIF2S1','ENO1','HMGA1','LMO3','NAP1L1','NME1','ODC1','RPL5','RPS5','SIX1','SRM','UXT')
henderson_myc = GeneSet(henderson_myc, setName = 'HENDERSON_MYC')

msigdb = appendKEGG(getMsigdb())
msigdb = c(msigdb, henderson_myc)
msigdb_ensembl = mapIdsMSigDB(msigdb)

#remove small and large gene sets
gslens = sapply(lapply(msigdb_ensembl, geneIds), length)
msigdb_ensembl = GeneSetCollection(msigdb_ensembl[gslens > 10 & gslens < 500])

#custom sigs
fibsig = GeneSet('ENSG00000105202', setName = 'FBL')
gsc_myc = msigdb_ensembl[grepl('MYC_|_MYC$', sapply(msigdb_ensembl, setName))]

#get gsc names
gsc_names = sapply(gsc_myc, setName)
gsc_names_uq = unique(str_remove(gsc_names, '_UP|_DN'))

pdf('figures/exploratory/GDC_survival_MYC_FBL.pdf', 15, 15)
plist = lapply(gsc_names_uq, function(x) {
  tryCatch({
    myc_sigs = gsc_myc[grepl(paste0(x, '(_UP|_DN)?$'), gsc_names)]
    myc_sigs = lapply(myc_sigs, function(gs) {
      setName(gs) = str_replace(setName(gs), x, 'MYC')
      return(gs)
    })
    signatureSurvivalGDC(gdc_selist, c(myc_sigs, fibsig), 0.3) + ggtitle(paste0('MYC signature: ', x))
  }, error = function(e) print(x))
})
plist = plist[sapply(plist, is) %in% 'gg']
names(plist) = str_remove(sapply(plist, function(x) x$labels$title), 'MYC signature: ')
plist
dev.off()

#tabular version of the data
tabp = ldply(plist, function(x) unique(x$data[, c('Project', 'p')]), .id = 'Signature')
tabp = reshape2::acast(tabp, Signature ~ Project)
tabp = -log10(tabp)
