library(stringr)
library(doSNOW)
library(snow)

source('code/raw_code/GDC_signature_survival_functions.R')

#load functions and data from GDC_signature_survival_analysis
mapIdsMSigDB <- function(msigcol, column = 'ENSEMBL') {
  allgenes = unique(unlist(lapply(msigcol, geneIds)))
  gmap = mapIds(org.Hs.eg.db, allgenes, column, 'SYMBOL')
  
  #convert Ids
  msigcol = lapply(msigdb, function(x) {
    if (length(geneIds(x)) < 1)
      return(x)
    geneIds(x) = as.character(na.exclude(unique(gmap[geneIds(x)])))
    return(x)
  })
  msigcol = GeneSetCollection(msigcol)
  
  return(msigcol)
}

msigdb = appendKEGG(getMsigdb())
msigdb_ensembl = mapIdsMSigDB(msigdb)

#remove small and large gene sets
gslens = sapply(lapply(msigdb_ensembl, geneIds), length)
msigdb_ensembl = GeneSetCollection(msigdb_ensembl[gslens > 10 & gslens < 500])

#custom sigs
fibsig = GeneSet('ENSG00000105202', setName = 'FBL')
signatureSurvivalGDC(gdc_selist, fibsig, 0.3)

set.seed(36)
gsc = msigdb_ensembl

#get gsc names
gsc_names = sapply(gsc, setName)
gsc_names_uq = unique(str_remove(gsc_names, '_UP|_DN'))

#survival analysis
cl = makeCluster(10, outfile = '')
registerDoSNOW(cl)

# survmat = foreach(
#   gsname = gsc_names_uq,
#   .packages = c(
#     'SummarizedExperiment',
#     'singscore',
#     'plyr',
#     'GSEABase',
#     'survival',
#     'survminer',
#     'plyr',
#     'stringr'
#   ),
#   .combine = c,
#   .errorhandling = 'pass'
# ) %dopar% {
#   #exctract UP/DN pairs where relevant
#   sigs = gsc[grepl(paste0(gsname, '(_UP|_DN)?$'), gsc_names)]
#   
#   #use one of UP/DN pair as geneset name
#   gsname = setName(sigs[[1]])
#   #If only UP or DN geneset present (not pair) remove suffix
#   if (length(sigs) == 1) {
#     setName(sigs[[1]]) = str_remove(gsname, '_UP|_DN')
#   }
#   
#   #compute survival
#   df = ldply(gdc_selist, function(se) {
#     sc = sigStratify(se, c(sigs, fibsig))
#     p = tryCatch(
#       suppressMessages(calcGDCSurvival(se, sc)[1 , 'p']),
#       error = function(e)
#         return(NA)
#     )
#     return(p)
#   }, .id = 'Project')
#   
#   #process results
#   colnames(df)[2] = 'p'
#   df$Project = as.character(df$Project)
#   df = df[!is.na(df$p), , drop = FALSE]
#   df$Signature = gsname
#   
#   return(list(df))
# }
survmat = foreach(
  gsname = gsc_names_uq,
  .packages = c(
    'SummarizedExperiment',
    'singscore',
    'plyr',
    'GSEABase',
    'survival',
    'survminer',
    'plyr',
    'stringr'
  ),
  .combine = c,
  .errorhandling = 'pass'
) %dopar% {
  #exctract UP/DN pairs where relevant
  sigs = gsc[grepl(paste0('^', gsname, '(_UP|_DN)?$'), gsc_names)]
  
  #use one of UP/DN pair as geneset name
  gsname = setName(sigs[[1]])
  #If only UP or DN geneset present (not pair) remove suffix
  if (length(sigs) == 1) {
    setName(sigs[[1]]) = str_remove(gsname, '_UP|_DN')
  }
  
  #compute survival
  df = ldply(gdc_selist, function(se) {
    sc1 = sigScore(se, fibsig)
    sc2 = sigScore(se, sigs)
    p = tryCatch(
      suppressMessages(calcGDCCoxPH(se, sc1, sc2)),
      error = function(e)
        return(data.frame())
    )
    return(p)
  }, .id = 'Project')
  
  #process results
  df$Project = as.character(df$Project)
  df$Signature = gsname
  
  return(list(df))
}
stopCluster(cl)

#process results
survmat = survmat[sapply(survmat, is, 'data.frame')]
survdf = do.call(rbind, survmat)

#colc data
msigdb_annot = data.frame(
  'Signature' = names(gsc),
  'Category' = sapply(lapply(gsc, collectionType), bcCategory),
  'SubCategory' = sapply(lapply(gsc, collectionType), bcSubCategory),
  'Size' = sapply(lapply(gsc, geneIds), length)
)
colmap = RColorBrewer::brewer.pal(11, "Set3")
names(colmap) = c("archived", "c1", "c2", "c3", "c4", "c5", "c6", "c7", "h", "custom", "c8")
survdf = merge(survdf, msigdb_annot)

#FDR correction
# survdf = ddply(survdf, 'Project', function(x) {
#   x$FDR.Project = p.adjust(x$p, method = 'fdr')
#   return(x)
# })
# survdf = ddply(survdf, c('Project', 'Category'), function(x) {
#   x$FDR.ProjectCategory = p.adjust(x$p, method = 'fdr')
#   return(x)
# })
# survdf = ddply(survdf, c('Project', 'Category', 'SubCategory'), function(x) {
#   x$FDR.ProjectSubCategory = p.adjust(x$p, method = 'fdr')
#   return(x)
# })
saveRDS(survdf, 'data/GDCSurvivalSignatures/FBL_MSigDB_CoxPH.rds')

#tabular version of the data
colannots = colnames(survdf)
survdf$text = apply(survdf[, colannots], 1, function(x) {
  paste(paste(colannots, x, sep = ':'), collapse = '\n')
})

catgs = unique(survdf$Category)
dir.create('data/GDCSurvivalSignatures/FBL_MSigDB')
lapply(catgs, function(x) {
  p1 = ggplot(survdf[survdf$Category %in% x, ], aes(Project, -log10(FDR.ProjectSubCategory), colour = SubCategory)) +
    geom_point(aes(text = text), alpha = 0.5, position = position_dodge(width = 1)) +
    geom_hline(yintercept = -log10(0.01), col = 2, lty = 2) +
    scale_colour_brewer(palette = 'Paired', na.value = '#666666') +
    vissE::bhuvad_theme() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
    )
  p1
  
  pl1 = plotly::ggplotly(p1, dynamicTicks = TRUE, tooltip = 'text')
  htmlwidgets::saveWidget(pl1, str_replace('data/GDCSurvivalSignatures/FBL_MSigDB/FBL_MSigDB_@@.html', '@@', x))
})




p1 = survdf |> 
  group_by(Category) |> 
  mutate(FDR = p.adjust(interaction.p, method = 'fdr'), Project = as.factor(Project)) |> 
  dplyr::ungroup() |> 
  dplyr::filter(Category %in% 'h') |> 
  ggplot(aes(Project, -log10(FDR), colour = Category)) +
    geom_point(aes(text = text), alpha = 0.5) +
    geom_hline(yintercept = -log10(0.01), col = 2, lty = 2) +
    scale_colour_brewer(palette = 'Paired', na.value = '#666666') +
    vissE::bhuvad_theme() +
    theme(
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5)
    )
p1
plotly::ggplotly(p1)

