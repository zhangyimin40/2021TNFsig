source('code/raw_code/GDC_signature_survival_functions.R')
library(stringr)
library(iterators)
library(tidyverse)
library(vissE)
library(igraph)
library(scico)
library(ggplot2)
library(scales)

#----load custom signatures----
#load signatures - Thiery EMT
thiery_emt = read.csv(
  file.path(
    datapath,
    'gene_signatures/Thiery_EMTsignature_both_tumour_cellLine_EntrezIDs.txt'
  ),
  sep = '\t'
)
genesigs = c()
genelist = as.character(thiery_emt$officialSymbol)[thiery_emt$epiMes_cellLine %in% 'epi']
genelist = genelist[!is.na(genelist)]
genesigs = c(genesigs, list(GeneSet(setName = 'EPITHELIAL_CELLLINE', geneIds =
                                      unique(genelist))))
genelist = as.character(thiery_emt$officialSymbol )[thiery_emt$epiMes_cellLine %in% 'mes']
genelist = genelist[!is.na(genelist)]
genesigs = c(genesigs, list(GeneSet(setName = 'MESENCHYMAL_CELLLINE', geneIds =
                                      unique(genelist))))
genelist = as.character(thiery_emt$officialSymbol)[thiery_emt$epiMes_tumor %in% 'epi']
genelist = genelist[!is.na(genelist)]
genesigs = c(genesigs, list(GeneSet(setName = 'EPITHELIAL_TUMORS', geneIds =
                                      unique(genelist))))
genelist = as.character(thiery_emt$officialSymbol )[thiery_emt$epiMes_tumor %in% 'mes']
genelist = genelist[!is.na(genelist)]
genesigs = c(genesigs, list(GeneSet(setName = 'MESENCHYMAL_TUMORS', geneIds =
                                      unique(genelist))))

tgfb_sig = read.csv(file.path(datapath, 'gene_signatures', 'Foroutan2016_TGFb_EMT_signature_upDown.txt'), sep = '\t', row.names = 1)
genelist = tgfb_sig$Symbol[tgfb_sig$upDown %in% 'up']
genelist = genelist[!is.na(genelist)]
genesigs = c(genesigs, list(GeneSet(setName = 'FOROUTAN_TGFB_EMT_UP', geneIds =
                                      unique(genelist))))
genelist = tgfb_sig$Symbol[tgfb_sig$upDown %in% 'down']
genelist = genelist[!is.na(genelist)]
genesigs = c(genesigs, list(GeneSet(setName = 'FOROUTAN_TGFB_EMT_DN', geneIds =
                                      unique(genelist))))
genesigs = lapply(genesigs, function(x) {
  x@geneIdType = SymbolIdentifier()
  return(x)
})

#load NK signature
nksig = read.csv('https://raw.githubusercontent.com/DavisLaboratory/NK_scoring/master/R%20implementation/data/Cursons_Guimaraes_NKsignature_CIR_2019.csv')
nksig = nksig$HGNC.Symbol[nksig[, 'Cursons.Guimaraes.sigGene']]
nksig = GeneSet(nksig, setName = 'Cursons-Guimares NK')
nksig@geneIdType = SymbolIdentifier()

#----covert Ensembl IDs to Gene symbols----
#filter out datasets
gdc_selist = gdc_selist[sapply(gdc_selist, function(se)
  all(c('days_to_death', 'days_to_last_follow_up', 'vital_status') %in% colnames(colData(se))))]
gdc_selist = lapply(gdc_selist, function(se) {
  syms = rowData(se)$external_gene_name
  dups = syms[duplicated(syms)]
  se = se[!syms %in% dups, ]
  rownames(se) = rowData(se)$external_gene_name
  
  return(se)
})

#----Associate with survival analysis----
msigdb = appendKEGG(getMsigdb())
gsc = GeneSetCollection(c(nksig, genesigs, msigdb))

#get gsc names
gsc_names = sapply(gsc, setName)
gsc_names_uq = unique(str_remove(gsc_names, '_UP$|_DN$'))

#survival analysis
cl = makeCluster(43, outfile = '')
registerDoSNOW(cl)

survmat = foreach(
  se = iter(gdc_selist),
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
  names(gsc_names_uq) = gsc_names_uq
  
  sedf = ldply(gsc_names_uq, function(gsname) {
    #exctract UP/DN pairs where relevant
    sigs = gsc[grepl(paste0('^', gsname, '(_UP|_DN)?$'), gsc_names)]
    
    #use one of UP/DN pair as geneset name
    gsname = setName(sigs[[1]])
    #If only UP or DN geneset present (not pair) remove suffix
    if (length(sigs) == 1) {
      setName(sigs[[1]]) = str_remove(gsname, '_UP|_DN')
    }
    
    #compute survival
    df = tryCatch(
      {
        stopifnot(any(geneIds(sigs[[1]]) %in% rownames(se)))
        sc = sigScore(se, sigs, knownDirection = FALSE)
        suppressMessages(calcGDCCoxPHSingle(se, sc))
      },
      error = function(e)
        return(data.frame())
    )
    
    return(df)
  }, .id = 'Signature')
  return(list(sedf))
}
names(survmat) = names(gdc_selist)

stopCluster(cl)

#process results
survmat = survmat[sapply(survmat, length) == 3]
for (p in names(survmat))
  survmat[[p]]$Project = p
survdf = do.call(rbind, survmat)
rownames(survdf) = NULL

#add geneset annotations
catg = sapply(gsc, function(gs) {
  x = tryCatch(bcCategory(collectionType(gs)), error = function(e) return('custom'))
  names(x) = setName(gs)
  return(x)
})
subcatg = sapply(gsc, function(gs) {
  x = tryCatch(bcSubCategory(collectionType(gs)), error = function(e) return('custom'))
  names(x) = setName(gs)
  return(x)
})
gslens = sapply(lapply(gsc, geneIds), length)
names(gslens) = sapply(gsc, setName)

survdf$Category = catg[survdf$Signature]
survdf$SubCategory = subcatg[survdf$Signature]
survdf$Size = gslens[survdf$Signature]

saveRDS(survdf, 'data/GDCSurvivalSignatures/GDCSurvivalSignatures_Undirected.rds')
survdf = readRDS('data/GDCSurvivalSignatures/GDCSurvivalSignatures.rds')

#----plot liver----
liverdf = survdf |> 
  filter(Project %in% 'TCGA-LIHC') |> 
  filter(Category %in% c('h', 'c2', 'c5')) |> 
  filter(!SubCategory %in% c('HPO', 'CGP', 'CP')) |> 
  mutate(FDR = p.adjust(cluster.p, method = 'fdr')) |> 
  filter(FDR < 0.2)

#gene-set stats
gsStats = liverdf$cluster.coef
names(gsStats) = liverdf$Signature

#create network
siggs = intersect(names(gsc), liverdf$Signature)
ovdf = computeMsigOverlap(gsc[siggs])
ig = computeMsigNetwork(ovdf, gsc)

#clusters
grps = groups(cluster_walktrap(ig))
grps = grps[order(sapply(grps, length), decreasing = TRUE)]

p1 = plotMsigNetwork(ig, grps[1:12], genesetStat = gsStats) +
  scale_fill_scico(palette = 'cork', limits = c(-10, 10), oob = squish) +
  labs(fill = 'CoxPH coefficient')
p2 = plotMsigWordcloud(gsc, grps[1:12])
p3 = vissE:::plotMsigPPI(gsc, grps[1:12], confThresh = 0.5)
ggpubr::ggarrange(p2, p1, p3, common.legend = TRUE, legend = 'bottom', ncol = 3)
