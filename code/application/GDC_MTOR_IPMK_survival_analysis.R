library(SummarizedExperiment)
library(plyr)
library(singscore)
library(GSEABase)
library(survival)
library(survminer)
library(singscore)
library(ggplot2)
library(ggalt)
library(org.Hs.eg.db)
library(foreach)
library(doSNOW)
library(msigdb)
library(stringr)
library(doSNOW)
library(snow)
library(plotly)
library(tidyverse)
library(patchwork)

datapath = '/stornext/General/data/academic/lab_davis/bhuva.d/data'
source('code/raw_code/GDC_signature_survival_functions.R')
source('code/final_code/GDC_signature_survival_functions.R')

#----load data and functions----
gdc_selist = readRDS(file.path(datapath, 'easy_load', 'GDC_ALL_SE.rds'))
gdc_selist = gdc_selist[sapply(gdc_selist, function(se)
  all(c('days_to_death', 'days_to_last_follow_up', 'vital_status') %in% colnames(colData(se))))]

#convert IDs
gdc_selist = lapply(gdc_selist, function(se) {
  gnames = rowData(se)$external_gene_name
  dups = unique(gnames[duplicated(gnames)])
  se = se[!gnames %in% dups, ]
  rownames(se) = rowData(se)$external_gene_name
  return(se)
})

#load dataset annotations
gdc_annot = read.csv('data/GDC_codes.csv')

#load MSigDB
msigdb = appendKEGG(getMsigdb(version = '7.2'))

#----MTOR gene-sets----
#search gene-set names using regex
gsc_names = grep('mtor|mtorc', names(msigdb), ignore.case = TRUE, value = TRUE)
gsc = msigdb[gsc_names]

#custom sigs
ipmksig = GeneSet('IPMK', setName = 'IPMK')
# signatureSurvivalGDC(gdc_selist, ipmksig, 0.3)

#----perform CoxPH analysis----
cl = makeCluster(10, outfile = '')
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
  list(signatureGDCCoxPH(se, gsc, GeneSetCollection(ipmksig)))
}
stopCluster(cl)

#prepare and annotate results
names(survmat) = names(gdc_selist)
survdf = ldply(survmat, .id = 'Code')[, -3]
colnames(survdf)[2] = 'Signature'
survdf = merge(survdf, gdc_annot)

#----summarise and visualise results----
survdf |> 
  filter(!Code %in% 'TARGET-ALL-P1') |> 
  filter(Parameter %in% 'Signature1:Signature2') |> 
  pivot_wider(id_cols = c(Code, Signature, Study, Solid), names_from = Type, values_from = Statistic) |> 
  group_by(Code) |> 
  mutate(FDR = p.adjust(`Pr(>|z|)`)) |>
  filter(FDR < 0.1) |> 
  ggplot(aes(Code, coef, colour = -log10(FDR))) +
    geom_jitter(aes(size = -log10(FDR), text = Signature)) +
    geom_hline(yintercept = 0, lty = 2) +
    scico::scale_colour_scico(palette = 'tokyo', end = 0.9) +
    vissE::bhuvad_theme() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

gsc_ctype = data.frame('Signature' = names(gsc),
                       'Type' = paste(
                         sapply(sapply(gsc, collectionType), bcCategory),
                         sapply(sapply(gsc, collectionType), bcSubCategory),
                         sep = ':'
                       ))
survdf |> 
  filter(!Code %in% 'TARGET-ALL-P1') |> 
  filter(Parameter %in% 'Signature1:Signature2') |> 
  pivot_wider(id_cols = c(Code, Signature, Study, Solid), names_from = Type, values_from = Statistic) |> 
  left_join(gsc_ctype) |> 
  mutate(Type = if_else(is.na(Type), 'Other', Type)) |> 
  group_by(Code) |> 
  mutate(FDR = p.adjust(`Pr(>|z|)`)) |>
  ggplot(aes(Code, -log10(FDR), colour = Type)) +
    geom_jitter(aes(text = Signature), size = 3, alpha = 0.5) +
    geom_hline(yintercept = -log10(0.1), lty = 2) +
    scale_colour_brewer(palette = 'Set2', na.value = 'gray80') +
    vissE::bhuvad_theme() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

#create KM for labelled samples
df = survdf |> 
  filter(!Code %in% 'TARGET-ALL-P1') |> 
  filter(Parameter %in% 'Signature1:Signature2') |> 
  pivot_wider(id_cols = c(Code, Signature, Study, Solid), names_from = Type, values_from = Statistic) |> 
  group_by(Code) |> 
  mutate(FDR = p.adjust(`Pr(>|z|)`)) |>
  filter(FDR < 0.1) |>
  mutate(Signature = as.character(Signature))

p_list = alply(df, 1, function(x) {
  #select genesets
  gs = gsc[grepl(x$Signature, names(gsc))]
  
  #rename genesets
  if (length(gs) == 1) {
    setName(gs[[1]]) = 'mTOR'
  } else {
    setName(gs[[1]]) = 'mTOR_UP'
    setName(gs[[2]]) = 'mTOR_DN'
  }
  
  gslab = str_to_sentence(gsub('_', ' ', x$Signature))
  tryCatch(
    signatureSurvivalGDC(gdc_selist[x$Code], c(gs, ipmksig), cutquantile = 0.3) + ggtitle(str_wrap(gslab, 50)),
    error = function(e) x$Signature
  )
})
names(p_list) = df$Signature

pdf('figures/exploratory/IMPK_mTOR_KMplots.pdf', width = 7, height = 7)
p_list
dev.off()
