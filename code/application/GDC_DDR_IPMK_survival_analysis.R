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

msigdb = appendKEGG(getMsigdb())

#----DNA damage repair gene-sets----
ddr_pathways_greps = c(
  'damage.*repair',
  'dna.*repair',
  'double.*strand.*repair',
  'nucleotide.*excision.*repair',
  '_NER_',
  '_NER$',
  '^NER_',
  'base.*excision.*repair',
  '_BER_',
  '_BER$',
  '^BER_',
  'mismatch.*repair',
  '_MMR_',
  '_MMR$',
  '^MMR_',
  'homologous.*recombination.*repair',
  '_HRR_',
  '_HRR$',
  '^HRR_',
  'nonhomologous.*end.*join.*repair',
  '_NHEJ_',
  '_NHEJ$',
  '^NHEJ_'
)
names(ddr_pathways_greps)[1:3] = 'Misc'
names(ddr_pathways_greps)[-(1:3)] = rep(c('NE', 'BE', 'MM', 'HR', 'NHEJ'), each = 4)

#identify DNA damage repair terms
msigdb_shortdesc = sapply(msigdb, GSEABase::description)
ddr = lapply(ddr_pathways_greps, function(x) {
  grep_names = grep(x, names(msigdb), ignore.case = TRUE)
  # grep_short = grep(gsub('_', '', x), msigdb_shortdesc, ignore.case = TRUE)
  # 
  # return(union(grep_names, grep_short))
  return(grep_names)
})
ddr = sapply(unique(names(ddr)), function(x) unique(unlist(ddr[names(ddr) %in% x])))
#re-classify misc pathways
misc = ddr$Misc
ddr_misc = lapply(ddr_pathways_greps[-(1:3)], function(x) {
  x = gsub('\\.\\*repair', '', x)
  grep_names = grep(x, names(msigdb)[misc], ignore.case = TRUE)
  # grep_short = grep(gsub('_', '', x), msigdb_shortdesc[misc], ignore.case = TRUE)
  # 
  # return(union(grep_names, grep_short))
  return(misc[grep_names])
})
ddr_misc = sapply(unique(names(ddr_misc)), function(x) unique(unlist(ddr_misc[names(ddr_misc) %in% x])))
ddr = sapply(names(ddr), function(x) union(ddr[[x]], ddr_misc[[x]]))
ddr$Misc = setdiff(ddr$Misc, unlist(ddr[-1]))
ddr_map = lapply(ddr, function(x) names(msigdb)[x])
rm(msigdb_shortdesc, misc, ddr_misc, ddr, ddr_pathways_greps)

#remove small and large gene sets
ddr_gsc = msigdb[unique(unlist(ddr_map))]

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
  list(signatureGDCCoxPH(se, ddr_gsc, GeneSetCollection(ipmksig)))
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

p1 = survdf |> 
  filter(!Code %in% 'TARGET-ALL-P1') |> 
  pivot_wider(id_cols = c(Code, Signature, Study, Solid), names_from = c(Type, Parameter), values_from = Statistic) |> 
  group_by(Code) |> 
  mutate(FDR = p.adjust(`Pr(>|z|)_Signature1:Signature2`)) |> 
  ungroup() |> 
  select(!starts_with(c('lower', 'upper', 'Pr'))) |> 
  filter(FDR < 0.1) |> 
  rename_with(~ gsub('coef_', '', .x), .cols = starts_with('coef')) |> 
  mutate(IPMK = if_else(Signature2 < 0, 'Poor', 'Good')) |> 
  ggplot(aes(Code, `Signature1:Signature2`)) +
    geom_jitter(aes(size = -log10(FDR), fill = Signature1, shape = IPMK, text = Signature)) +
    geom_hline(yintercept = 0, lty = 2) +
    scale_fill_distiller(palette = 'PRGn', limits = c(-30, 30), oob = scales::squish) +
    scale_shape_manual(values = c('Good' = 24, 'Poor' = 25)) +
    vissE::bhuvad_theme() +
    labs(x = '', y = 'Interaction coefficient', fill = 'DDR Signature')

#label df
df = data.frame(
  Code = rep(c('TCGA-LGG', 'TARGET-ALL-P2'), each = 2),
  Signature = c(
    'GO_NUCLEOTIDE_EXCISION_REPAIR_DNA_DUPLEX_UNWINDING',
    'GO_NEGATIVE_REGULATION_OF_DOUBLE_STRAND_BREAK_REPAIR_VIA_HOMOLOGOUS_RECOMBINATION',
    'GO_POSITIVE_REGULATION_OF_DOUBLE_STRAND_BREAK_REPAIR_VIA_NONHOMOLOGOUS_END_JOINING',
    'GO_BASE_EXCISION_REPAIR_AP_SITE_FORMATION'
  )
)
df$Label = str_to_sentence(gsub('_', ' ', df$Signature))
df = merge(df, p1$data, all.x = TRUE)

#label specific models
p1 = p1 +
  ggrepel::geom_text_repel(aes(label = str_wrap(Label, 20)), data = df)

#create KM for labelled samples
p_list = alply(df, 1, function(x) {
  gs = ddr_gsc[[x$Signature]]
  setName(gs) = 'DDR'
  signatureSurvivalGDC(gdc_selist[x$Code], c(gs, ipmksig), cutquantile = 0.3) + ggtitle(str_wrap(x$Label, 50))
})

p1 / wrap_plots(p_list, ncol = length(p_list)) + 
  plot_layout(heights = c(2, 1))
ggsave('figures/exploratory/DDR_IPMK.pdf', width = 20, height = 15)
