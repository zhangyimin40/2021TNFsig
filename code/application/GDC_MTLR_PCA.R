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
library(vissE)
library(msigdb)
library(igraph)
library(stringr)
library(doSNOW)
library(snow)
library(plotly)
library(tidyverse)
library(patchwork)
library(MTLR)
library(MOFA2)
library(restools)
library(ComplexHeatmap)

datapath = '/stornext/General/data/academic/lab_davis/bhuva.d/data'
source('code/raw_code/GDC_signature_survival_functions.R')
source('code/final_code/GDC_signature_survival_functions.R')

#----params----
numpc = 50
drug_target = 'IPMK'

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
ppi = getIMEX(inferred = TRUE)

#----PCA----
#gather OS data
brca_se = gdc_selist$`TCGA-BRCA`
brca_se = brca_se[, !brca_se$is_ffpe & brca_se$gender %in% 'female']
brca_os = createGDCSurv(brca_se)

#learn reduced rep
set.seed(36)
# pc = scater::calculatePCA(assay(brca_se, 2), ncomponents = numpc, ntop = Inf)
pc = prcomp(t(assay(brca_se, 2)))

#create data
mtlr_df = as.data.frame(pc$x[, 1:numpc])
mtlr_df$os = brca_os
mtlr_df$age = brca_se$age_at_diagnosis
mtlr_df$Gene = assay(brca_se, 2)[drug_target, ]
colnames(mtlr_df)[ncol(mtlr_df)] = drug_target

#create formula
pc_intact = paste(colnames(pc$x)[1:numpc], drug_target, sep = ' * ')
f = as.formula(paste0('os ~ ', paste(c(pc_intact, 'age'), collapse = ' + ')))

#run analysis
m1 = mtlr(f, data = mtlr_df)
plot(m1, numfeatures = 8)$data |> 
  mutate(time = as.numeric(time) / 365) |> 
  ggplot(aes(time, value, colour = variable)) +
    geom_point() +
    geom_line(size = 1) +
    geom_hline(yintercept = 0, col = 'gray80') +
    geom_vline(xintercept = 5, col = 2, lty = 2) +
    scale_colour_brewer(palette = 'Paired') +
    labs(x = 'Event time', y = 'MTLR weight', colour = 'Feature') +
    vissE::bhuvad_theme()

#add AUCS to se
brca_se = brca_se[, rownames(m1$x)]
brca_se$AUCS = colSums(MTLR:::predict.mtlr(m1)[, -1])

#assess importance in predicting early survival
all_rank = plot(m1, numfeatures = ncol(m1$weight_matrix) - 1)$data |> 
  mutate(time = as.numeric(time) / 365) |> 
  group_by(variable) |> 
  summarise(value = sum(abs(value))) |> 
  mutate(value = rank(-value))
early_rank = plot(m1, numfeatures = ncol(m1$weight_matrix) - 1)$data |> 
  mutate(time = as.numeric(time) / 365) |> 
  filter(time < 3) |> 
  group_by(variable) |> 
  summarise(value = sum(abs(value))) |> 
  mutate(value = rank(-value))
late_rank = plot(m1, numfeatures = ncol(m1$weight_matrix) - 1)$data |> 
  mutate(time = as.numeric(time) / 365) |> 
  filter(time > 3) |> 
  group_by(variable) |> 
  summarise(value = sum(abs(value))) |> 
  mutate(value = rank(-value))
surv_rank = merge(merge(all_rank, early_rank, by = 'variable'), late_rank, by = 'variable')
colnames(surv_rank) = c('feature', 'rank.all', 'rank.early', 'rank.late')
rm(all_rank, early_rank, late_rank)

#----filter and prioritise----
stratify <- function(x, qtthresh = 0.3) {
  stopifnot(qtthresh < 0.5)
  
  qs = quantile(x, c(qtthresh, 1 - qtthresh))
  st = rep(NA, length(x))
  st[x > qs[2]] = 'Hi'
  st[x < qs[1]] = 'Lo'
  
  return(st)
}

#compute area under a survival curve from MTLR
computeAUCS <- function(mtlr_model) {
  #make prediction
  pred = MTLR:::predict.mtlr(mtlr_model)
  
  #separate time from survival
  time = pred[, 1]
  pred = pred[, -1]
  
  #normalise time
  time = time / max(time)
  
  #compute area using trapezium rule: sum(h*(a+b)/2)
  aucs = colSums(diff(time) * (pred[-1, ] + pred[-nrow(pred), ])/2)
  names(aucs) = rownames(mtlr_model$x)
  
  return(aucs)
}

plotSurvCurve <- function(mtlr_model, pc_num = 1, qtthresh = 0.3) {
  #make prediction
  pred = MTLR:::predict.mtlr(mtlr_model)
  colnames(pred) = c('time', rownames(mtlr_model$x))
  pred = pred |>
    pivot_longer(!time, names_to = 'SampleID', values_to = 'Survival')
  
  #extract training features and generate survival function plot
  cbind(mtlr_model$x) |> 
    as.data.frame() |> 
    rownames_to_column(var = 'SampleID') |> 
    select(paste0('PC', pc_num), SampleID, drug_target) |> 
    #split data based on PC and target gene expression
    mutate(across(!c(SampleID), ~ stratify(.x, qtthresh))) |> 
    drop_na() |> 
    mutate(across(starts_with('PC'), ~ paste0('PC', pc_num, ' ^ ', .x)),
           across(starts_with(drug_target), ~ paste0(drug_target, ' ^ ', .x))) |> 
    unite('Group', !SampleID, sep = ':') |> 
    #add survival prediction
    left_join(pred) |> 
    mutate(time = time / 365.25) |> 
    group_by(Group, time) |>
    #combine function across groups
    mutate(Group = sprintf('%s~plain("(n = %d)")', Group, n())) |> 
    ungroup() |> 
    #plot
    ggplot(aes(time, Survival, group = SampleID, colour = Group)) +
      geom_line(alpha = 0.5) +
      facet_wrap(~ Group, labeller = labeller(Group = label_parsed)) +
      scale_colour_brewer(
        palette = 'Paired',
        label = function(breaks) {
          parse(text = breaks)
        },
        guide = guide_legend(ncol = 2,
                             title = '')
      ) +
      labs(x = 'Time (years)', y = 'Survival') +
      vissE::bhuvad_theme() +
      theme(legend.position = 'none')
}

#summarise survival explanation of interaction terms
surv_explained = cbind(m1$x, 'AUCS' = computeAUCS(m1)) |> 
  as.data.frame() |> 
  rownames_to_column(var = 'SampleID') |> 
  select(colnames(pc$x)[1:numpc], drug_target, AUCS) |> 
  mutate(across(!AUCS, ~ stratify(.x, 0.3))) |> 
  pivot_longer(!c(AUCS, !!drug_target), names_to = 'PCName', values_to = 'PCQuantile') |> 
  group_by(pick(!AUCS)) |> 
  drop_na() |> 
  summarise(AvgAUCS = median(AUCS)) |> 
  ungroup() |> 
  pivot_wider(
    PCName,
    names_from = c(!!drug_target, PCQuantile),
    names_glue = sprintf('%s:{%s}_PC:{PCQuantile}', drug_target, drug_target),
    values_from = AvgAUCS
  )

#----generate heatmap----
survmat = as.matrix(surv_explained[, -1])
rownames(survmat) = surv_explained$PCName
colmap_aucs = circlize::colorRamp2(seq(min(survmat), max(survmat), length.out = 10), scico::scico(10, palette = 'tokyo'))

#add annotation for pc weight from MTLR (sum weight?)

#heatmap
hm = Heatmap(
  t(survmat),
  col = colmap_aucs,
  name = 'AUCS'
)
hm

#----vissE----
gsc = subsetCollection(msigdb, c('h', 'c8'), c('GO:BP', 'GO:MF', 'GO:CC', 'CP:KEGG', 'CP:REACTOME', 'CP:BIOCARTA', 'CP:WIKIPATHWAYS', 'CP:PID'))

#extract factor weights
pc_wts = pc$rotation[, 1:numpc]

#score
gsc = gsc[sapply(gsc, function(x) sum(geneIds(x) %in% rownames(pc_wts)) >= 5)]
franks = rankGenes(pc_wts)
pc_fsea = multiScore(franks, gsc)$Scores

fct = 5
ptsz = 0.3
#prepare data
fct_weights = pc_wts[, fct]
fct_proj = pc$x[, fct]
fct_sc = pc_fsea[, fct]
siggs = gsc[names(fct_sc)[abs(fct_sc) > 0.2]]

#vissE computation
gs_ovnet = computeMsigNetwork(computeMsigOverlap(siggs, thresh = 0.2), siggs)
#identify clusters
grps = cluster_walktrap(gs_ovnet)
#extract clustering results
grps = igraph::groups(grps)
#sort by stat
sortstat = ldply(grps, function(x) {
  gsc.stat = median(abs(fct_sc[x]))
  size.stat = length(x)
  return(c(gsc.stat, size.stat))
})[, -1]
sortstat = apply(apply(sortstat, 2, rank), 1, prod)
grps = grps[order(sortstat, decreasing = TRUE)]
#remove small groups
grps = grps[sapply(grps, length) >= 5]

ix = 1:min(12, length(grps))
set.seed(36) #set seed for reproducible layout
#plot the top 12 clusters
p1 = plotMsigNetwork(gs_ovnet, markGroups = grps[ix], genesetStat = fct_sc, rmUnmarkedGroups = TRUE) + labs(fill = 'ES', title = sprintf('Factor %s', fct))
#compute word clouds
p2 = plotMsigWordcloud(siggs, grps[ix], type = 'Name')
#compute gene-level stats
p3 = plotGeneStats(fct_weights, siggs, grps[ix]) +
  geom_hline(yintercept = 0, colour = 2, lty = 2) +
  labs(y = 'Weight')
p4 = plotMsigPPI(ppi, siggs, grps[ix], fct_weights, statName = 'Weight')
# p5 = 
print(p1 + p2 + p3 + p4 + plot_layout(2, 2))



#----misc----
# cbind(m1$x, 'AUCS' = colSums(predict(m1)[, -1])) |> 
#   as.data.frame() |> 
#   ggplot(aes(x = AUCS)) +
#     geom_smooth(aes(y = PC24), colour = 1) +
#     geom_smooth(aes(y = IPMK), colour = 2) +
#     geom_smooth(aes(y = `IPMK:PC24`), colour = 3) +
#     vissE::bhuvad_theme()
# 
# #scHOT
# schot = scHOT_buildFromMatrix(
#   rbind(t(m1$x), 'AUCS' = brca_se$AUCS),
#   cellData = cbind(colData(brca_se), 'IPMK' = assay(brca_se, 2)['IPMK', ]),
#   positionType = 'trajectory',
#   positionColData = 'IPMK'
# )
# pairs = cbind(colnames(pc), 'AUCS')
# schot = scHOT(schot,
#               testingScaffold = pairs,
#               higherOrderFunction = weightedSpearman,
#               higherOrderFunctionType = "weighted",
#               numberPermutations = 1)
# plotHigherOrderSequence(schot, c('PC3_AUCS', 'PC5_AUCS', 'PC24_AUCS', 'PC11_AUCS', 'PC13_AUCS', 'PC14_AUCS'))

# #----NMF----
# #learn reduced rep
# set.seed(36)
# mat = pmax(assay(brca_se, 2), 0)
# nmf = scater::calculateNMF(mat, ncomponents = 50)
# colnames(nmf) = paste0('NMF', seq_len(ncol(nmf)))
# 
# #create data
# mtlr_df = as.data.frame(nmf)
# mtlr_df$os = brca_os
# mtlr_df$age = brca_se$age_at_diagnosis
# mtlr_df$IPMK = assay(brca_se, 2)['IPMK', ]
# 
# #create formula
# pc_intact = paste(colnames(nmf), 'IPMK', sep = ' * ')
# f = as.formula(paste0('os ~ ', paste(c(pc_intact, 'age'), collapse = ' + ')))
# 
# m1 = mtlr(f, data = mtlr_df)
# plot(m1, numfeatures = 8)$data |> 
#   mutate(time = as.numeric(time) / 365) |> 
#   ggplot(aes(time, value, colour = variable)) +
#     geom_point() +
#     geom_line(size = 1) +
#     geom_hline(yintercept = 0, col = 'gray80') +
#     geom_vline(xintercept = 5, col = 2, lty = 2) +
#     scale_colour_brewer(palette = 'Paired') +
#     labs(x = 'Event time', y = 'MTLR weight', colour = 'Feature') +
#     vissE::bhuvad_theme()
# 
# plot(m1, numfeatures = ncol(m1$weight_matrix) - 1)$data |> 
#   mutate(time = as.numeric(time) / 365) |> 
#   filter(time < 3) |> 
#   group_by(variable) |> 
#   summarise(value = sum(abs(value))) |> 
#   arrange(-value)
