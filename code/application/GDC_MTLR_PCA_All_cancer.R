library(tidyverse)
library(SummarizedExperiment)
library(singscore)
library(GSEABase)
library(survival)
library(survminer)
library(ggplot2)
library(org.Hs.eg.db)
library(vissE)
library(msigdb)
library(igraph)
library(patchwork)
library(MTLR)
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
ppi = getIMEX()

