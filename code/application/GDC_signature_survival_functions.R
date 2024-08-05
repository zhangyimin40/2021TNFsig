# library(SummarizedExperiment)
# library(plyr)
# library(singscore)
# library(GSEABase)
# library(survival)
# library(survminer)
# library(singscore)
# library(ggplot2)
# library(ggalt)
# library(org.Hs.eg.db)
# library(foreach)
# library(doSNOW)
# library(msigdb)
# 
# datapath = '/stornext/General/data/academic/lab_davis/bhuva.d/data'
# gdc_selist = readRDS(file.path(datapath, 'easy_load', 'GDC_ALL_SE.rds'))

calcGDCSurvival <- function(se, cluster) {
  #----survival analysis----
  #code from TCGAbiolinks::TCGAanalyze_survival
  #compute survival
  cdata = colData(se)
  if (!all(c("vital_status", "days_to_death", "days_to_last_follow_up") %in%
           colnames(cdata))) {
    stop("Columns vital_status, days_to_death and  days_to_last_follow_up should be in annotations")
  }
  
  notDead = is.na(cdata$days_to_death)
  if (any(notDead == TRUE)) {
    cdata[notDead, "days_to_death"] = cdata[notDead, "days_to_last_follow_up"]
  }
  if (length(cdata[which((cdata[, "days_to_death"] < 0) == TRUE), 
                   "sample"]) > 0 & "sample" %in% colnames(cdata)) {
    message("Incosistencies in the data were found. The following samples have a negative days_to_death value:")
    message(paste(cdata[which((cdata[, "days_to_death"] < 
                                 0) == T), "sample"], collapse = ", "))
  }
  if (any(is.na(cdata[, "days_to_death"])) & "sample" %in% 
      colnames(cdata)) {
    message("Incosistencies in the data were found. The following samples have a NA days_to_death value:")
    message(paste(cdata[is.na(cdata[, "days_to_death"]), "sample"], 
                  collapse = ", "))
  }
  
  #create survival data structure
  cdata$s = grepl("dead|deceased", cdata$vital_status, ignore.case = TRUE)
  cdata$cluster = as.factor(cluster)
  cdata = cdata[, c("days_to_death", "s", "cluster")]
  
  #need to use do.call otherwise surv_pvalue doesn't work
  f = as.formula("Surv(days_to_death, s) ~ cluster")
  sfit = do.call(survfit, list(formula = f, data = cdata))
  
  #create df
  strata = sfit$strata
  names(strata) = gsub('cluster=', '', names(strata))
  strata = rep(names(strata), times = strata)
  plotdf = data.frame(
    'Time' = sfit$time,
    'surv' = sfit$surv,
    'Event' = sfit$n.censor,
    'lower' = sfit$lower,
    'upper' = sfit$upper,
    'Group' = strata,
    'p' = surv_pvalue(sfit, data = cdata)$pval,
    'p_txt' = surv_pvalue(sfit, data = cdata)$pval.txt
  )
  plotdf = plotdf[!is.na(plotdf$lower), ]
  stopifnot(all(table(plotdf$Group) > 1))
  
  return(plotdf)
}

calcGDCCoxPH <- function(se, cluster1, cluster2) {
  #----survival analysis----
  #code from TCGAbiolinks::TCGAanalyze_survival
  #compute survival
  cdata = colData(se)
  if (!all(c("vital_status", "days_to_death", "days_to_last_follow_up") %in%
           colnames(cdata))) {
    stop("Columns vital_status, days_to_death and  days_to_last_follow_up should be in annotations")
  }
  
  notDead = is.na(cdata$days_to_death)
  if (any(notDead == TRUE)) {
    cdata[notDead, "days_to_death"] = cdata[notDead, "days_to_last_follow_up"]
  }
  if (length(cdata[which((cdata[, "days_to_death"] < 0) == TRUE), 
                   "sample"]) > 0 & "sample" %in% colnames(cdata)) {
    message("Incosistencies in the data were found. The following samples have a negative days_to_death value:")
    message(paste(cdata[which((cdata[, "days_to_death"] < 
                                 0) == T), "sample"], collapse = ", "))
  }
  if (any(is.na(cdata[, "days_to_death"])) & "sample" %in% 
      colnames(cdata)) {
    message("Incosistencies in the data were found. The following samples have a NA days_to_death value:")
    message(paste(cdata[is.na(cdata[, "days_to_death"]), "sample"], 
                  collapse = ", "))
  }
  
  #create survival data structure
  cdata$s = grepl("dead|deceased", cdata$vital_status, ignore.case = TRUE)
  cdata$cluster1 = cluster1
  cdata$cluster2 = cluster2
  
  #need to use do.call otherwise surv_pvalue doesn't work
  if (length(unique(cdata$gender)) == 1)
    f = as.formula("Surv(days_to_death, s) ~ age_at_diagnosis + cluster1 * cluster2")
  else
    f = as.formula("Surv(days_to_death, s) ~ gender + age_at_diagnosis + cluster1 * cluster2")
  cphfit = do.call(coxph, list(formula = f, data = cdata))
  
  #create df
  pvals = summary(cphfit)$coefficients[-(1:2), 5] #----USE names instead of indices----
  coefs = coef(cphfit)[-(1:2)] #----USE names instead of indices----
  names(pvals) = c('cluster1.p', 'cluster2.p', 'interaction.p')
  names(coefs) = c('cluster1.coef', 'cluster2.coef', 'interaction.coef')
  
  #create df
  survdf = data.frame(as.list(pvals), as.list(coefs))
  
  return(survdf)
}

calcGDCCoxPHSingle <- function(se, cluster) {
  #----survival analysis----
  #code from TCGAbiolinks::TCGAanalyze_survival
  #compute survival
  cdata = colData(se)
  if (!all(c("vital_status", "days_to_death", "days_to_last_follow_up") %in%
           colnames(cdata))) {
    stop("Columns vital_status, days_to_death and days_to_last_follow_up should be in annotations")
  }
  
  notDead = is.na(cdata$days_to_death)
  if (any(notDead == TRUE)) {
    cdata[notDead, "days_to_death"] = cdata[notDead, "days_to_last_follow_up"]
  }
  if (length(cdata[which((cdata[, "days_to_death"] < 0) == TRUE), 
                   "sample"]) > 0 & "sample" %in% colnames(cdata)) {
    message("Incosistencies in the data were found. The following samples have a negative days_to_death value:")
    message(paste(cdata[which((cdata[, "days_to_death"] < 
                                 0) == T), "sample"], collapse = ", "))
  }
  if (any(is.na(cdata[, "days_to_death"])) & "sample" %in% 
      colnames(cdata)) {
    message("Incosistencies in the data were found. The following samples have a NA days_to_death value:")
    message(paste(cdata[is.na(cdata[, "days_to_death"]), "sample"], 
                  collapse = ", "))
  }
  
  #create survival data structure
  cdata$s = grepl("dead|deceased", cdata$vital_status, ignore.case = TRUE)
  cdata$cluster = cluster
  
  #need to use do.call otherwise surv_pvalue doesn't work
  if (length(na.omit(unique(cdata$gender))) == 1)
    f = as.formula("Surv(days_to_death, s) ~ age_at_diagnosis + cluster")
  else
    f = as.formula("Surv(days_to_death, s) ~ gender + age_at_diagnosis + cluster")
  cphfit = do.call(coxph, list(formula = f, data = cdata))
  
  #create df
  pvals = summary(cphfit)$coefficients['cluster', 5]
  coefs = coef(cphfit)['cluster']
  names(pvals) = c('cluster.p')
  names(coefs) = c('cluster.coef')
  
  #create df
  survdf = data.frame(as.list(pvals), as.list(coefs))
  
  return(survdf)
}

plotGDCSurvival <- function(survdf_list) {
  plotdf = ldply(survdf_list, .id = 'Project')
  
  #order by pvals
  pvaldf = base::unique(plotdf[, c('Project', 'p')])
  plotdf$Project = factor(plotdf$Project, pvaldf$Project[order(pvaldf$p)])
  
  #add counts
  plotdf = ddply(plotdf, 'Group', function (x) {
    x$Group = paste0(x$Group, '~', 'plain("(n=', nrow(x), ')")')
    return(x)
  })
  
  #pvalue annotations
  annotdf = base::unique(plotdf[, c('Project', 'p_txt')])
  annotdf$Group = plotdf$Group[1]
  
  p1 = ggplot(plotdf, aes(Time / 1000, surv, colour = Group, fill = Group)) +
    geom_ribbon(
      aes(ymin = lower, ymax = upper),
      colour = NA,
      alpha = 0.25,
      stat = 'stepribbon',
      show.legend = FALSE
    ) +
    geom_step() +
    geom_point(data = plotdf[plotdf$Event != 0, ],
               shape = '+',
               size = 5) +
    geom_text(
      aes(x = -Inf, y = -Inf, label = p_txt),
      hjust = -0.1,
      vjust = -1,
      colour = 'black',
      data = annotdf,
      show.legend = FALSE
    ) +
    facet_wrap(~ Project, scales = 'free_x') +
    xlab('Time (1000 days)') +
    scale_y_continuous(limits = c(0, 1),
                       name = 'Survival probability',
                       breaks = c(0, 0.5, 1)) +
    scale_colour_brewer(
      palette = 'Set2',
      aesthetics = c('colour', 'fill'),
      label = function(breaks) {
        parse(text = breaks)
      },
      guide = guide_legend(
        override.aes = list(shape = '+', linetype = 1),
        ncol = 2,
        title = ''
      )
    ) +
    guides(fill = guide_none()) +
    vissE::bhuvad_theme() +
    theme(legend.position = 'bottom')
  
  return(p1)
}

sigScore <- function(se, sig, ...) {
  #convert single signatures to a list
  if (!is.list(sig))
    sig = list(sig)
  
  #determine up/dn pairs and separate
  signames = sapply(sig, setName)
  names(sig) = signames
  signames = gsub('_UP$|_DN$', '', signames)
  sig = lapply(sig, function(x) {
    setName(x) = gsub('_UP$|_DN$', '', setName(x))
    return(x)
  })
  signames = table(signames)
  
  sig_single = names(signames)[signames == 1]
  sig_paired = names(signames)[signames == 2]
  
  #compute ranks
  eranks = rankGenes(assay(se, 'logFPKM'))
  scmat = c()
  
  #compute scores for single signatures
  if (length(sig_single) > 0) {
    scmat = cbind(scmat, t(multiScore(eranks, sig[sig_single], ...)$Scores))
  }
  
  #compute scores for paired signatures
  if (length(sig_paired) > 0) {
    sig_up = paste0(sig_paired, '_UP')
    sig_dn = paste0(sig_paired, '_DN')
    scmat = cbind(scmat, t(multiScore(eranks, sig[sig_up], sig[sig_dn], ...)$Scores))
  }
  
  return(as.numeric(scmat))
}

sigStratify <- function(se, sig, cutquantile = 0.3, ...) {
  #convert single signatures to a list
  if (!is.list(sig))
    sig = list(sig)
  
  #determine up/dn pairs and separate
  signames = sapply(sig, setName)
  names(sig) = signames
  signames = gsub('_UP$|_DN$', '', signames)
  sig = lapply(sig, function(x) {
    setName(x) = gsub('_UP$|_DN$', '', setName(x))
    return(x)
  })
  signames = table(signames)
  
  sig_single = names(signames)[signames == 1]
  sig_paired = names(signames)[signames == 2]
  
  #compute ranks
  eranks = rankGenes(assay(se, 'logFPKM'))
  scmat = c()
  
  #compute scores for single signatures
  if (length(sig_single) > 0) {
    scmat = cbind(scmat, t(multiScore(eranks, sig[sig_single], ...)$Scores))
  }
  
  #compute scores for paired signatures
  if (length(sig_paired) > 0) {
    sig_up = paste0(sig_paired, '_UP')
    sig_dn = paste0(sig_paired, '_DN')
    scmat = cbind(scmat, t(multiScore(eranks, sig[sig_up], sig[sig_dn], ...)$Scores))
  }
  
  grps = apply(scmat, 2, function(x) {
    grp = rep(NA, length(x))
    grp[x < quantile(x, cutquantile)] = 'Low'
    grp[x > quantile(x, 1 - cutquantile)] = 'High'
    return(grp)
  })
  grps[rowSums(is.na(grps)) != 0, ] = NA
  
  for (i in 1:ncol(grps)) {
    grps[!is.na(grps[, i]), i] = paste(colnames(grps)[i], grps[!is.na(grps[, i]), i])
  }
  comb_grps = apply(grps, 1, paste, collapse = '/')
  comb_grps[is.na(grps[, 1])] = NA
  
  return(comb_grps)
}

signatureSurvivalGDC <- function(selist, sig, cutquantile = 0.3, ...) {
  survdfs = lapply(names(selist), function(project) {
    tryCatch({
      se = selist[[project]]
      scstrata = sigStratify(se, sig, cutquantile, ...)
      #reformat strata names
      scstrata = gsub(' ', '~', scstrata)
      scstrata = gsub('~High', ' ^ Hi', scstrata)
      scstrata = gsub('~Low', ' ^ Lo', scstrata)
      survdf = calcGDCSurvival(se, scstrata)
      return(survdf)
    }, error = function(e) return(NA))
  })
  names(survdfs) = names(selist)
  survdfs = survdfs[!is.na(survdfs)]
  p1 = plotGDCSurvival(survdfs)
  
  return(p1)
}
