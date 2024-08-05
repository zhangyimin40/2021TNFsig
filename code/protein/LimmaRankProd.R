# # function to calculate p-values for a data set consisting of at least 3 replicates and missing values
# until now it only works for paired tests, i.e. ratios
# the algorithm compares limma, rank products and t-test
# 
# Input values are:
# Data: Data set consisting of log-ratios for abundance values for different replicates and conditions
# Reps: vector with specification of ratios beginning with 1 ; 
# (1,2,3,1,2,3) means replicate 1 ratio 1, replicate 1 ratio 2 ,...
#
# Output values are:
# data frame for each ratio with 5 columns each, corresponding to feature name, q-values from t-test, 
# q-values from limma, q-values from rank products and mean of log-ratios
# 
# The script also visualizes p-value distributions and vulcano plots for the q-values
# For more information and citations: Veit Schwammle, Ileana Rodriguez Leon and Ole Norregaard Jensen, 
# "Assessment and improvement of statistical tools for comparative proteomics analysis of 
# sparse data sets with few experimental replicates", Journal of Proteome Research, 2013

LimmaRankProd <- function(Data,Reps) {
  
  library(multtest)
  library(limma)
  library(genefilter)
  library(qvalue)
  library(gplots)
  
  ## Generate MA matrix
  MAData<-Data
  MAReps<-Reps
  # deleting entries with only one element
  NumCond<-max(Reps)
  NumReps<-min(table(Reps))
  for (c in 1:NumCond) {
    MAData<-MAData[rowSums(!is.na(MAData[,MAReps==c]))>1,]
  }
  
  
  print(paste("NumCond: ",NumCond,"NumReps: ",NumReps))
  
  ##limma with ratios
  design<-NULL
  plvalues<-NULL
  for (c in (1:NumCond)) {
    design<-cbind(design,as.numeric(MAReps==c))
  }
  lm.fittedMA <- lmFit(MAData,design)
  lm.bayesMA<-eBayes(lm.fittedMA)
  topTable(lm.bayesMA)
  if (!is.null(dim(lm.bayesMA$p.value))) {
    for (i in 1:NumCond) 
      plvalues[[i]]<-lm.bayesMA$p.value[,i]
  } else {
    plvalues[[1]]<-lm.bayesMA$p.value
  }
  ###################
  
  ptvalues<-NULL
  pRPvalues<-NULL
  for (vs in 1:NumCond) { #分开处理不同的组
    tMAData<-MAData[,MAReps==vs]
    ptMAvalues<-NULL
    ## MA t-test_pvalues 计算简单t test的p值
    for (pep in 1:(dim(tMAData)[1])) {
      ptMAvalues<-append(ptMAvalues,t.test(as.vector(tMAData[pep,]))$p.value)
    }
    names(ptMAvalues)<-rownames(tMAData)
    ptvalues[[vs]] <- ptMAvalues #得到p值
    
    ## rank products
    tRPMAData<-MAData[,MAReps==vs] #某个组内数据
    NumElements<-rowSums(!is.na(tRPMAData))#每个蛋白的非na数量
    RPMAownUp_pvalues<-RPMAownDown_pvalues<-NULL #p值
    for (d in unique(NumElements)) { #根据不同的na数量对蛋白分类处理
      RPMAData<-tRPMAData[NumElements==d,] #提取出非na数量为d的蛋白
      if(d>1 && length(as.matrix(RPMAData))>ncol(tRPMAData)) { #要求组内至少有2个表达值
        RP.own<-0
        Rank<-NULL
        RankNAs<-0
        for (r in 1:NumReps) { #对每个replicate计算
          Rank[[r]]<-rank(RPMAData[,r],na.last="keep")/(sum(!is.na(RPMAData[,r]))+1) #取出一列数据，计算每个蛋白的排名比例
          names(Rank[[r]]) <-rownames(RPMAData) #给每个数据命名蛋白质
          Rank[[r]][is.na(Rank[[r]])]<-1 #na值的rank值是1，也就是最大值
          RP.own<-RP.own+log(Rank[[r]]) #计算log e以后的rank值，做加法
          RankNAs<-RankNAs+sum(Rank[[r]]>1) #计算na的个数
        }
        RP.own<-exp(RP.own) #e的x次方
        RPownCorr<- -log(RP.own) #计算-log的值
        RPMAownUp_pvalues<-c(RPMAownUp_pvalues,pgamma(RPownCorr,d)) #计算P值。RPownCorr这个和符合gamma分布,d代表gamma分布的shape
        RP.own<-0
        Rank<-NULL
        RankNAs<-0
        for (r in 1:NumReps) { #刚才计算的是up的rank，现在计算倒过来down的rank的P值
          Rank[[r]]<-rank(-RPMAData[,r],na.last="keep")/(sum(!is.na(RPMAData[,r]))+1)
          names(Rank[[r]]) <-rownames(RPMAData)
          Rank[[r]][is.na(Rank[[r]])]<-1
          RP.own<-RP.own+log(Rank[[r]])
          RankNAs<-RankNAs+sum(Rank[[r]]>1)
        }
        RP.own<-exp(RP.own)
        RPownCorr<- -log(RP.own)
        RPMAownDown_pvalues<-c(RPMAownDown_pvalues,pgamma(RPownCorr,d)) #得到down的P值
      }
    }
    RPMAown_pvalues<-2*apply(cbind(RPMAownDown_pvalues,RPMAownUp_pvalues),1,min)#对于up和down的P值*2选最小值
    RPMAown_pvalues<-RPMAown_pvalues[RPMAown_pvalues<1]
    pRPvalues[[vs]]<-RPMAown_pvalues
  }
  
  OutData<-NULL
  
  ## q-values
  qlvalues<-qtvalues<-qRPvalues<-NULL
  for (i in 1:NumCond) {
    ttval<-ptvalues[[i]]
    ttval<-ttval[!is.na(ttval)]
    print(paste(length(ttval),"ptvalues"))
    countQts<-qvalue(ttval) #根据P计算FDR
    qtvalues[[i]]<-countQts$qvalues #t test
    
    ttval<-plvalues[[i]]
    ttval<-ttval[!is.na(ttval)]
    print(paste(length(ttval),"plvalues"))
    countQls<-qvalue(ttval)
    qlvalues[[i]]<-countQls$qvalues#limma
    
    ttval<-pRPvalues[[i]]
    ttval<-ttval[!is.na(ttval)]
    print(paste(length(ttval),"pRPvalues"))
    countQRPs<-qvalue(ttval,lambda=seq(0.5,0.05,-0.05))
    qRPvalues[[i]]<-countQRPs$qvalues #rank product
    
    par(mfrow=c(2,3))
    hist(ptvalues[[i]],100,main="t-test",xlab="p-values")
    hist(plvalues[[i]],100,main="limma",xlab="p-values")
    hist(pRPvalues[[i]],100,main="rank products",xlab="p-values")
    
    qvulcdat<-merge(qtvalues[[i]],qlvalues[[i]],all=T,by=0) #t, limma, rp, mean expression
    qvulcdat<-merge(qvulcdat,qRPvalues[[i]],all=T,by.x=1,by.y=0)
    qvulcdat<-merge(qvulcdat,rowMeans(MAData[,Reps==i],na.rm=T),all=T,by.x=1,by.y=0)
    rownames(qvulcdat)<-qvulcdat[,1]
    qvulcdat<-qvulcdat[,2:ncol(qvulcdat)]
    maxy<-max(-log(qvulcdat[,1:3]),na.rm=T)#取最小Q,>2.996是显著
    plot(qvulcdat[,ncol(qvulcdat)],-log(qvulcdat[,1]),main="t-test",xlab="log(ratio)",ylab="-log(q-value)",cex=0.2,ylim=c(1,maxy))
    abline(-log(0.05),0)#x是平均表达值
    plot(qvulcdat[,ncol(qvulcdat)],-log(qvulcdat[,2]),main="limma",xlab="log(ratio)",ylab="-log(q-value)",cex=0.2)
    abline(-log(0.05),0)
    plot(qvulcdat[,ncol(qvulcdat)],-log(qvulcdat[,3]),main="rank products",xlab="log(ratio)",ylab="-log(q-value)",cex=0.2,ylim=c(1,maxy))
    abline(-log(0.05),0)
    par(mfrow=c(1,1))
    # dev.off()
    OutData[[i]]<-qvulcdat 
    
  }
  
  return(OutData)
}

