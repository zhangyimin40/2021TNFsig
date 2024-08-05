rp<-function(RPMAData){
  output<-as.data.frame(matrix(nrow=nrow(RPMAData),ncol=4))
  names(output)<-c("P,up","P.down","P","P.adj")
  
  RPMAData<-RPMAData[complete.cases(RPMAData),]
  RPMAownUp_pvalues<-RPMAownDown_pvalues<-NULL
  RP.own<-0
  Rank<-NULL
  RankNAs<-0
  d<-ncol(RPMAData)
  for (r in 1:ncol(RPMAData)) { #对每个replicate计算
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
  for (r in 1:ncol(RPMAData)) { #刚才计算的是up的rank，现在计算倒过来down的rank的P值
    Rank[[r]]<-rank(-RPMAData[,r],na.last="keep")/(sum(!is.na(RPMAData[,r]))+1)
    names(Rank[[r]]) <-rownames(RPMAData)
    Rank[[r]][is.na(Rank[[r]])]<-1
    RP.own<-RP.own+log(Rank[[r]])
    RankNAs<-RankNAs+sum(Rank[[r]]>1)
  }
  RP.own<-exp(RP.own)
  RPownCorr<- -log(RP.own)
  RPMAownDown_pvalues<-c(RPMAownDown_pvalues,pgamma(RPownCorr,d))
  RPMAown_pvalues<-2*apply(cbind(RPMAownDown_pvalues,RPMAownUp_pvalues),1,min)#对于up和down的P值*2选最小值
  RPMAown_pvalues[RPMAown_pvalues>1]<-1
  
  output<-data.frame(P.up=RPMAownUp_pvalues,P.down=RPMAownDown_pvalues,P=RPMAown_pvalues,P.adj=p.adjust(RPMAown_pvalues))
  return(output)
}