rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(RSQLite)
  library(dplyr)
  library(reshape2)
})
numsList <- list(10001:10022, 10029:10050, 10057:10096)
numsKeepList <- list(10001:10018,10029:10048,c(10057:10083, 10086:10087))
seasonality <- "seasonal"
openness <- "semi-open"

fetchdb<-function(dbname,query,numQuery = 20000000) {
  r<-dbSendQuery(conn=dbname, query)
  er<-dbFetch(r,numQuery)
  while(!dbHasCompleted(r)){
    er <- rbind(er, dbFetch(r, numQuery))
    print(nrow(er))
  }
  dbClearResult(r)
  return(er)
}

pairwiseTypeSharing<-function(mat){
  newmat<-tcrossprod(mat>0)
  newmat<-newmat/rowSums(mat>0)
  return(newmat)
}

T_YEAR <- 360
T_END <- 200
prefix <- "sim"
simType <- "actualRuns"
date <- "fall2024"
simDate <- "fall2024"
readDir <- vg_paths$raw_root
year1 <- T_END - 1
year2 <- T_END
ratiosLabel <- c("2:8", "5:5", "8:2")
saveDir0 <- vg_processed_dir(create = TRUE)
if (!dir.exists(saveDir0)) {
  dir.create(saveDir0, recursive = TRUE)
}
saveDir1 <- paste0(saveDir0, "fixedFitnessVsFastRecombination/")
if (!dir.exists(saveDir1)) {
  dir.create(saveDir1, recursive = TRUE)
}  
NHosts <- 20000
nums_w_reps <- NULL
for (i in 1:length(seasonality)) {
  s <- seasonality[i]
  if (s == "seasonal") {
    times <- seq(year1, year2 - 1, 1)*T_YEAR + 300
  } else {
    times <- seq(year1 + 1, year2, 1)*T_YEAR 
  }
  saveDir2 <- paste0(saveDir1, s, "/")
  if (!dir.exists(saveDir2)) {
    dir.create(saveDir2, recursive = TRUE)
  }
  for (j in 1:length(openness)) {
    o <- openness[j]
    saveDir3 <- paste0(saveDir2, o, "/")
    if (!dir.exists(saveDir3)) {
      dir.create(saveDir3, recursive = TRUE)
    }  
    saveDir4 <- paste0(saveDir3, "PTSAlleles/")
    if (!dir.exists(saveDir4)) {
      dir.create(saveDir4, recursive = TRUE)
    }  
    
    for (k in 3:3) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
        
      EpiPTSTimeStrainDfAll <- NULL
      EpiPTSTimeIsolateDfAll <- NULL
      for (m in 1:length(nums)) {
        num <- nums[m]
        if (!(num %in% numsKeep)) next 
        if (num %in% nums_w_reps) {
          reps <- 0:4
        } else {
          reps <- 0
        }
        for (r in reps) {
          sampleSqlFile <- vg_database_path(num, replicate = r, seasonality = s, openness = o, prefix = prefix)
          print(sampleSqlFile)
          if (!file.exists(sampleSqlFile)) next
          sampleSqlFileJournal <- paste0(sampleSqlFile, "-journal")
          if (file.exists(sampleSqlFileJournal)) next
          db <- dbConnect(SQLite(), dbname = sampleSqlFile)
          
          sc <- paste0("select time, host_id, infection_id, strain_id from sampled_infections where gene_id > -1 and time IN (", paste(noquote(times), collapse = ","), ")")
          sampledInf <- fetchdb(db,sc)
          
          if (nrow(sampledInf) > 0) {
            sampledInf <- sampledInf %>% mutate(uniqStrain = 1:nrow(sampledInf))
            strain_ids <- unique(sampledInf$strain_id)
            sc <- paste0("select id, ind, gene_id from sampled_strains where id IN (", paste(noquote(strain_ids), collapse = ","), ")")
            strainInfo <- fetchdb(db, sc)
            colnames(strainInfo)[1] <- "strain_id"
            
            sc <- "select * from sampled_genes"
            geneInfo <- fetchdb(db, sc)
            colnames(geneInfo)[1] <- "gene_id"
            
            sc <- "select * from alleles"
            alleleInfo <- fetchdb(db, sc)
            geneAllele <- dcast(alleleInfo, gene_id~locus, value.var = "allele")
            colnames(geneAllele)[2:ncol(geneAllele)] <- paste("l", 1:(ncol(geneAllele) - 1), sep = "")
            
            infStrain <- left_join(sampledInf, strainInfo, by = "strain_id")
            infStrain <- left_join(infStrain, geneInfo, by = "gene_id")
            infStrain <- left_join(infStrain, geneAllele, by = "gene_id")
            infStrain <- infStrain %>% mutate(gene_id = paste0(l1, "-", l2))
            
            sc <- "select * from summary"
            summary <- fetchdb(db, sc)
            
            for (n in 1:length(times)) {
              timeSingle <- times[n]
              infStrainTime <- infStrain %>% filter(time == timeSingle)
              geneMatTime1 <- acast(infStrainTime, host_id ~ l1, length, value.var = "host_id")
              geneMatTime2 <- acast(infStrainTime, host_id ~ l2, length, value.var = "host_id")
              geneMatTime <- cbind(geneMatTime1, geneMatTime2)
              PTSTimeIsolate <- pairwiseTypeSharing(as.matrix(geneMatTime))
              geneMatTime1 <- acast(infStrainTime, uniqStrain ~ l1, length, value.var = "uniqStrain")
              geneMatTime2 <- acast(infStrainTime, uniqStrain ~ l2, length, value.var = "uniqStrain")
              geneMatTime <- cbind(geneMatTime1, geneMatTime2)
              PTSTimeStrain <- pairwiseTypeSharing(as.matrix(geneMatTime))
              
              summaryTime <- summary %>% filter(time > T_YEAR*(ceiling(timeSingle/T_YEAR) - 1), time <= T_YEAR*ceiling(timeSingle/T_YEAR)) %>% 
                mutate(year = ceiling(time/T_YEAR))
              
              epiTime <- summaryTime %>% group_by(year) %>% summarise(annual_FOI = sum(FOI)/NHosts, annual_ECR = sum(n_total_bites)/NHosts)
              PTSTimeStrainDf <- data.frame("meanPTS" = mean(PTSTimeStrain[row(PTSTimeStrain) != col(PTSTimeStrain)]), 
                                            "varPTS" = var(PTSTimeStrain[row(PTSTimeStrain) != col(PTSTimeStrain)]),
                                            "num" = num,
                                            "year" = ceiling(timeSingle/T_YEAR))
              EpiPTSTimeStrainDf <- epiTime %>% left_join(PTSTimeStrainDf, by = "year")
              
              EpiPTSTimeStrainDfAll <- bind_rows(EpiPTSTimeStrainDfAll, EpiPTSTimeStrainDf %>% mutate(rep = r))
              
              PTSTimeIsolateDf <- data.frame("meanPTS" = mean(PTSTimeIsolate[row(PTSTimeIsolate) != col(PTSTimeIsolate)]), 
                                             "varPTS" = var(PTSTimeIsolate[row(PTSTimeIsolate) != col(PTSTimeIsolate)]),
                                             "num" = num,
                                             "year" = ceiling(timeSingle/T_YEAR))
              EpiPTSTimeIsolateDf <- epiTime %>% left_join(PTSTimeIsolateDf, by = "year")
              
              EpiPTSTimeIsolateDfAll <- bind_rows(EpiPTSTimeIsolateDfAll, EpiPTSTimeIsolateDf %>% mutate(rep = r))
            }
          }
        }
      }
      save(EpiPTSTimeStrainDfAll, EpiPTSTimeIsolateDfAll, file = paste0(saveDir4, min(nums), "-", max(nums), ".RData"))
    }
  }
}

