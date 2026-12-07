rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(RSQLite)
  library(dplyr)
  library(reshape2)
  library(tidyr)
})
numsList <- list(10001:10022, 10029:10050, 10057:10096)
numsKeepList <- list(10001:10018,10029:10048,c(10057:10084,10086:10087))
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
    saveDir4 <- paste0(saveDir3, "SBarByGroupIncludeTotal/")
    if (!dir.exists(saveDir4)) {
      dir.create(saveDir4, recursive = TRUE)
    }  
    
    for (k in 3:3) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      
      ttAveImmEpiAll <- NULL
      for (m in 1:length(nums)) {
        num <- nums[m]
        if (!(num %in% numsKeep)) next
        sampleSqlFile <- vg_database_path(num, replicate = 0, seasonality = s, openness = o, prefix = prefix)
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
          stopifnot(all(unique(sampledInf$strain_id) %in% strainInfo$strain_id))
          
          sc <- "select * from sampled_genes"
          geneInfo <- fetchdb(db, sc)
          colnames(geneInfo)[1] <- "gene_id"
          
          sc <- "select * from alleles"
          alleleInfo <- fetchdb(db, sc)
          geneAllele <- dcast(alleleInfo, gene_id~locus, value.var = "allele")
          colnames(geneAllele)[2:ncol(geneAllele)] <- paste("l", 1:(ncol(geneAllele) - 1),sep = "")
          
          infStrain <- left_join(sampledInf, strainInfo, by = "strain_id")
          infStrain <- left_join(infStrain, geneInfo, by = "gene_id")
          infStrain <- left_join(infStrain, geneAllele, by = "gene_id")
          infStrain <- infStrain %>% mutate(gene_id = paste0(l1, "-", l2)) 
          infStrain <- infStrain %>% filter(is_functional > 0)
          
          geneAllele2 <- geneAllele %>% mutate(gene_id_true = paste0(l1, "-", l2)) %>% select(gene_id, gene_id_true)
          alleleInfo2 <- alleleInfo %>% left_join(geneAllele2, by = "gene_id") %>% select(-gene_id) %>% mutate(gene_id = gene_id_true) %>% select(-gene_id_true)
          
          ttAveImm <- NULL
          for (n in 1:length(times)){
            t <- times[n]
            sc <- paste("select time, host_id, locus, allele, immunity_level from sampled_immunity where time == ", t, sep = "")
            immInfo <- fetchdb(db, sc)
            
            geneFreq <- infStrain %>% filter(time == t) %>% count(time, upsGroup, gene_id)
            geneFreq <- left_join(geneFreq, alleleInfo2, by = "gene_id") %>% left_join(immInfo, by = c("time","locus","allele")) %>%
              mutate(immAdjust = (immunity_level < 1)*immunity_level + (immunity_level >= 1)*1) %>% mutate(immAdjust = replace_na(immAdjust, 0)) %>%
              group_by(time, upsGroup, gene_id) %>% summarise(freq = mean(n), hostImm = sum(immAdjust))
            
            hostNum <- immInfo %>% group_by(time) %>% summarise(totalHost = length(unique(host_id)))
            aveImm <- geneFreq %>% group_by(time, upsGroup) %>% summarise(totalImm = sum(hostImm*freq)/sum(freq)/2) %>%
              left_join(hostNum, by = "time") %>% mutate(aveImm = totalImm/totalHost)
            ttAveImm <- bind_rows(ttAveImm, aveImm)
          }
          ttAveImm <- ttAveImm %>% mutate(num = num, year = ceiling(time/T_YEAR))
          
          totalNumGenes <- infStrain %>% group_by(time, upsGroup) %>% summarise(n = n())
          
          ttAveImm <- ttAveImm %>% left_join(totalNumGenes, by = c("time", "upsGroup"))
          
          sc <- "select * from summary"
          summary <- fetchdb(db, sc)
          summary <- summary %>% filter(time > T_YEAR*year1) %>% mutate(year = ceiling(time/T_YEAR))
          
          epi <- summary %>% group_by(year) %>% summarise(annual_ECR = sum(n_total_bites),
                                                          annual_FOI = sum(FOI))
          popSize <- summary %>% filter(time %in% times) %>% group_by(time, year) %>% 
            summarise(parasitePopSize = sum(n_infections))
          epi <- epi %>% left_join(popSize, by = setdiff(colnames(popSize), c("time", "parasitePopSize")))
          
          ttAveImmEpi <- left_join(ttAveImm, epi, by = c("year", "time"))
          ttAveImmEpiAll <- rbind(ttAveImmEpiAll, ttAveImmEpi)
          dbDisconnect(db)
        }
      }
      save(ttAveImmEpiAll, file = paste0(saveDir4, min(nums), "-", max(nums), "-Functional.RData"))
    }
  }
}
