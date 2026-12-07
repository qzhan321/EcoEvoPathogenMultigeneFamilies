rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(RSQLite)
  library(reshape2)
  library(tidyr)
})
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
numsList <- list(c(55001:55014, 55029:55042, 55057:55070),
                 c(10001:10018, 10029:10048, 10057:10083, 10086:10087))
seasonality <- "seasonal"
openness <- "semi-open"
simDate <- "fall2024"
simType <- "actualRuns"
wd <- vg_paths$raw_root

nums_w_reps <- c(55004:55006)
prefix <- "sim"
T_YEAR <- 360
T_END <- 200
if (seasonality == "seasonal") {
  times <- seq(T_END - 3, T_END - 1, 1)*T_YEAR + 300
} 
g <- 60
SBarCombined <- NULL

for (i in 1:length(numsList)) {
  nums <- numsList[[i]]
  
  for (j in 1:length(nums)) {
    num <- nums[j]
    if (num %in% nums_w_reps) {
      reps <- 0:4
    } else {
      reps <- 0
    }
    for (r in reps) {
      sampleSqlFile <- vg_database_path(num, replicate = r, seasonality = seasonality, openness = openness, prefix = prefix)
      print(sampleSqlFile)
      if (!file.exists(sampleSqlFile)) next
      sampleSqlFileJournal <- paste0(sampleSqlFile, "-journal")
      if (file.exists(sampleSqlFileJournal)) next
      db <- dbConnect(SQLite(), dbname = sampleSqlFile)
      
      sc <- paste0("select time, host_id, infection_id, strain_id from sampled_infections where gene_id > -1 and time IN (", paste(noquote(times), collapse = ","), ")")
      sampledInf <- fetchdb(db, sc)
      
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
        infStrain <- infStrain %>% filter(is_functional > 0)
        
        geneAllele2 <- geneAllele %>% mutate(gene_id_true = paste0(l1, "-", l2)) %>% select(gene_id, gene_id_true)
        alleleInfo2 <- alleleInfo %>% left_join(geneAllele2, by = "gene_id") %>% select(-gene_id) %>% mutate(gene_id = gene_id_true) %>% select(-gene_id_true)
        
        ttAveImm <- NULL
        for (k in 1:length(times)){
          timeSingle <- times[k]
          sc <- paste("select time, host_id, locus, allele, immunity_level from sampled_immunity where time == ", timeSingle, sep = "")
          immInfo <- fetchdb(db, sc)
          
          geneFreq <- infStrain %>% filter(time == timeSingle) %>% count(time, upsGroup, gene_id)
          geneFreq <- left_join(geneFreq, alleleInfo2, by = "gene_id") %>% left_join(immInfo, by = c("time","locus","allele")) %>%
            mutate(immAdjust = (immunity_level < 1)*immunity_level + (immunity_level >= 1)*1) %>% mutate(immAdjust = replace_na(immAdjust, 0)) %>%
            group_by(time, upsGroup, gene_id) %>% summarise(freq = mean(n), hostImm = sum(immAdjust))
          
          hostNum <- immInfo %>% group_by(time) %>% summarise(totalHost = length(unique(host_id)))
          aveImm <- geneFreq %>% group_by(time, upsGroup) %>% summarise(totalImm = sum(hostImm*freq)/sum(freq)/2) %>%
            left_join(hostNum, by = "time") %>% mutate(aveImm = totalImm/totalHost)
          ttAveImm <- bind_rows(ttAveImm, aveImm)
        }
        ttAveImm <- ttAveImm %>% mutate(num = num, rep = r) %>% group_by(num, rep, upsGroup) %>% summarise(Sbar = mean(1 - aveImm)) 
        
        SBarCombined <- bind_rows(SBarCombined, ttAveImm)
        
        dbDisconnect(db)
      }
    }
  }
}
saveDir <- vg_processed_dir("05-24-2026", create = TRUE)
if (!dir.exists(saveDir)) {
  dir.create(saveDir, recursive = T)
}
save(SBarCombined, file = paste0(saveDir, "RdivCalComponents2.RData"))
