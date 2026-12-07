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
ratioCombined <- NULL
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
        
        ratio <- infStrain %>% filter(time == max(times)) %>% group_by(time, uniqStrain) %>% 
          summarise(num1 = sum(upsGroup == 0), num2 = sum(upsGroup == 1)) %>% ungroup() %>%
          group_by(time) %>% summarise(meanNum1 = mean(num1), meanNum2 = mean(num2)) %>% mutate(num = num, rep = r)
        ratioCombined <- bind_rows(ratioCombined, ratio)
        
        dbDisconnect(db)
      }
    }
  }
}
saveDir <- vg_processed_dir("04-23-2025", create = TRUE)
save(ratioCombined, file = paste0(saveDir, "RdivCalComponentsSupp.RData"))
