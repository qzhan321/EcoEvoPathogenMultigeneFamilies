rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(RSQLite)
  library(dplyr)
  library(reshape2)
})
numsList <- list(55001:55022,55029:55050,55057:55096)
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
saveDir1 <- paste0(saveDir0, "notradeoff/")
if (!dir.exists(saveDir1)) {
  dir.create(saveDir1, recursive = TRUE)
} 
NHosts <- 20000
nums_w_reps <- c(55004:55006)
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
    saveDir4 <- paste0(saveDir3, "fitness/")
    if (!dir.exists(saveDir4)) {
      dir.create(saveDir4, recursive = TRUE)
    }  
    
    for (k in 3:3) {
      nums <- numsList[[k]]
      ratioLabel <- ratiosLabel[k]
        
      geneFitnessEpiAll <- NULL
      strainFitnessEpiAll <- NULL
      isolateFitnessEpiAll <- NULL
      for (m in 1:length(nums)) {
        num <- nums[m]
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
            infStrain <- infStrain %>% mutate(gene_id = paste0(l1, "-", l2), 
                                              dur = ifelse(upsGroup == 0, 8, 6), 
                                              transmissibility = ifelse(upsGroup == 0, 1, 0.5)) %>% 
              select(-c(originTime, deathTime, source, l1, l2, infection_id, strain_id))
            stopifnot(all(infStrain$is_functional == 1))
            infStrain <- infStrain %>% mutate(R0 = dur*transmissibility) 
            geneFitness <- infStrain %>% group_by(time) %>% 
              summarise(meanDur = mean(dur),
                        varDur = var(dur),
                        meanTrans = mean(transmissibility),
                        varTrans = var(transmissibility),
                        meanFixedFitness = mean(R0), 
                        varFixedFitness = var(R0), 
                        meanRecomb = mean(recombRate), 
                        varRecomb = var(recombRate)) %>%
              mutate(num = num) %>% mutate(year = ceiling(time/T_YEAR))
            strainFitness <- infStrain %>% group_by(time, uniqStrain) %>% 
              summarise(fixedFitnessSum = sum(R0), recombRateSum = sum(recombRate)) %>% 
              ungroup() %>% group_by(time) %>% 
              summarise(meanFixedFitness = mean(fixedFitnessSum), 
                        varFixedFitness = var(fixedFitnessSum), 
                        meanRecomb = mean(recombRateSum), 
                        varRecomb = var(recombRateSum)) %>%
              mutate(num = num) %>% mutate(year = ceiling(time/T_YEAR))
            isolateFitness <- infStrain %>% group_by(time, host_id) %>% 
              summarise(fixedFitnessSum = sum(R0), recombRateSum = sum(recombRate)) %>% 
              ungroup() %>% group_by(time) %>% 
              summarise(meanFixedFitness = mean(fixedFitnessSum), 
                        varFixedFitness = var(fixedFitnessSum), 
                        meanRecomb = mean(recombRateSum), 
                        varRecomb = var(recombRateSum)) %>%
              mutate(num = num) %>% mutate(year = ceiling(time/T_YEAR))  
            
            sc <- "select * from summary"
            summary <- fetchdb(db, sc)
            summary <- summary %>% filter(time > T_YEAR*year1) %>% mutate(year = ceiling(time/T_YEAR))
            
            epi <- summary %>% group_by(year) %>% summarise(annual_FOI = sum(FOI)/NHosts, annual_ECR = sum(n_total_bites)/NHosts)
            geneFitnessEpi <- geneFitness %>% left_join(epi, by = "year")
            geneFitnessEpiAll <- bind_rows(geneFitnessEpiAll, geneFitnessEpi %>% mutate(rep = r))
            
            strainFitnessEpi <- strainFitness %>% left_join(epi, by = "year")
            strainFitnessEpiAll <- bind_rows(strainFitnessEpiAll, strainFitnessEpi %>% mutate(rep = r))
            
            isolateFitnessEpi <- isolateFitness %>% left_join(epi, by = "year")
            isolateFitnessEpiAll <- bind_rows(isolateFitnessEpiAll, isolateFitnessEpi %>% mutate(rep = r))
          }
        }
      }
      save(geneFitnessEpiAll, strainFitnessEpiAll, isolateFitnessEpiAll, file = paste0(saveDir4, min(nums), "-", max(nums), ".RData"))
    }
  }
}

