rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(RSQLite)
  library(dplyr)
  library(reshape2)
})
numsList <- list(10001:10022,10029:10050,10057:10096)
numsKeepList <- list(10001:10018,10029:10048,c(10057:10083,10086:10087))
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
    saveDir4 <- paste0(saveDir3, "groupRatio/")
    if (!dir.exists(saveDir4)) {
      dir.create(saveDir4, recursive = TRUE)
    }  
    saveDir5 <- paste0(saveDir3, "fitness/")
    if (!dir.exists(saveDir5)) {
      dir.create(saveDir5, recursive = TRUE)
    } 
    for (k in 3:3) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
        
      grEpiAll <- NULL
      geneFitnessEpiAll <- NULL
      strainFitnessEpiAll <- NULL
      isolateFitnessEpiAll <- NULL
      for (m in 1:length(nums)) {
        num <- nums[m]
        if (!(num %in% numsKeep)) next
        sampleSqlFile <- vg_database_path(num, replicate = 0, seasonality = s, openness = o, prefix = prefix)
        print(sampleSqlFile)
        if (!file.exists(sampleSqlFile)) next
        sampleSqlFileJournal <- paste0(sampleSqlFile, "-journal")
        if (file.exists(sampleSqlFileJournal)) break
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
          infStrain <- infStrain %>% mutate(gene_id = paste0(l1, "-", l2), dur = ifelse(upsGroup == 0, 8, 6), transmissibility = ifelse(upsGroup == 0, 1, 0.5)) %>%
            mutate(R0 = dur*transmissibility) 
          
          geneFitness <- infStrain %>% group_by(time) %>% 
            summarise(meanDur = mean(dur*is_functional),
                      varDur = var(dur*is_functional),
                      meanTrans = mean(transmissibility*is_functional),
                      varTrans = var(transmissibility*is_functional),
                      meanFixedFitness = mean(R0*is_functional), 
                      varFixedFitness = var(R0*is_functional), 
                      meanRecomb = mean(recombRate*is_functional), 
                      varRecomb = var(recombRate*is_functional)) %>%
            mutate(num = num, rep = 0) %>% mutate(year = ceiling(time/T_YEAR))
          strainFitness <- infStrain %>% group_by(time, uniqStrain) %>% 
            summarise(fixedFitnessSum = sum(R0*is_functional), 
                      recombRateSum = sum(recombRate*is_functional)) %>% 
            ungroup() %>% group_by(time) %>% 
            summarise(meanFixedFitness = mean(fixedFitnessSum), 
                      varFixedFitness = var(fixedFitnessSum), 
                      meanRecomb = mean(recombRateSum), 
                      varRecomb = var(recombRateSum)) %>%
            mutate(num = num, rep = 0) %>% mutate(year = ceiling(time/T_YEAR))
          isolateFitness <- infStrain %>% group_by(time, host_id) %>% 
            summarise(fixedFitnessSum = sum(R0*is_functional), 
                      recombRateSum = sum(recombRate*is_functional)) %>% 
            ungroup() %>% group_by(time) %>% 
            summarise(meanFixedFitness = mean(fixedFitnessSum), 
                      varFixedFitness = var(fixedFitnessSum), 
                      meanRecomb = mean(recombRateSum), 
                      varRecomb = var(recombRateSum)) %>%
            mutate(num = num, rep = 0) %>% mutate(year = ceiling(time/T_YEAR))
            
          sc <- "select * from summary"
          summary <- fetchdb(db, sc)
          summary <- summary %>% filter(time > T_YEAR*year1) %>% mutate(year = ceiling(time/T_YEAR))
            
          epi <- summary %>% group_by(year) %>% summarise(annual_FOI = sum(FOI)/NHosts,
                                                          annual_ECR = sum(n_total_bites)/NHosts)
          popSize <- summary %>% filter(time %in% times) %>% group_by(time, year) %>% 
            summarise(parasitePopSize = sum(n_infections))
          epi <- epi %>% left_join(popSize, by = setdiff(colnames(popSize), c("time", "parasitePopSize")))
          
          gr <- infStrain %>% group_by(time, uniqStrain) %>% 
            summarise(ratio = sum(upsGroup == 1)/sum(upsGroup == 0 | upsGroup == 1)) %>%
            filter(time > T_YEAR*year1) %>%
            mutate(num = num, rep = 0, year = ceiling(time/T_YEAR))
          
          geneFitnessEpi <- geneFitness %>% left_join(epi, by = c("year", "time"))
          geneFitnessEpiAll <- bind_rows(geneFitnessEpiAll, geneFitnessEpi)
          
          strainFitnessEpi <- strainFitness %>% left_join(epi, by = c("year", "time"))
          strainFitnessEpiAll <- bind_rows(strainFitnessEpiAll, strainFitnessEpi)
          
          isolateFitnessEpi <- isolateFitness %>% left_join(epi, by = c("year", "time"))
          isolateFitnessEpiAll <- bind_rows(isolateFitnessEpiAll, isolateFitnessEpi)
          
          grEpi <- left_join(gr, epi, by = c("year", "time"))
          grEpiAll <- bind_rows(grEpiAll, grEpi)
        }
      }
      save(grEpiAll, file = paste0(saveDir4, min(nums), "-", max(nums), ".RData"))
      save(geneFitnessEpiAll, strainFitnessEpiAll, isolateFitnessEpiAll, file = paste0(saveDir5, min(nums), "-", max(nums), ".RData"))
    }
  }
}

