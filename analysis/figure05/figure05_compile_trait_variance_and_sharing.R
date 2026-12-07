rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(RSQLite)
  library(reshape2)
  library(tidyr)
})

numsList <- list(list(55001:55022,55029:55050,55057:55096),
                 list(10001:10022, 10029:10050, 10057:10096))
types <- c("notradeoff", "fixedFitnessVsFastRecombination")
ratiosLabel <- c("2:8", "5:5", "8:2")
seasonality <- "seasonal"
openness <- "semi-open"
simDate <- "fall2024"
simType <- "actualRuns"
readDir <- vg_processed_dir()
PTSCombined <- NULL
varianceCombined <- NULL
for (i in 1:length(numsList)) {
  numsListSingle <- numsList[[i]]
  type <- types[i]
  for (j in 1:length(numsListSingle)) {
    nums <- numsListSingle[[j]]
    ratioLabel <- ratiosLabel[j]
    varianceFile <- paste0(readDir, type, "/", seasonality, "/", openness, "/fitness/", min(nums), "-", max(nums), ".RData")
    load(varianceFile)
    PTSFile <- paste0(readDir, type, "/", seasonality, "/", openness, "/PTSAlleles/", min(nums), "-", max(nums), ".RData")
    load(PTSFile)
    
    PTSCombined <- bind_rows(PTSCombined, EpiPTSTimeStrainDfAll %>% mutate(initialRatio = ratioLabel))
    varianceCombined <- bind_rows(varianceCombined, geneFitnessEpiAll)
  }
}
saveDir <- vg_processed_dir("04-23-2025", create = TRUE)
save(PTSCombined, varianceCombined, file = paste0(saveDir, "PhaseDiagramXYAxes.RData"))
