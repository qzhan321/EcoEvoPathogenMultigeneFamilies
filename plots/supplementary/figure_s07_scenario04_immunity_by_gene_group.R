rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(ggpubr)
})

numsList <- list(10001:10022,10029:10050,10057:10096)
numsKeepList <- list(10001:10018,10029:10048,c(10057:10083, 10086:10087))
seasonality <- "seasonal"
openness <- "semi-open"
simType <- "actualRuns"
date <- "fall2024"
case <- "fixedFitnessVsFastRecombination"
readDir0 <- vg_processed_dir(case)
saveDir0 <- vg_figure_dir(case, create = TRUE)
if (!dir.exists(saveDir0)) {
  dir.create(saveDir0, recursive = TRUE)
}
NHosts <- 20000
sizeV <- 8
ytitleC <- "black"
ytextC <- "black"
xtitleC <- "black"
xtextC <- "black"
T_END <- 200
year1 <- T_END - 1
year2 <- T_END
T_YEAR <- 360
times <- seq(year1, year2 - 1, 1)*T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2")
plotdate <- "10-31-2026"
for (i in 1:length(seasonality)) {
  s <- seasonality[i]
  readDir1 <- paste0(readDir0, s, "/")
  saveDir1 <- paste0(saveDir0, s, "/")
  if (!dir.exists(saveDir1)) {
    dir.create(saveDir1, recursive = TRUE)
  }
  for (j in 1:length(openness)) {
    o <- openness[j]
    readDir2 <- paste0(readDir1, o, "/")
    readDir3 <- paste0(readDir2, "SBarByGroupIncludeTotal/")
    readDir4 <- paste0(readDir2, "fitness/")
    
    saveDir2 <- paste0(saveDir1, o, "/", plotdate, "/")
    if (!dir.exists(saveDir2)) {
      dir.create(saveDir2, recursive = TRUE)
    }
    saveDir3 <- paste0(saveDir2, "patchwork/")
    if (!dir.exists(saveDir3)) {
      dir.create(saveDir3, recursive = TRUE)
    }
    
    ttAveImmEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDir3, min(nums), "-", max(nums), "-Functional.RData"))
      ttAveImmEpiAll2 <- ttAveImmEpiAll %>% mutate(year = paste0("Year ", year)) %>%
        filter(year == paste0("Year ", year2), num %in% numsKeep)
      ttAveImmEpiAllCombined <- bind_rows(ttAveImmEpiAllCombined, ttAveImmEpiAll2 %>% mutate(initialRatio = ratioLabel))
    }
    # ttAveImmEpiAllCombined1 <- ttAveImmEpiAllCombined %>% group_by(time, num, year, parasitePopSize, annual_ECR, annual_FOI, initialRatio) %>% summarise(aveImmTotal = sum(aveImm*n))
    # ttAveImmEpiAllCombined2 <- ttAveImmEpiAllCombined %>% group_by(time, num, year, parasitePopSize, annual_ECR, annual_FOI, initialRatio) %>% summarise(nTotal = sum(n))
    # ttAveImmEpiAllCombined12 <- ttAveImmEpiAllCombined1 %>% left_join(ttAveImmEpiAllCombined2, by = c("time", "num", "year", "parasitePopSize", "annual_ECR", "annual_FOI", "initialRatio")) %>% mutate(aveImmAverage = aveImmTotal/nTotal)
    ttAveImmEpiAllCombined <- ttAveImmEpiAllCombined %>% mutate(upsGroupLabel = ifelse(upsGroup == 0, "Slow-recombining Genes", "Fast-recombining Genes"))
    ttAveImmEpiAllCombined$upsGroupLabel <- factor(ttAveImmEpiAllCombined$upsGroupLabel, levels = c("Slow-recombining Genes", "Fast-recombining Genes"))
    p1 <- ggplot(ttAveImmEpiAllCombined, aes(x = parasitePopSize, y = aveImm, fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(.~upsGroupLabel) +
      xlab("Parasite Population Size") + ylab("Proportion of Immune Hosts") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5, face = "bold"),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        strip.background = element_blank(),
        legend.position = "bottom",
        legend.direction = "vertical") +
      scale_fill_manual(name = "Initial Condition: \nProportion of Slow- to Fast-recombining \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of Slow- to Fast-recombining \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF"))
    print(p1)
    ggsave(filename = paste0(saveDir3, "supp.pdf"),
           plot = p1 + ggtitle("Host Resource Depletion"),
           width = 6, height = 6)
  }
}
