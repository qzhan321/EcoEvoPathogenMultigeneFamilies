rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
  library(patchwork)
  library(ggh4x)
})
numsList <- list(55001:55022,55029:55050,55057:55096)
numsKeepList <- list(55001:55014,55029:55042,55057:55070)
seasonality <- "seasonal"
openness <- "semi-open"
simType <- "actualRuns"
T_END <- 200
year1 <- T_END - 1
year2 <- T_END
T_YEAR <- 360
times <- seq(year1, year2 - 1, 1)*T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2")
date <- "fall2024"
case <- "notradeoff"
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
    readDir3 <- paste0(readDir2, "SBar/")
    readDir4 <- paste0(readDir2, "fitness/")
    readDir5 <- paste0(readDir2, "PTS/")
    saveDir2 <- paste0(saveDir1, o, "/", plotdate, "/")
    if (!dir.exists(saveDir2)) {
      dir.create(saveDir2, recursive = TRUE)
    }  
    saveDir3 <- paste0(saveDir2, "aveImmVariance/")
    if (!dir.exists(saveDir3)) {
      dir.create(saveDir3, recursive = TRUE)
    }  
    saveDir4 <- paste0(saveDir2, "PTSVariance/")
    if (!dir.exists(saveDir4)) {
      dir.create(saveDir4, recursive = TRUE)
    }  
    
    ttAveImmEpiAllCombined <- NULL
    fitnessEpiAllCombined <- NULL
    PTSEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDir3, min(nums), "-", max(nums), ".RData"))
      ttAveImmEpiAll2 <- ttAveImmEpiAll %>% filter(year == year2, num %in% numsKeep)
      ttAveImmEpiAllCombined <- bind_rows(ttAveImmEpiAllCombined, ttAveImmEpiAll2 %>% mutate(initialRatio = ratioLabel))
      
      load(file = paste0(readDir4, min(nums), "-", max(nums), ".RData"))
      fitnessEpiAllCombined <- bind_rows(fitnessEpiAllCombined, geneFitnessEpiAll %>% mutate(initialRatio = ratioLabel))
      
      load(file = paste0(readDir5, min(nums), "-", max(nums), ".RData"))
      PTSEpiAllCombined <- bind_rows(PTSEpiAllCombined, EpiPTSTimeStrainDfAll %>% filter(year == year2, num %in% numsKeep) %>% mutate(initialRatio = ratioLabel))
    }
    
    ttAveImmFitnessEpiAllCombined <- ttAveImmEpiAllCombined %>% left_join(fitnessEpiAllCombined, by = c("time", "num", "rep", "year", "annual_FOI", "annual_ECR", "initialRatio"))
    ttAveImmFitnessEpiAllCombinedSub1 <- ttAveImmFitnessEpiAllCombined %>% select(-c(varDur, varFixedFitness, varRecomb, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Transmissibility")
    ttAveImmFitnessEpiAllCombinedSub1 <- rename(ttAveImmFitnessEpiAllCombinedSub1, Value = varTrans)
    ttAveImmFitnessEpiAllCombinedSub2 <- ttAveImmFitnessEpiAllCombined %>% select(-c(varTrans, varFixedFitness, varRecomb, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Duration of Expression")
    ttAveImmFitnessEpiAllCombinedSub2 <- rename(ttAveImmFitnessEpiAllCombinedSub2, Value = varDur)
    ttAveImmFitnessEpiAllCombinedSub3 <- ttAveImmFitnessEpiAllCombined %>% select(-c(varDur, varTrans, varRecomb, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Absolute Fitness (Td)")
    ttAveImmFitnessEpiAllCombinedSub3 <- rename(ttAveImmFitnessEpiAllCombinedSub3, Value = varFixedFitness)
    ttAveImmFitnessEpiAllCombinedSub4 <- ttAveImmFitnessEpiAllCombined %>% select(-c(varDur, varTrans, varFixedFitness, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Mitotic Recombination Rate")
    ttAveImmFitnessEpiAllCombinedSub4 <- rename(ttAveImmFitnessEpiAllCombinedSub4, Value = varRecomb)
    ttAveImmFitnessEpiAllCombinedReshaped <- do.call("bind_rows", list(ttAveImmFitnessEpiAllCombinedSub1, ttAveImmFitnessEpiAllCombinedSub2, ttAveImmFitnessEpiAllCombinedSub3, ttAveImmFitnessEpiAllCombinedSub4))
    ttAveImmFitnessEpiAllCombinedReshaped$Variable <- factor(ttAveImmFitnessEpiAllCombinedReshaped$Variable, levels = c("Transmissibility", "Duration of Expression", "Absolute Fitness (Td)", "Mitotic Recombination Rate"))
    
    PTSFitnessEpiAllCombined <- PTSEpiAllCombined %>% left_join(fitnessEpiAllCombined, by = c("num", "rep", "year", "annual_FOI", "annual_ECR", "initialRatio"))
    PTSFitnessEpiAllCombinedSub1 <- PTSFitnessEpiAllCombined %>% select(-c(varDur, varFixedFitness, varRecomb, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Transmissibility")
    PTSFitnessEpiAllCombinedSub1 <- rename(PTSFitnessEpiAllCombinedSub1, Value = varTrans)
    PTSFitnessEpiAllCombinedSub2 <- PTSFitnessEpiAllCombined %>% select(-c(varTrans, varFixedFitness, varRecomb, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Duration of Expression")
    PTSFitnessEpiAllCombinedSub2 <- rename(PTSFitnessEpiAllCombinedSub2, Value = varDur)
    PTSFitnessEpiAllCombinedSub3 <- PTSFitnessEpiAllCombined %>% select(-c(varDur, varTrans, varRecomb, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Absolute Fitness (Td)")
    PTSFitnessEpiAllCombinedSub3 <- rename(PTSFitnessEpiAllCombinedSub3, Value = varFixedFitness)
    PTSFitnessEpiAllCombinedSub4 <- PTSFitnessEpiAllCombined %>% select(-c(varDur, varTrans, varFixedFitness, meanDur, meanTrans, meanFixedFitness, meanRecomb)) %>% mutate(Variable = "Mitotic Recombination Rate")
    PTSFitnessEpiAllCombinedSub4 <- rename(PTSFitnessEpiAllCombinedSub4, Value = varRecomb)
    PTSFitnessEpiAllCombinedReshaped <- do.call("bind_rows", list(PTSFitnessEpiAllCombinedSub1, PTSFitnessEpiAllCombinedSub2, PTSFitnessEpiAllCombinedSub3, PTSFitnessEpiAllCombinedSub4))
    PTSFitnessEpiAllCombinedReshaped$Variable <- factor(PTSFitnessEpiAllCombinedReshaped$Variable, levels = c("Transmissibility", "Duration of Expression", "Absolute Fitness (Td)", "Mitotic Recombination Rate"))
    
    p1 <- ggplot(ttAveImmFitnessEpiAllCombinedReshaped, aes(x = aveImm, y = Value, fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(Variable~., nrow = 2, scales = "free_y") + 
      xlab("Proportion of Immune Hosts \n(Competition Intensity)") + ylab("Variance") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        strip.background = element_blank()) +
      scale_fill_manual(name = "Initial Condition: \nProportion of High to Low \nAbsolute Fitness Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of High to Low \nAbsolute Fitness Genes", values = c("#F8766D", "#00BA38", "#619CFF"))
    print(p1)
    p1_no_legend_title <- p1 + guides(fill = "none", col = "none") + ggtitle(substitute(bold("Inverse Relationship between Variance of Properties and Competition Intensity")))
    p1_legend <- get_legend(p1)
    p1_legend_plot <- as_ggplot(p1_legend)
    
    p2 <- ggplot(PTSFitnessEpiAllCombinedReshaped, aes(x = 1 - meanPTS, y = Value, fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(Variable~., nrow = 2, scales = "free_y") + 
      xlab("Repertoire Differentiation \n(1 - Mean PTS)") + ylab("Variance") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        strip.background = element_blank()) +
      scale_fill_manual(name = "Initial Condition: \nProportion of High to Low \nAbsolute Fitness Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of High to Low \nAbsolute Fitness Genes", values = c("#F8766D", "#00BA38", "#619CFF"))
    print(p2)
    p2_no_legend_title <- p2 + guides(fill = "none", col = "none") + ggtitle(substitute(bold("Inverse Relationship between Variance of Properties and Niche Differences")))
    p2_legend <- get_legend(p2)
    p2_legend_plot <- as_ggplot(p2_legend)
    
    pFinal <- (p1_no_legend_title | p1_legend_plot) + plot_layout(ncol = 2, widths = c(2, 1))
    ggsave(paste0(saveDir3, "competitionVariance.pdf"), pFinal, width = 6/1.1, height = 4/1.1)
    pFinal <- (p2_no_legend_title | p2_legend_plot) + plot_layout(ncol = 2, widths = c(2, 1))
    ggsave(paste0(saveDir4, "PTSVariance.pdf"), pFinal, width = 6/1.1, height = 4/1.1)
  }
}
