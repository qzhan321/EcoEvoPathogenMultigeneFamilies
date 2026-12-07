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
    readDirSbar <- paste0(readDir2, "SBar/")
    readDirPTS <- paste0(readDir2, "PTS/")
    readDirFitness <- paste0(readDir2, "fitness/")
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
      load(file = paste0(readDirSbar, min(nums), "-", max(nums), ".RData"))
      ttAveImmEpiAll2 <- ttAveImmEpiAll %>% filter(num %in% numsKeep) %>% mutate(year = paste0("Year ", year)) %>% 
        filter(year == paste0("Year ", year2))
      ttAveImmEpiAllCombined <- bind_rows(ttAveImmEpiAllCombined, ttAveImmEpiAll2 %>% mutate(initialRatio = ratioLabel))
    }
    
    PTSEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDirPTS, min(nums), "-", max(nums), ".RData"))
      PTSEpiAllCombined <- bind_rows(PTSEpiAllCombined, EpiPTSTimeStrainDfAll %>% filter(num %in% numsKeep) %>% mutate(initialRatio = ratioLabel))
    }
    
    fitnessEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDirFitness, min(nums), "-", max(nums), ".RData"))
      fitnessEpiAllCombined <- bind_rows(fitnessEpiAllCombined, geneFitnessEpiAll %>% filter(num %in% numsKeep) %>% mutate(initialRatio = ratioLabel))
    }
    
    ttAveImmEpiAllCombined <- rename(ttAveImmEpiAllCombined, "Proportion of Immune Hosts" = "aveImm")
    ttAveImmEpiAllCombined <- ttAveImmEpiAllCombined %>% mutate(StateY = "Host Resource Depletion", StateX = "Proportion of Immune Hosts")
    p1 <- ggplot(ttAveImmEpiAllCombined, aes(x = log(annual_ECR), y = .data[["Proportion of Immune Hosts"]], fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_grid(. ~ StateY) + 
      xlab("log(Effective Contact Rate)") + ylab("Proportion of \nImmune Hosts") +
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
    p1_no_legend <- p1 + guides(fill = "none", col = "none") 
    
    legend <- get_legend(p1)
    p1_legend <- as_ggplot(legend)
    
    PTSRecombRateEpiAllCombined <- PTSEpiAllCombined %>% left_join(fitnessEpiAllCombined %>% select(year, annual_FOI, annual_ECR, num, rep, initialRatio, meanRecomb, varRecomb), 
                                                                   by = c("year", "annual_FOI", "annual_ECR", "num", "rep", "initialRatio")) 
    PTSRecombRateEpiAllCombinedSub1 <- PTSRecombRateEpiAllCombined %>% select(-c(varPTS, meanRecomb, varRecomb)) %>% mutate(State = "Mean", Variable = "PTS")
    PTSRecombRateEpiAllCombinedSub1 <- rename(PTSRecombRateEpiAllCombinedSub1, Value = meanPTS)
    PTSRecombRateEpiAllCombinedSub2 <- PTSRecombRateEpiAllCombined %>% select(-c(meanPTS, meanRecomb, varRecomb)) %>% mutate(State = "Variance", Variable = "PTS")
    PTSRecombRateEpiAllCombinedSub2 <- rename(PTSRecombRateEpiAllCombinedSub2, Value = varPTS)
    PTSRecombRateEpiAllCombinedSub3 <- PTSRecombRateEpiAllCombined %>% select(-c(meanPTS, varPTS, varRecomb)) %>% mutate(State = "Mean", Variable = "Mitotic Recombination Rate")
    PTSRecombRateEpiAllCombinedSub3 <- rename(PTSRecombRateEpiAllCombinedSub3, Value = meanRecomb)
    PTSRecombRateEpiAllCombinedSub4 <- PTSRecombRateEpiAllCombined %>% select(-c(meanPTS, varPTS, meanRecomb)) %>% mutate(State = "Variance", Variable = "Mitotic Recombination Rate")
    PTSRecombRateEpiAllCombinedSub4 <- rename(PTSRecombRateEpiAllCombinedSub4, Value = varRecomb)
    PTSRecombRateEpiAllCombinedReshaped <- do.call("bind_rows", list(PTSRecombRateEpiAllCombinedSub1, PTSRecombRateEpiAllCombinedSub2, PTSRecombRateEpiAllCombinedSub3, PTSRecombRateEpiAllCombinedSub4))
    PTSRecombRateEpiAllCombinedReshaped$State <- factor(PTSRecombRateEpiAllCombinedReshaped$State, levels = c("Mean", "Variance"))
    PTSRecombRateEpiAllCombinedReshaped$Variable <- factor(PTSRecombRateEpiAllCombinedReshaped$Variable, levels = c("Mitotic Recombination Rate", "PTS"))
    p2 <- ggplot(PTSRecombRateEpiAllCombinedReshaped, aes(x = log(annual_ECR), y = Value, fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(State~Variable, scales = "free_y", labeller = function (labels) {
        
        labels$Variable <- ifelse(
          labels$Variable == "Mitotic Recombination Rate",
          "Mitotic\nRecombination Rate",
          as.character(labels$Variable)
        )
        
        labels <- lapply(labels, as.character)
        list(do.call(paste, c(labels, list(sep = "\n"))))
        
      }) +
      ggh4x::facetted_pos_scales(
        y = list(
          State == "Variance" & Variable == "PTS" ~
            scale_y_continuous(
              limits = c(0, NA),
              oob = scales::oob_keep
            )
        )
      ) +
      xlab("log(Effective Contact Rate)") + ylab("") +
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
    p2_no_legend <- p2 + guides(fill = "none", col = "none") 
    
    fitnessEpiAllCombined <- fitnessEpiAllCombined %>% select(-c(meanRecomb, varRecomb))
    fitnessEpiAllCombinedSub1 <- fitnessEpiAllCombined %>% select(-c(varTrans, meanDur, varDur, meanFixedFitness, varFixedFitness)) %>% mutate(State = "Mean", Variable = "Transmissibility")
    fitnessEpiAllCombinedSub1 <- rename(fitnessEpiAllCombinedSub1, Value = meanTrans)
    fitnessEpiAllCombinedSub2 <- fitnessEpiAllCombined %>% select(-c(meanTrans, meanDur, varDur, meanFixedFitness, varFixedFitness)) %>% mutate(State = "Variance", Variable = "Transmissibility")
    fitnessEpiAllCombinedSub2 <- rename(fitnessEpiAllCombinedSub2, Value = varTrans)
    fitnessEpiAllCombinedSub3 <- fitnessEpiAllCombined %>% select(-c(meanTrans, varTrans, varDur, meanFixedFitness, varFixedFitness)) %>% mutate(State = "Mean", Variable = "Duration of Expression")
    fitnessEpiAllCombinedSub3 <- rename(fitnessEpiAllCombinedSub3, Value = meanDur)
    fitnessEpiAllCombinedSub4 <- fitnessEpiAllCombined %>% select(-c(meanTrans, varTrans, meanDur, meanFixedFitness, varFixedFitness)) %>% mutate(State = "Variance", Variable = "Duration of Expression")
    fitnessEpiAllCombinedSub4 <- rename(fitnessEpiAllCombinedSub4, Value = varDur)
    fitnessEpiAllCombinedSub5 <- fitnessEpiAllCombined %>% select(-c(meanTrans, varTrans, meanDur, varDur, varFixedFitness)) %>% mutate(State = "Mean", Variable = "Absolute Fitness (Td)")
    fitnessEpiAllCombinedSub5 <- rename(fitnessEpiAllCombinedSub5, Value = meanFixedFitness)
    fitnessEpiAllCombinedSub6 <- fitnessEpiAllCombined %>% select(-c(meanTrans, varTrans, meanDur, varDur, meanFixedFitness)) %>% mutate(State = "Variance", Variable = "Absolute Fitness (Td)")
    fitnessEpiAllCombinedSub6 <- rename(fitnessEpiAllCombinedSub6, Value = varFixedFitness)
    fitnessEpiAllCombinedReshaped <- do.call("bind_rows", list(fitnessEpiAllCombinedSub1, fitnessEpiAllCombinedSub2, fitnessEpiAllCombinedSub3, fitnessEpiAllCombinedSub4, fitnessEpiAllCombinedSub5, fitnessEpiAllCombinedSub6))
    fitnessEpiAllCombinedReshaped$State <- factor(fitnessEpiAllCombinedReshaped$State, levels = c("Mean", "Variance"))
    fitnessEpiAllCombinedReshaped$Variable <- factor(fitnessEpiAllCombinedReshaped$Variable, levels = c("Transmissibility", "Duration of Expression", "Absolute Fitness (Td)")) 
    p3 <- ggplot(fitnessEpiAllCombinedReshaped, aes(x = log(annual_ECR), y = Value, fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(State~Variable, scales = "free", labeller = function (labels) {
        labels <- lapply(labels, as.character)
        list(do.call(paste, c(labels, list(sep = "\n"))))
      }) +
      xlab("log(Effective Contact Rate)") + ylab("") +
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
    print(p3)
    p3_no_legend <- p3 + guides(fill = "none", col = "none") 
    
    p1 <- ggplot(ttAveImmEpiAllCombined, aes(x = log(annual_ECR), y = .data[["Proportion of Immune Hosts"]], fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      # facet_grid(. ~ StateY) + 
      xlab("log(Effective Contact Rate)") + ylab("Proportion of \nImmune Hosts") +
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
    legend <- get_legend(p1)
    p1_legend <- as_ggplot(legend)
    p1_no_legend_title <- p1 +
      guides(fill = "none", col = "none") +
      ggtitle("Host Resource Depletion\nand Competition Intensity") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p2_no_legend_title <- p2_no_legend +
      ggtitle("Evolution of Mitotic\nRecombination Rate and PTS") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p3_no_legend_title <- p3_no_legend + ggtitle(substitute(bold("Evolution of Absolute-Fitness Traits")))
    # Label conceptual panels; facets and extracted legends stay untagged.
    panel_tag_theme <- theme(
      plot.tag = element_text(face = "bold", size = sizeV + 2),
      plot.tag.position = "topleft"
    )
    p1_no_legend_title <- p1_no_legend_title + labs(tag = "a") + panel_tag_theme
    p2_no_legend_title <- p2_no_legend_title + labs(tag = "b") + panel_tag_theme
    p3_no_legend_title <- p3_no_legend_title + labs(tag = "c") + panel_tag_theme

    pFinal6 <- ((((p1_no_legend_title / plot_spacer() /p1_legend + plot_layout(nrow = 3, heights = c(3, 0.01, 2.99))) | p2_no_legend_title) + plot_layout(ncol = 2, widths = c(1, 2))) / p3_no_legend_title) + plot_layout(nrow = 2, heights = c(1, 1)) 
    ggsave(paste0(saveDir3, case, ".pdf"), pFinal6, width = 6/1.1, height = 8/1.1)
  }
}
