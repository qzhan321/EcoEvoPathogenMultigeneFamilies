# Scenario 2: Main Figure 2 (weak trade-off)
# Updated labels: Td denotes gene-level absolute fitness, not strain R0.
# Output: .../fixedFitnessDiffAloneNoInnovation/seasonal/semi-open/10-31-2026/patchwork/
rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
  library(patchwork)
  library(RSQLite)
  library(colorspace)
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
numsList <- list(60201:60228,60229:60256,60257:60284)
numsKeepList <- list(60201:60228,60229:60256,60257:60284)
seasonality <- "seasonal"
openness <- "semi-open"
simType <- "actualRuns"
date <- "fall2024"
simDate <- "fall2024"
readDir0 <- vg_processed_dir("fixedFitnessDiffAloneNoInnovation")
wd <- vg_paths$raw_root
T_END <- 200
year1 <- T_END - 1
year2 <- T_END
T_YEAR <- 360
times <- seq(year1, year2 - 1, 1)*T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2")
prefix <- "sim"
saveDir0 <- vg_figure_dir(create = TRUE)
if (!dir.exists(saveDir0)) {
  dir.create(saveDir0, recursive = TRUE)
}
saveDir1 <- paste0(saveDir0, "fixedFitnessDiffAloneNoInnovation/")
if (!dir.exists(saveDir1)) {
  dir.create(saveDir1, recursive = TRUE)
} 
NHosts <- 20000
statsSummaryf <- function(x) {
  r <- quantile(x, probs = c(0.00, 0.05, 0.5, 0.95, 1.00))
  names(r) <- c("ymin", "lower", "middle", "upper", "ymax")
  r
}
sizeV <- 8
ytitleC <- "black"
ytextC <- "black"
xtitleC <- "black"
xtextC <- "black"
plotdate <- "10-31-2026"
colors <- c("#F8766D", "#00BA38", "#619CFF")
colorsFull <- NULL
for (i in 1:length(colors)) {
  colorsFull <- c(colorsFull, c(colors[i], darken(colors[i], 0.5)))
}
for (i in 1:length(seasonality)) {
  s <- seasonality[i]
  readDir1 <- paste0(readDir0, s, "/")
  saveDir2 <- paste0(saveDir1, s, "/")
  if (!dir.exists(saveDir2)) {
    dir.create(saveDir2, recursive = TRUE)
  }
  for (j in 1:length(openness)) {
    o <- openness[j]
    readDir2 <- paste0(readDir1, o, "/")
    readDirGR <- paste0(readDir2, "groupRatio/")
    readDirFitness <- paste0(readDir2, "fitness/")
    saveDir3 <- paste0(saveDir2, o, "/", plotdate, "/")
    if (!dir.exists(saveDir3)) {
      dir.create(saveDir3, recursive = TRUE)
    }  
    saveDir4 <- paste0(saveDir3, "patchwork/")
    if (!dir.exists(saveDir4)) {
      dir.create(saveDir4, recursive = TRUE)
    }  
    
    grEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      
      load(file = paste0(readDirGR, min(nums), "-", max(nums), ".RData"))
      
      grEpiAll <- grEpiAll %>% mutate(initialRatio = ratioLabel,
                                      year = paste0("Year ", year),
                                      logFOI = log(annual_FOI),
                                      logECR = log(annual_ECR)) %>% 
        filter(year == paste0("Year ", year2)) %>% filter(num %in% numsKeep)
      grEpiAllCombined <- bind_rows(grEpiAllCombined, grEpiAll)
    }
    
    fitnessEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDirFitness, min(nums), "-", max(nums), ".RData"))
      fitnessEpiAllCombined <- bind_rows(fitnessEpiAllCombined, geneFitnessEpiAll %>% filter(num %in% numsKeep) %>% mutate(initialRatio = ratioLabel))
    }
    
    grEpiTimeSeriesAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      ratioLabel <- ratiosLabel[k]
      for (m in c(8, 20)) {
        num <- nums[m]
        sampleSqlFile <- vg_database_path(num, replicate = 0, seasonality = s, openness = o, prefix = prefix)
        print(sampleSqlFile)
        if (!file.exists(sampleSqlFile)) next
        sampleSqlFileJournal <- paste0(sampleSqlFile, "-journal")
        if (file.exists(sampleSqlFileJournal)) next
        db <- dbConnect(SQLite(), dbname = sampleSqlFile)
        
        sc <- paste0("select time, host_id, infection_id, strain_id from sampled_infections where gene_id > -1 and time IN (", paste(noquote(times), collapse = ","), ")")
        sampledInf <- fetchdb(db,sc)
        
        if (nrow(sampledInf) > 0) {
          sc <- "select * from summary"
          summary <- fetchdb(db, sc)
          
          epi <- summary %>% mutate(year = ceiling(time/T_YEAR)) %>% group_by(year) %>% 
            summarise(annual_FOI = sum(FOI)/NHosts, annual_ECR = sum(n_total_bites)/NHosts)
          gr <- summary %>% select(time, pop_id, group1NumGenes, group2NumGenes) %>% 
            mutate(ratio = group1NumGenes/(group1NumGenes + group2NumGenes)) %>%
            mutate(num = num, year = ceiling(time/T_YEAR), ratioLabel = ratioLabel) %>%
            mutate(regime = ifelse(m == 8, "Transmission-limited Regime", "Niche-limited Regime")) %>%
            mutate(fillColor = paste0(ratioLabel, "-", regime))
          grEpi <- gr %>% left_join(epi, by = "year") %>% mutate(logECR = log(annual_ECR))
          grEpiTimeSeriesAllCombined <- bind_rows(grEpiTimeSeriesAllCombined, grEpi)
        } 
      }
    }
    grRunMeans <- grEpiAllCombined %>%
      group_by(num, initialRatio, logECR) %>%
      summarise(
        mean_prop = mean(1 - ratio, na.rm = TRUE),
        .groups = "drop"
      )
    p1 <- ggplot(grEpiAllCombined, aes(x = logECR, y = 1 - ratio, fill = initialRatio, col = initialRatio)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "2:8"), fun.data = statsSummaryf, geom = "boxplot", aes(group = logECR, width = 0.05)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "5:5"), fun.data = statsSummaryf, geom = "boxplot", aes(group = logECR, width = 0.05)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "8:2"), fun.data = statsSummaryf, geom = "boxplot", aes(group = logECR, width = 0.05)) +
      geom_smooth(
        data = grRunMeans,
        aes(y = mean_prop),
        se = TRUE,
        level = 0.95
      ) +
      xlab("log(Effective Contact Rate)") + ylab("Proportion of More Transmissible \n(High Absolute Fitness) Genes") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5, face = "bold"),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0)) +
      scale_fill_manual(name = "Initial Condition: \nProportion of More to Less transmissible \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of More to Less transmissible \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF"))
    print(p1)
    p1_no_legend_title <- p1 + guides(fill = "none", col = "none") +
      ggtitle("Evolution of Gene Proportions\n(Weak Trade-off)") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    legend <- get_legend(p1)
    p1_legend <- as_ggplot(legend)
    
    fitnessEpiAllCombined <- fitnessEpiAllCombined %>% select(-c(meanRecomb, varRecomb, varTransmissibility, varDur, varFixedFitness))
    fitnessEpiAllCombinedSub1 <- fitnessEpiAllCombined %>% select(-c(meanDur, meanFixedFitness)) %>% mutate(State = "Mean", Variable = "Transmissibility")
    fitnessEpiAllCombinedSub1 <- dplyr::rename(fitnessEpiAllCombinedSub1, Value = meanTransmissibility)
    fitnessEpiAllCombinedSub2 <- fitnessEpiAllCombined %>% select(-c(meanTransmissibility, meanFixedFitness)) %>% mutate(State = "Mean", Variable = "Duration of Expression")
    fitnessEpiAllCombinedSub2 <- dplyr::rename(fitnessEpiAllCombinedSub2, Value = meanDur)
    fitnessEpiAllCombinedSub3 <- fitnessEpiAllCombined %>% select(-c(meanTransmissibility, meanDur)) %>% mutate(State = "Mean", Variable = "Absolute Fitness (Td)")
    fitnessEpiAllCombinedSub3 <- dplyr::rename(fitnessEpiAllCombinedSub3, Value = meanFixedFitness)
    fitnessEpiAllCombinedReshaped <- do.call("bind_rows", list(fitnessEpiAllCombinedSub1, fitnessEpiAllCombinedSub2, fitnessEpiAllCombinedSub3))
    fitnessEpiAllCombinedReshaped$State <- factor(fitnessEpiAllCombinedReshaped$State, levels = c("Mean"))
    fitnessEpiAllCombinedReshaped$Variable <- factor(fitnessEpiAllCombinedReshaped$Variable, levels = c("Transmissibility", "Duration of Expression", "Absolute Fitness (Td)")) 
    p2 <- ggplot(fitnessEpiAllCombinedReshaped, aes(x = log(annual_ECR), y = Value, fill = initialRatio, col = initialRatio)) +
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
      scale_fill_manual(name = "Initial Condition: \nProportion of High to Low Absolute Fitness Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of High to Low Absolute Fitness Genes", values = c("#F8766D", "#00BA38", "#619CFF"))
    print(p2)
    p2_no_legend_title <- p2 + guides(fill = "none", col = "none") +
      ggtitle("Evolution of Absolute-Fitness Traits\n(Weak Trade-off)") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    grEpiTimeSeriesAllCombined$ratioLabel <- factor(grEpiTimeSeriesAllCombined$ratioLabel, levels = c("2:8", "5:5", "8:2"))
    grEpiTimeSeriesAllCombined$fillColor <- factor(grEpiTimeSeriesAllCombined$fillColor, levels = c("2:8-Transmission-limited Regime", "2:8-Niche-limited Regime", "5:5-Transmission-limited Regime", "5:5-Niche-limited Regime", "8:2-Transmission-limited Regime", "8:2-Niche-limited Regime"))
    grTimeSeriesRun <- grEpiTimeSeriesAllCombined %>%
      group_by(num, time, ratioLabel, fillColor) %>%
      summarise(
        n1 = sum(group1NumGenes),
        n2 = sum(group2NumGenes),
        .groups = "drop"
      ) %>%
      mutate(
        ratio = if_else(
          n1 + n2 > 0,
          n1 / (n1 + n2),
          NA_real_
        )
      ) %>%
      arrange(num, time)
    p3 <- ggplot(
      grTimeSeriesRun,
      aes(
        x = time,
        y = ratio,
        fill = fillColor,
        col = fillColor
      )
    ) +
      geom_line(aes(group = num)) +
      geom_smooth(
        aes(group = num),
        se = FALSE
      ) +
      facet_grid(.~ratioLabel) +
      xlab("Time (Days)") + ylab("Proportion of More Transmissible \n(High Absolute Fitness) Genes") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5, face = "bold"),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV - 0.6, angle = 0),
        legend.title = element_text(color = "black", size = sizeV - 0.6, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        strip.background = element_blank()) +
      scale_fill_manual(name = "", values = colorsFull, labels = rep(c("Transmission-limited Regime", "Niche-limited Regime"), 3)) +
      scale_color_manual(name = "", values = colorsFull, labels = rep(c("Transmission-limited Regime", "Niche-limited Regime"), 3)) 
    print(p3)
    p3_no_legend_title <- p3 + guides(fill = "none", col = "none") +
      ggtitle("Gene Proportions over Time: Transmission- and Niche-Limited Regimes\n(Weak Trade-off)") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    legend <- get_legend(p3 + guides(fill = guide_legend(nrow = 2, byrow = F), col = guide_legend(nrow = 2, byrow = F)))
    p3_legend <- as_ggplot(legend)
    
    # pFinal <- ((((p1_no_legend_title | p2_no_legend_title | plot_spacer() | p1_legend) + plot_layout(ncol = 4, widths = c(1.85, 4.95, 0.12, 2.03)))) / (plot_spacer()) / ((p3_no_legend_title | p3_legend) + plot_layout(ncol = 2, widths = c(3, 1)))) + plot_layout(nrow = 3, heights = c(1, 0.05, 1))
    # ggsave(paste0(saveDir4, "fixedFitnessDiffAloneNoInnovation.pdf"), pFinal, width = 9, height = 5.25)
    # 
    # pFinal2 <- (((p1_no_legend_title | p2_no_legend_title) + plot_layout(ncol = 2, widths = c(1.12, 2.88))) / plot_spacer() / ((p1_legend | p3_legend) + plot_layout(ncol = 2, widths = c(1, 1.5))) / plot_spacer() / p3_no_legend_title) + plot_layout(nrow = 5, heights = c(1, 0.25, 0.4, 0.35, 1.2))
    # ggsave(paste0(saveDir4, "fixedFitnessDiffAloneNoInnovation2.pdf"), pFinal2, width = 8/1.17, height = 8/1.2)
    
    # Label conceptual panels; facets and extracted legends stay untagged.
    panel_tag_theme <- theme(
      plot.tag = element_text(face = "bold", size = sizeV + 2),
      plot.tag.position = "topleft"
    )
    p1_no_legend_title <- p1_no_legend_title + labs(tag = "a") + panel_tag_theme
    p2_no_legend_title <- p2_no_legend_title + labs(tag = "b") + panel_tag_theme
    p3_no_legend_title <- p3_no_legend_title + labs(tag = "c") + panel_tag_theme

    pFinal3 <- (((p1_no_legend_title | p1_legend) + plot_layout(ncol = 2, widths = c(1, 2))) / p2_no_legend_title / p3_no_legend_title / p3_legend) + plot_layout(nrow = 4, heights = c(0.85, 0.85, 1, 0.45))
    ggsave(paste0(saveDir4, "fixedFitnessDiffAloneNoInnovation.pdf"), pFinal3, width = 7/1.1, height = 8/1.1)
  }
}
