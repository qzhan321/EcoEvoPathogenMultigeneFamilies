# Scenario 2: Supplementary Figure S5
# Panels: weak trade-off host immunity; strong trade-off gene-group proportions.
# All simulation data are read from the original fall2024 files directory.
# Output: .../fixedFitnessDiffAloneNoInnovation/seasonal/semi-open/10-31-2026/patchwork/supp.pdf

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

fetchdb <- function(dbname, query, numQuery = 20000000) {
  r <- dbSendQuery(conn = dbname, query)
  er <- dbFetch(r, numQuery)
  while (!dbHasCompleted(r)) {
    er <- rbind(er, dbFetch(r, numQuery))
    print(nrow(er))
  }
  dbClearResult(r)
  return(er)
}

numsList <- list(60101:60128, 60129:60156, 60157:60184,
                 60201:60228, 60229:60256, 60257:60284)
numsKeepList <- list(60101:60128, 60129:60156, 60157:60184,
                     60201:60228, 60229:60256, 60257:60284)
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
times <- seq(year1, year2 - 1, 1) * T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2", "2:8", "5:5", "8:2")
prefix <- "sim"

saveDir0 <- vg_figure_dir(create = TRUE)
saveDir1 <- paste0(saveDir0, "fixedFitnessDiffAloneNoInnovation/")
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

for (i in seq_along(seasonality)) {
  s <- seasonality[i]
  readDir1 <- paste0(readDir0, s, "/")
  saveDir2 <- paste0(saveDir1, s, "/")
  
  for (j in seq_along(openness)) {
    o <- openness[j]
    readDir2 <- paste0(readDir1, o, "/")
    readDirGR <- paste0(readDir2, "groupRatio/")
    readDirSBar <- paste0(readDir2, "SBarGroup/")
    saveDir3 <- paste0(saveDir2, o, "/", plotdate, "/")
    saveDir4 <- paste0(saveDir3, "patchwork/")
    dir.create(saveDir4, recursive = TRUE, showWarnings = FALSE)
    
    # Strong trade-off: group-ratio outputs (simulation ranges 60101-60184).
    grEpiAllCombined <- NULL
    for (k in 1:3) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDirGR, min(nums), "-", max(nums), ".RData"))
      
      grEpiAll <- grEpiAll %>%
        mutate(initialRatio = ratioLabel,
               year = paste0("Year ", year),
               logFOI = log(annual_FOI),
               logECR = log(annual_ECR)) %>%
        filter(year == paste0("Year ", year2), num %in% numsKeep)
      grEpiAllCombined <- bind_rows(grEpiAllCombined, grEpiAll)
    }
    
    # Weak trade-off: immune-host proportions (simulation ranges 60201-60284).
    ttAveImmEpiAllCombined <- NULL
    for (k in 4:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDirSBar, min(nums), "-", max(nums), ".RData"))
      ttAveImmEpiAll2 <- ttAveImmEpiAll %>%
        filter(num %in% numsKeep) %>%
        mutate(year = paste0("Year ", year)) %>%
        filter(year == paste0("Year ", year2))
      ttAveImmEpiAllCombined <- bind_rows(
        ttAveImmEpiAllCombined,
        ttAveImmEpiAll2 %>% mutate(initialRatio = ratioLabel)
      )
    }
    
    ttAveImmEpiAllCombined <- ttAveImmEpiAllCombined %>%
      mutate(upsGroupLabel = ifelse(
        upsGroup == 0,
        "More Transmissible\n(High Absolute Fitness)\nGenes",
        "Less Transmissible\n(Low Absolute Fitness)\nGenes"
      ))
    ttAveImmEpiAllCombined$upsGroupLabel <- factor(
      ttAveImmEpiAllCombined$upsGroupLabel,
      levels = c("More Transmissible\n(High Absolute Fitness)\nGenes",
                 "Less Transmissible\n(Low Absolute Fitness)\nGenes")
    )
    
    # Strong trade-off: equal Td, despite differing transmissibilities.
    grRunMeans <- grEpiAllCombined %>%
      group_by(num, initialRatio, logECR) %>%
      summarise(
        mean_prop = mean(1 - ratio, na.rm = TRUE),
        .groups = "drop"
      )
    p1 <- ggplot(grEpiAllCombined,
                 aes(x = logECR, y = 1 - ratio,
                     fill = initialRatio, col = initialRatio)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "2:8"),
                   fun.data = statsSummaryf, geom = "boxplot",
                   aes(group = logECR, width = 0.05)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "5:5"),
                   fun.data = statsSummaryf, geom = "boxplot",
                   aes(group = logECR, width = 0.05)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "8:2"),
                   fun.data = statsSummaryf, geom = "boxplot",
                   aes(group = logECR, width = 0.05)) +
      geom_smooth(
        data = grRunMeans,
        aes(y = mean_prop),
        se = TRUE,
        level = 0.95
      ) +
      xlab("log(Effective Contact Rate)") +
      ylab("Proportion of More Transmissible\n(Same Absolute Fitness) Genes") +
      theme_bw() +
      theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0)
      ) +
      scale_fill_manual(
        name = "Initial Condition:\nProportion of More to Less\nTransmissible (Same Absolute\nFitness) Genes",
        values = c("#F8766D", "#00BA38", "#619CFF")
      ) +
      scale_color_manual(
        name = "Initial Condition:\nProportion of More to Less\nTransmissible (Same Absolute\nFitness) Genes",
        values = c("#F8766D", "#00BA38", "#619CFF")
      )
    print(p1)
    p1_no_legend_title <- p1 +
      guides(fill = "none", col = "none") +
      ggtitle("Evolution of Gene Proportions\n(Strong Trade-off)") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p1_legend <- as_ggplot(get_legend(p1))
    
    # Weak trade-off: group-specific host immunity.
    p2 <- ggplot(ttAveImmEpiAllCombined,
                 aes(x = log(annual_ECR), y = aveImm,
                     fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(. ~ upsGroupLabel) +
      xlab("log(Effective Contact Rate)") +
      ylab("Proportion of Immune Hosts") +
      theme_bw() +
      theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        strip.background = element_blank()
      ) +
      scale_fill_manual(
        name = "Initial Condition:\nProportion of More to Less\nTransmissible (High to Low\nAbsolute Fitness) Genes",
        values = c("#F8766D", "#00BA38", "#619CFF")
      ) +
      scale_color_manual(
        name = "Initial Condition:\nProportion of More to Less\nTransmissible (High to Low\nAbsolute Fitness) Genes",
        values = c("#F8766D", "#00BA38", "#619CFF")
      )
    print(p2)
    p2_no_legend_title <- p2 +
      guides(fill = "none", col = "none") +
      ggtitle("Host Resource Depletion\n(Weak Trade-off)") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p2_legend <- as_ggplot(get_legend(p2))
    
    # Tag the upper weak-trade-off and lower strong-trade-off blocks.
    panel_tag_theme <- theme(
      plot.tag = element_text(face = "bold", size = sizeV + 2),
      plot.tag.position = "topleft"
    )
    p2_no_legend_title <- p2_no_legend_title + labs(tag = "a") + panel_tag_theme
    p1_no_legend_title <- p1_no_legend_title + labs(tag = "b") + panel_tag_theme

    # Preserve the original two-panel supplementary figure layout.
    pFinal <- (((p2_no_legend_title | plot_spacer() | p2_legend) +
                  plot_layout(ncol = 3, widths = c(1.65, 0.05, 1))) /
                 plot_spacer() /
                 ((p1_no_legend_title | plot_spacer() | p1_legend) +
                    plot_layout(ncol = 3, widths = c(2.4, 0.05, 1.2)))) +
      plot_layout(nrow = 3, heights = c(1, 0.015, 1))
    
    ggsave(paste0(saveDir4, "supp.pdf"), pFinal, width = 7, height = 5.5)
  }
}
