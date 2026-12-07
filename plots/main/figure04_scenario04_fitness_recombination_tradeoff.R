rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
  library(patchwork)
  library(RSQLite)
  library(reshape2)
  library(colorspace)
  library(ggsci)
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
numsList <- list(10001:10022,10029:10050,10057:10096)
numsKeepList <- list(10001:10018,10029:10048,c(10057:10083, 10086:10087))
seasonality <- "seasonal"
openness <- "semi-open"
simType <- "actualRuns"
date <- "fall2024"
prefix <- "sim"
case <- "fixedFitnessVsFastRecombination"
readDir0 <- vg_processed_dir(case)
simDate <- "fall2024"
wd <- vg_paths$raw_root
T_END <- 200
year1 <- T_END - 1
year2 <- T_END
T_YEAR <- 360
times <- seq(year1, year2 - 1, 1)*T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2")
saveDir0 <- vg_figure_dir(case, create = TRUE)
if (!dir.exists(saveDir0)) {
  dir.create(saveDir0, recursive = TRUE)
}

statsSummaryf <- function(x) {
  r <- quantile(x, probs = c(0.00, 0.05, 0.5, 0.95, 1.00))
  names(r) <- c("ymin", "lower", "middle", "upper", "ymax")
  r
}
sizeV <- 8
NHosts <- 20000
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
  saveDir1 <- paste0(saveDir0, s, "/")
  if (!dir.exists(saveDir1)) {
    dir.create(saveDir1, recursive = TRUE)
  }
  for (j in 1:length(openness)) {
    o <- openness[j]
    readDir2 <- paste0(readDir1, o, "/")
    readDir3 <- paste0(readDir2, "groupRatio/")
    readDir4 <- paste0(readDir2, "fitness/")
    saveDir2 <- paste0(saveDir1, o, "/", plotdate, "/")
    if (!dir.exists(saveDir2)) {
      dir.create(saveDir2, recursive = TRUE)
    }  
    saveDir3 <- paste0(saveDir2, "patchwork/")
    if (!dir.exists(saveDir3)) {
      dir.create(saveDir3, recursive = TRUE)
    }  
    grEpiAllCombined <- NULL
    fitnessEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDir3, min(nums), "-", max(nums), ".RData"))
      grEpiAll <- grEpiAll %>% mutate(initialRatio = ratioLabel,
                                      year = paste0("Year ", year),
                                      logFOI = log(annual_FOI),
                                      logECR = log(annual_ECR)) %>% 
        filter(year == paste0("Year ", year2), num %in% numsKeep)
      grEpiAllCombined <- bind_rows(grEpiAllCombined, grEpiAll)
      
      load(file = paste0(readDir4, min(nums), "-", max(nums), ".RData"))
      fitnessEpiAllCombined <- bind_rows(fitnessEpiAllCombined, geneFitnessEpiAll %>% filter(num %in% numsKeep) %>% mutate(initialRatio = ratioLabel))
    }
    
    grEpiTimeSeriesAllCombined <- NULL
    for (k in 1:length(numsKeepList)) {
      nums <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      if (k == 1) {
        ms <- c(7, length(nums))
      } else if (k == 2) {
        ms <- c(8, length(nums))
      } else {
        ms <- c(7, length(nums) - 1)
      }
      transmissionLabels <- c("Transmission-limited Regime", "Niche-limited Regime")
      for (m in ms) {
        num <- nums[m]
        transmissionLabel <- transmissionLabels[which(ms == m)]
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
            mutate(num = num, year = ceiling(time/T_YEAR), transmissionLabel = transmissionLabel, ratioLabel = ratioLabel) %>%
            mutate(fillColor = paste0(ratioLabel, "-", transmissionLabel))
          grEpi <- gr %>% left_join(epi, by = "year") %>% mutate(logECR = log(annual_ECR))
          grEpiTimeSeriesAllCombined <- bind_rows(grEpiTimeSeriesAllCombined, grEpi)
        } 
      }
    }
    grEpiTimeSeriesAllCombined$num <- factor(grEpiTimeSeriesAllCombined$num, levels = unique(grEpiTimeSeriesAllCombined$num))
    # grEpiTimeSeriesAllCombined$fillColor <- factor(grEpiTimeSeriesAllCombined$fillColor, levels = unique(grEpiTimeSeriesAllCombined$fillColor))
    grEpiTimeSeriesAllCombined$ratioLabel <- factor(grEpiTimeSeriesAllCombined$ratioLabel, levels = c("2:8", "5:5", "8:2"))
    grEpiTimeSeriesAllCombined$fillColor <- factor(grEpiTimeSeriesAllCombined$fillColor, levels = c("2:8-Transmission-limited Regime", "2:8-Niche-limited Regime", "5:5-Transmission-limited Regime", "5:5-Niche-limited Regime", "8:2-Transmission-limited Regime", "8:2-Niche-limited Regime"))
    p1 <- ggplot(grEpiAllCombined, aes(x = parasitePopSize, y = ratio, fill = initialRatio, col = initialRatio)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "2:8"), fun.data = statsSummaryf, geom = "boxplot", aes(group = parasitePopSize, width = 2000)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "5:5"), fun.data = statsSummaryf, geom = "boxplot", aes(group = parasitePopSize, width = 2000)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "8:2"), fun.data = statsSummaryf, geom = "boxplot", aes(group = parasitePopSize, width = 2000)) +
      xlab("Parasite Population Size") + ylab("Proportion of Fast-recombining \n(Low Absolute Fitness) Genes") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5, face = "bold"),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0)) +
      scale_fill_manual(name = "Initial Condition: \nProportion of Slow- to Fast-recombining \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of Slow- to Fast-recombining \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF")) 
    print(p1)
    p1_no_legend_title <- p1 +
      guides(fill = "none", col = "none") +
      ggtitle("Evolution of Gene-group Composition") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p1_legend <- get_legend(p1)
    p1_legend_plot <- as_ggplot(p1_legend)
    
    fitnessEpiAllCombinedSub1 <- fitnessEpiAllCombined %>% select(-c(meanRecomb, varFixedFitness, varRecomb)) %>% mutate(State = "Mean", Variable = "Absolute Fitness (Td)")
    fitnessEpiAllCombinedSub1 <- dplyr::rename(fitnessEpiAllCombinedSub1, Value = meanFixedFitness)
    fitnessEpiAllCombinedSub2 <- fitnessEpiAllCombined %>% select(-c(meanFixedFitness, varFixedFitness, varRecomb)) %>% mutate(State = "Mean", Variable = "Mitotic Recombination Rate")
    fitnessEpiAllCombinedSub2 <- dplyr::rename(fitnessEpiAllCombinedSub2, Value = meanRecomb)
    fitnessEpiAllCombinedReshaped <- do.call("bind_rows", list(fitnessEpiAllCombinedSub1, fitnessEpiAllCombinedSub2))
    fitnessEpiAllCombinedReshaped$State <- factor(fitnessEpiAllCombinedReshaped$State, levels = c("Mean"))
    fitnessEpiAllCombinedReshaped$Variable <- factor(fitnessEpiAllCombinedReshaped$Variable, levels = c("Absolute Fitness (Td)", "Mitotic Recombination Rate")) 
    p2 <- ggplot(fitnessEpiAllCombinedReshaped, aes(x = parasitePopSize, y = Value, fill = initialRatio, col = initialRatio))+
      geom_point() +
      geom_smooth(size = 1) +
      xlab("Parasite Population Size") + 
      ylab("") +
      facet_wrap(State~Variable, scales = "free", labeller = function (labels) {
        # Keep the displayed Mitotic Recombination Rate label on one line.
        labels$Variable <- as.character(labels$Variable)
        labels <- lapply(labels, as.character)
        list(do.call(paste, c(labels, list(sep = "\n"))))
      }) +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = "black", size = sizeV),
        axis.title.y = element_text(color = "black", size = sizeV),
        axis.text.x = element_text(color = "black", size = sizeV, angle = 0),
        axis.text.y = element_text(color = "black", size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        strip.background = element_blank()) +
      scale_fill_manual(name = "Initial Condition: \nProportion of Slow- to Fast-recombining \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of Slow- to Fast-recombining \n(High to Low Absolute Fitness) Genes", values = c("#F8766D", "#00BA38", "#619CFF")) 
    print(p2)
    p2_no_legend_title <- p2 +
      guides(fill = "none", col = "none") +
      ggtitle("Evolution of Absolute Fitness and Mitotic Recombination Rate") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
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
      xlab("Time (Days)") + ylab("Proportion of \nHigh Absolute Fitness Genes") +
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
      scale_fill_manual(name = "", values = colorsFull, labels = rep(c("Transmission-limited Regime", "Niche-limited Regime"), 3)) +
      scale_color_manual(name = "", values = colorsFull, labels = rep(c("Transmission-limited Regime", "Niche-limited Regime"), 3)) 
    print(p3)
    p3_no_legend_title <- p3 +
      guides(fill = "none", col = "none") +
      ggtitle("Gene-group Composition over Time Across Transmission Regimes") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p3_legend <- get_legend(p3 + guides(fill = guide_legend(nrow = 2, byrow = F), col = guide_legend(nrow = 2, byrow = F)))
    p3_legend_plot <- as_ggplot(p3_legend)
    
    # Label conceptual panels; facets and extracted legends stay untagged.
    panel_tag_theme <- theme(
      plot.tag = element_text(face = "bold", size = sizeV + 2),
      plot.tag.position = "topleft"
    )
    p1_no_legend_title <- p1_no_legend_title + labs(tag = "a") + panel_tag_theme
    p2_no_legend_title <- p2_no_legend_title + labs(tag = "b") + panel_tag_theme
    p3_no_legend_title <- p3_no_legend_title + labs(tag = "c") + panel_tag_theme

    pFinal2 <- (((p1_no_legend_title | p1_legend) + plot_layout(ncol = 2, widths = c(1, 1))) / p2_no_legend_title / p3_no_legend_title / p3_legend) + plot_layout(nrow = 4, heights = c(1, 1, 1, 0.38))
    ggsave(filename = paste0(saveDir3, case, ".pdf"), plot = pFinal2,
           width = 7/1.1, height = 8/1.1)
  }
}
