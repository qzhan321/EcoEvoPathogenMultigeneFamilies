rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(cowplot)
  library(ggpubr)
})

numsList <- list(40101:40122, 40129:40150, 40157:40196)
numsKeepList <- list(40101:40116, 40129:40144, 40157:40175)
seasonality <- "seasonal"
openness <- "semi-open"
simType <- "actualRuns"
T_END <- 200
year1 <- T_END - 1
year2 <- T_END
T_YEAR <- 360
times <- seq(year1, year2 - 1, 1) * T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2")
date <- "fall2024"
case <- "recombinationLoadAlone"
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

for (i in seq_along(seasonality)) {
  s <- seasonality[i]
  readDir1 <- paste0(readDir0, s, "/")
  saveDir1 <- paste0(saveDir0, s, "/")
  if (!dir.exists(saveDir1)) {
    dir.create(saveDir1, recursive = TRUE)
  }
  
  for (j in seq_along(openness)) {
    o <- openness[j]
    readDir2 <- paste0(readDir1, o, "/")
    readDir3 <- paste0(readDir2, "SBar/")
    saveDir2 <- paste0(saveDir1, o, "/", plotdate, "/")
    if (!dir.exists(saveDir2)) {
      dir.create(saveDir2, recursive = TRUE)
    }
    saveDir3 <- paste0(saveDir2, "patchwork/")
    if (!dir.exists(saveDir3)) {
      dir.create(saveDir3, recursive = TRUE)
    }
    
    ttAveImmEpiAllCombined <- NULL
    for (k in seq_along(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      load(file = paste0(readDir3, min(nums), "-", max(nums), ".RData"))
      ttAveImmEpiAll2 <- ttAveImmEpiAll %>%
        filter(num %in% numsKeep) %>%
        mutate(year = paste0("Year ", year)) %>%
        filter(year == paste0("Year ", year2))
      ttAveImmEpiAllCombined <- bind_rows(
        ttAveImmEpiAllCombined,
        ttAveImmEpiAll2 %>% mutate(initialRatio = ratioLabel)
      )
    }
    
    p1 <- ggplot(
      ttAveImmEpiAllCombined,
      aes(x = log(annual_ECR), y = aveImm, fill = initialRatio, col = initialRatio)
    ) +
      geom_point() +
      geom_smooth(size = 1) +
      xlab("log(Effective Contact Rate)") +
      ylab("Proportion of Immune Hosts") +
      theme_bw() +
      theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5, face = "bold"),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.position = "right"
      ) +
      scale_fill_manual(
        name = "Initial Condition: \nProportion of Slow- to \nFast-recombining Genes",
        values = c("#F8766D", "#00BA38", "#619CFF")
      ) +
      scale_color_manual(
        name = "Initial Condition: \nProportion of Slow- to \nFast-recombining Genes",
        values = c("#F8766D", "#00BA38", "#619CFF")
      )
    
    print(p1)
    ggsave(
      paste0(saveDir3, "supp.pdf"),
      p1 + ggtitle("Host Resource Depletion"),
      width = 6,
      height = 3
    )
  }
}
