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
numsList <- list(40101:40122,40129:40150,40157:40196)
numsKeepList <- list(40101:40116,40129:40144,40157:40175)
seasonality <- "seasonal"
openness <- "semi-open"
simType <- "actualRuns"
date <- "fall2024"
simDate <- "fall2024"
wd <- vg_paths$raw_root
readDir0 <- vg_processed_dir("recombinationLoadAlone")
T_END <- 200
year1 <- T_END - 1
year2 <- T_END
T_YEAR <- 360
times <- seq(year1, year2 - 1, 1)*T_YEAR + 300
ratiosLabel <- c("2:8", "5:5", "8:2")
saveDir0 <- vg_figure_dir(create = TRUE)
if (!dir.exists(saveDir0)) {
  dir.create(saveDir0, recursive = TRUE)
}
saveDir1 <- paste0(saveDir0, "recombinationLoadAlone/")
if (!dir.exists(saveDir1)) {
  dir.create(saveDir1, recursive = TRUE)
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
prefix <- "sim"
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
    readDir3 <- paste0(readDir2, "groupRatio/")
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
      
      load(file = paste0(readDir3, min(nums), "-", max(nums), ".RData"))
      
      grEpiAll <- grEpiAll %>% mutate(initialRatio = ratioLabel,
                                      year = paste0("Year ", year),
                                      logFOI = log(annual_FOI/NHosts),
                                      logECR = log(annual_ECR/NHosts)) %>% 
        filter(year == paste0("Year ", year2), num %in% numsKeep)
      grEpiAllCombined <- bind_rows(grEpiAllCombined, grEpiAll)
    }
    
    propFunctionalGenesEpiAllCombined <- NULL
    for (k in 1:length(numsList)) {
      nums <- numsList[[k]]
      numsKeep <- numsKeepList[[k]]
      ratioLabel <- ratiosLabel[k]
      for (m in 1:length(numsKeep)) {
        num <- numsKeep[m]
        sampleSqlFile <- vg_database_path(num, replicate = 0, seasonality = s, openness = o, prefix = prefix)
        if (!file.exists(sampleSqlFile)) next
        sampleSqlFileJournal <- paste0(sampleSqlFile, "-journal")
        if (file.exists(sampleSqlFileJournal)) next
        db <- dbConnect(SQLite(), dbname = sampleSqlFile)
        
        sc <- "select * from genes"
        genes <- fetchdb(db,sc)
        propFunctionalGenes1 <- genes %>% group_by(upsGroup, is_functional) %>% summarise(n = n())
        propFunctionalGenes2 <- genes %>% group_by(upsGroup) %>% summarise(nTotal = n())
        propFunctionalGenes <- propFunctionalGenes1 %>% left_join(propFunctionalGenes2, by = "upsGroup") %>% 
          mutate(prop = n/nTotal)
        
        sc <- "select * from summary"
        summary <- fetchdb(db, sc)
        summary <- summary %>% filter(time > T_YEAR*year1) %>% mutate(year = ceiling(time/T_YEAR))
        epi <- summary %>% group_by(year) %>% summarise(annual_ECR = sum(n_total_bites)/NHosts,
                                                        annual_FOI = sum(FOI)/NHosts)
        
        propFunctionalGenesEpiAllCombined <- bind_rows(propFunctionalGenesEpiAllCombined, 
                                                       propFunctionalGenes %>% mutate(num = num, initialRatio = ratioLabel, annual_ECR = epi$annual_ECR, annual_FOI = epi$annual_FOI))
      }
    }
    propFunctionalGenesEpiAllCombined <- propFunctionalGenesEpiAllCombined %>% 
      mutate(upsGroupLabel = ifelse(upsGroup == 0, "Slow-recombining Genes", "Fast-recombining Genes"))
    propFunctionalGenesEpiAllCombined$upsGroupLabel <- factor(propFunctionalGenesEpiAllCombined$upsGroupLabel, levels = c("Slow-recombining Genes", "Fast-recombining Genes"))
    
    durInfoAllCombined <- NULL
    for (k in 2:2) {
      nums <- numsList[[k]]
      ratioLabel <- ratiosLabel[k]
      ms <- c(2, 8, 16)
      for (m in ms) {
        num <- nums[m]
        sampleSqlFile <- vg_database_path(num, replicate = 0, seasonality = s, openness = o, prefix = prefix)
        print(sampleSqlFile)
        if (!file.exists(sampleSqlFile)) next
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
          colnames(geneAllele)[2:ncol(geneAllele)] <- paste("l",1:(ncol(geneAllele)-1), sep = "")
          
          infStrain <- left_join(sampledInf, strainInfo, by = "strain_id")
          infStrain <- left_join(infStrain, geneInfo, by = "gene_id")
          infStrain <- left_join(infStrain, geneAllele, by = "gene_id")
          infStrain <- infStrain %>% filter(source == 1)
          
          durInfo <- infStrain %>% filter(time %in% times[length(times)]) %>% group_by(time, is_functional, upsGroup) %>%
            mutate(Age = time - originTime)
          durInfo <- durInfo %>% mutate(upsGroupLabel = ifelse(upsGroup == 0, "Slow-recombining Genes", "Fast-recombining Genes"))
          durInfo$upsGroupLabel <- factor(durInfo$upsGroupLabel, levels = c("Slow-recombining Genes", "Fast-recombining Genes"))
          durInfo <- durInfo %>% mutate(is_functional_label = ifelse(is_functional == 0, "Non-functional Genes", "Functional Genes"))
          durInfo$is_functional_label <- factor(durInfo$is_functional_label, levels = c("Non-functional Genes", "Functional Genes"))
          durInfoAllCombined <- bind_rows(durInfoAllCombined, durInfo %>% mutate(Transmission = case_when(
            m == min(ms) ~ "Low Transmission",
            m != min(ms) & m != max(ms) ~ "Intermediate Transmission",
            m == max(ms) ~ "High Transmission"
          )) %>% mutate(initialRatio = ratioLabel))
        }
      }
    }
    durInfoAllCombined$Transmission <- factor(durInfoAllCombined$Transmission, levels = c("Low Transmission", "Intermediate Transmission", "High Transmission"))
    
    p1 <- ggplot(grEpiAllCombined, aes(x = logECR, y = ratio, fill = initialRatio, col = initialRatio)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "2:8"), fun.data = statsSummaryf, geom = "boxplot", aes(group = logECR, width = 0.05)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "5:5"), fun.data = statsSummaryf, geom = "boxplot", aes(group = logECR, width = 0.05)) +
      stat_summary(data = grEpiAllCombined %>% filter(initialRatio == "8:2"), fun.data = statsSummaryf, geom = "boxplot", aes(group = logECR, width = 0.05)) +
      xlab("log(Effective Contact Rate)") + ylab("Proportion of \nFast-recombining Genes") +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.title = element_text(color = "black", size = sizeV, angle = 0),
        strip.text = element_text(color = "black", size = sizeV, angle = 0)) +
      scale_fill_manual(name = "Initial Condition: \nProportion of Slow- to \nFast-recombining Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of Slow- to \nFast-recombining Genes", values = c("#F8766D", "#00BA38", "#619CFF"))
    print(p1)
    p1_no_legend_title <- p1 + guides(fill = "none", col = "none") +
      ggtitle("Evolution of Fast-recombining\nGene Proportions") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p1_legend <- get_legend(p1)
    p1_legend_plot <- as_ggplot(p1_legend)
    
    p2 <- ggplot(propFunctionalGenesEpiAllCombined %>% filter(is_functional == 0), 
                 aes(x = log(annual_ECR), y = prop, fill = initialRatio, col = initialRatio)) +
      geom_point() +
      geom_smooth(size = 1) +
      facet_wrap(.~upsGroupLabel) +
      xlab("log(Effective Contact Rate)") + ylab("Proportion of Non-functional \nOffspring Genes") +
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
      scale_fill_manual(name = "Initial Condition: \nProportion of Slow- to \nFast-recombining Genes", values = c("#F8766D", "#00BA38", "#619CFF")) +
      scale_color_manual(name = "Initial Condition: \nProportion of Slow- to \nFast-recombining Genes", values = c("#F8766D", "#00BA38", "#619CFF")) 
    print(p2)
    p2_no_legend_title <- p2 + guides(fill = "none", col = "none") +
      ggtitle("Recombination Load") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    p2_legend <- get_legend(p2)
    p2_legend_plot <- as_ggplot(p2_legend)
    
    p3 <- ggplot(durInfoAllCombined, aes(x = Age, col = is_functional_label, fill = is_functional_label, alpha = 0.4)) +
      geom_density(aes(group = is_functional_label)) +
      xlab("Gene Age (Days)") + ylab("Density") +
      facet_wrap(.~Transmission) +
      theme_bw() + theme(
        plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
        axis.title.x = element_text(color = xtitleC, size = sizeV),
        axis.title.y = element_text(color = ytitleC, size = sizeV),
        axis.text.x = element_text(color = xtextC, size = sizeV, angle = 0),
        axis.text.y = element_text(color = ytextC, size = sizeV, angle = 0),
        legend.text = element_text(color = "black", size = sizeV - 1, angle = 0),
        legend.title = element_blank(),
        strip.text = element_text(color = "black", size = sizeV, angle = 0),
        legend.position = c(0.5, 0.7),
        strip.background = element_blank()) +
      coord_cartesian(xlim = c(0, T_END * T_YEAR)) +
      scale_color_npg() + scale_fill_npg()
    p3_no_legend_title <- p3 + guides(alpha = "none") +
      ggtitle("Age Distribution of Functional and Nonfunctional Genes") +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    
    # Display order is recombination load, composition, then gene ages.
    panel_tag_theme <- theme(
      plot.tag = element_text(face = "bold", size = sizeV + 2),
      plot.tag.position = "topleft"
    )
    p2_no_legend_title <- p2_no_legend_title + labs(tag = "a") + panel_tag_theme
    p1_no_legend_title <- p1_no_legend_title + labs(tag = "b") + panel_tag_theme
    p3_no_legend_title <- p3_no_legend_title + labs(tag = "c") + panel_tag_theme

    pFinal2 <- (p2_no_legend_title / ((p1_no_legend_title | p1_legend_plot) + plot_layout(ncol = 2, widths = c(1, 1))) / p3_no_legend_title) + plot_layout(nrow = 3, heights = c(1, 1, 0.75))
    ggsave(paste0(saveDir4, "recombinationLoadAlone.pdf"), pFinal2, width = 6.5/1.1, height = 7.7/1.1)
  }
}

