# Figure 5: invasion probability against allele-based repertoire differentiation
# Updated 2026-10-31. Model calculation unchanged.
# n1/n2 method: evolved (see README).
rm(list = ls())
source("config/paths.R")
suppressPackageStartupMessages({
  library(tidyr)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(ggpubr)
})
simDate <- "fall2024"
simType <- "actualRuns"
readDir <- vg_processed_dir()
nums <- c(55001:55014,55029:55042,55057:55070,10001:10018,10029:10048,c(10057:10083,10086:10087))

load(paste0(readDir, "05-24-2026/RdivCalComponents2.RData"))
SBarCombined <- SBarCombined %>% pivot_wider(
  names_from = "upsGroup",
  values_from = "Sbar"
)
load(paste0(readDir, "04-23-2025/RdivCalComponentsSupp.RData"))
ratios <- ratioCombined %>% filter(num %in% nums) %>% select(num, rep, meanNum1, meanNum2) 
load(paste0(readDir, "04-23-2025/PhaseDiagramXYAxes.RData"))
nicheDifferences <- PTSCombined %>% filter(num %in% nums) %>% select(num, rep, initialRatio, meanPTS)
variances <- varianceCombined %>% filter(num %in% nums) %>% 
  select(num, rep, meanDur, varDur, meanTrans, varTrans, meanFixedFitness, varFixedFitness, meanRecomb, varRecomb)  
combined <- nicheDifferences
combined <- combined %>% left_join(variances, by = c("num", "rep"))
combined <- combined %>% left_join(ratios, by = c("num", "rep"))
combined <- combined %>% left_join(SBarCombined, by = c("num", "rep"))
g <- 60
combined <- combined %>% mutate(meanNum1Original = case_when(
  (initialRatio == "2:8" ~ g * 0.2),
  (initialRatio == "5:5" ~ g * 0.5),
  (initialRatio == "8:2" ~ g * 0.8)
)) %>% mutate(meanNum2Original = g - meanNum1Original)
combined <- combined %>% mutate(n1 = meanNum1, n2 = meanNum2)

t1 <- 1.0
t2 <- 0.5
d1 <- 8.0 
d2 <- 6.0

n1 <- combined$n1
n2 <- combined$n2
Sbar1 <- combined$`0`
Sbar2 <- combined$`1`
sFunc <- function(t1, t2, d1, d2, n1, n2, Sbar1, Sbar2, invasionCase) {
  R_resident <- n1 * t1 * d1 * Sbar1 + n2 * t2 * d2 * Sbar2
  
  if (invasionCase == "group1Gene") {
    R_new <- (t1 * d1 /2) + (n1 - 0.5) * t1 * d1 * Sbar1 + n2 * t2 * d2 * Sbar2
  } else if (invasionCase == "group2Gene") {
    R_new <- n1 * t1 * d1 * Sbar1 + t2 * d2 / 2 + (n2 - 0.5) * t2 * d2 * Sbar2
  }
  s <- R_new / R_resident - 1
  return(s)
}
s1 <- sFunc(t1, t2, d1, d2, n1, n2, Sbar1, Sbar2, "group1Gene")
s2 <- sFunc(t1, t2, d1, d2, n1, n2, Sbar1, Sbar2, "group2Gene")
pinv1 <- s1/(1 + s1)
pinv2 <- s2/(1 + s2)

combined <- as_tibble(combined)
combined <- combined %>% mutate(InvasionProbability = pinv1, pinv2 = pinv2)
combined <- combined %>% rename(InitialRatio = initialRatio)
sizeV <- 13

p1 <- ggplot(combined, aes(x = 1 -  meanPTS, y = varDur, fill = log(InvasionProbability), col = log(InvasionProbability), shape = InitialRatio)) +
  geom_point(size = 2) +
  xlab("Repertoire Differentiation\n(1 - Mean PTS)") + ylab("Variance (Duration of Expression)") +
  theme_bw() + theme(
    plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = sizeV),
    axis.text.x = element_text(color = "black", size = sizeV, angle = 0),
    axis.text.y = element_text(color = "black", size = sizeV, angle = 0),
    legend.text = element_text(color = "black", size = sizeV, angle = 0),
    legend.title = element_text(color = "black", size = sizeV, angle = 0),
    strip.text = element_text(color = "black", size = sizeV, angle = 0),
    strip.background = element_blank()) +
  scale_color_gradient(name = "log(Estimated Group 1\nInvasion Probability)", low = "blue", high = "red") +
  scale_fill_gradient(name = "log(Estimated Group 1\nInvasion Probability)", low = "blue", high = "red") +
  scale_shape_discrete(name = "Initial ratio\n(group 1:group 2)")
print(p1) 

p2 <- ggplot(combined, aes(x = 1 -  meanPTS, y = varTrans, fill = log(InvasionProbability), col = log(InvasionProbability), shape = InitialRatio)) +
  geom_point(size = 2) +
  xlab("Repertoire Differentiation\n(1 - Mean PTS)") + ylab("Variance (Transmissibility)") +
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
  scale_color_gradient(name = "log(Estimated Group 1\nInvasion Probability)", low = "blue", high = "red") +
  scale_fill_gradient(name = "log(Estimated Group 1\nInvasion Probability)", low = "blue", high = "red") +
  scale_shape_discrete(name = "Initial ratio\n(group 1:group 2)")
print(p2)

p3 <- ggplot(combined, aes(x = 1 -  meanPTS, y = varFixedFitness, fill = log(InvasionProbability), col = log(InvasionProbability), shape = InitialRatio)) +
  geom_point(size = 2) +
  xlab("Repertoire Differentiation\n(1 - Mean PTS)") + ylab("Variance (Td)") +
  theme_bw() + theme(
    plot.title = element_text(color = "black", size = sizeV, hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_text(color = "black", size = sizeV),
    axis.text.x = element_text(color = "black", size = sizeV, angle = 0),
    axis.text.y = element_text(color = "black", size = sizeV, angle = 0),
    legend.text = element_text(color = "black", size = sizeV, angle = 0),
    legend.title = element_text(color = "black", size = sizeV, angle = 0),
    strip.text = element_text(color = "black", size = sizeV, angle = 0),
    strip.background = element_blank()) +
  scale_color_gradient(name = "log(Estimated Group 1\nInvasion Probability)", low = "blue", high = "red") +
  scale_fill_gradient(name = "log(Estimated Group 1\nInvasion Probability)", low = "blue", high = "red") +
  scale_shape_discrete(name = "Initial ratio\n(group 1:group 2)")
print(p3)

# Check log-domain validity; nonpositive/undefined probabilities cannot be log plotted.
bad_pinv <- sum(!is.finite(combined$InvasionProbability) |
                  combined$InvasionProbability <= 0, na.rm = TRUE) +
  sum(is.na(combined$InvasionProbability))
if (bad_pinv > 0) {
  warning(bad_pinv, " rows have nonpositive/nonfinite estimated group 1 invasion ",
          "probabilities; ggplot cannot show these on a log scale.")
}

p1_rml <- p1 + guides(fill = "none", colour = "none", shape = "none") 
p2_rml <- p2 + guides(fill = "none", colour = "none", shape = "none")
p3_rml <- p3 + guides(fill = "none", colour = "none", shape = "none")
legend <- get_legend(p1)
p1_legend <- as_ggplot(legend)

# Label the three trait panels from left to right; keep the legend untagged.
panel_tag_theme <- theme(
  plot.tag = element_text(face = "bold", size = sizeV + 2),
  plot.tag.position = "topleft"
)
p1_rml <- p1_rml + labs(tag = "a") + panel_tag_theme
p2_rml <- p2_rml + labs(tag = "b") + panel_tag_theme
p3_rml <- p3_rml + labs(tag = "c") + panel_tag_theme

pFinal <- (p1_rml | plot_spacer() | p2_rml | plot_spacer() | p3_rml | plot_spacer() | p1_legend) + plot_layout(ncol = 7, widths = c(1, 0.02, 1, 0.02, 1, 0.02, 0.83))

saveDir <- vg_figure_dir("10-31-2026", create = TRUE)
dir.create(saveDir, recursive = TRUE, showWarnings = FALSE)
ggsave(pFinal, file = paste0(saveDir, "PinvVarianceGroup1Genesn.pdf"), height = 4, width = 12)

