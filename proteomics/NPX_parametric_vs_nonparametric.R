rm(list = ls())
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(stringr)
#
# This script compares the Wilcox-sign rank test to the 
# t-test, in terms of the # of genes deemed significant in each case.
# The take-home is that they overlap 92%. 
# The differences are plotted and saved. 

# to re-run the creation of these objects:
#source("./NPX_load_data_and_wrangle.R")
load("./intermediate_data/NPX_matrix.Rdat")

panels = c("Olink Target 96 Inflammation\\(v\\.3024\\)",
           "Olink Target 96 Oncology II\\(v\\.7005\\)",
           "Olink Target 96 Metabolism\\(v\\.3405\\)")

disease_colors = c("B-ALL" = "#2D3047", "control" = "#FF9B51")

# For these plots, if an assay was marked as both Inflammation
# and Oncology, just change it to Inflammation, for better plotting
assay_metadata = assay_metadata %>%
  mutate(panel = ifelse(panel == "Olink Target 96 Inflammation(v.3024),Olink Target 96 Oncology II(v.7005)",
                        "Olink Target 96 Inflammation(v.3024)",
                        panel))

NPX = NPX %>% 
  filter(sample != "Sample Pool")
sample_metadata = sample_metadata %>%
  filter(sample %in% colnames(NPX_matrix))

library(gridExtra)

#####
# Statistics
# this runs a t.test and a wilcox sign-rank test
# separately for each proteins' NPX values, as a
# function of disease 
#####
results = data.frame()
for (this_assay in unique(NPX$assay)){
  dat = NPX %>% 
    filter(assay == this_assay) %>%
    filter(!is.na(NPX))
  wt = wilcox.test(dat$NPX[dat$disease == "control"],
              dat$NPX[dat$disease == "B-ALL"])
  med_diff = (median(dat$NPX[dat$disease == "B-ALL"]) - 
              median(dat$NPX[dat$disease == "control"]))
  lms = summary(lm(NPX ~ disease, data = dat))
  disease_p = lms$coefficients[2,4]
  disease_logFC = lms$coefficients[2,1]
  
  results = results %>% 
    rbind(data.frame(assay = this_assay, 
                     wilcox_p = wt$p.value, 
                     disease_p,
                     log2FC_median = med_diff,
                     log2FC_mean = disease_logFC))
}
# adjust for multiple comparisons
results = results %>%
  mutate(wilcox_p.adjust = p.adjust(wilcox_p,
                                    method = "BH")) %>%
  mutate(disease_p.adjust = p.adjust(disease_p,
                                    method = "BH")) 
# add stats data back into NPX data
NPX = left_join(NPX, results)

# scatter the p-values, and color by overlap between approaches
results %>%
  mutate(significance = case_when(
    disease_p.adjust < 0.05 & wilcox_p.adjust < 0.05 ~ "both",
    disease_p.adjust < 0.05 ~ "parametric only",
    wilcox_p.adjust < 0.05 ~ "non-parametric only",
    .default = "neither"
  )) %>%
  mutate(lab = ifelse(significance %in% c("both", "neither"),
                      NA, assay)) %>%
  ggplot(aes(x = disease_p.adjust, y = wilcox_p.adjust, 
             color = significance, label = lab))+
  geom_point(size = 1, shape = 1)+
  ggrepel::geom_text_repel(max.overlaps = 30,force = 50, force_pull =1,
                           min.segment.length = 0,size = 1.5,
                           segment.color = "black",
                           segment.size = .1)+
  theme_light(8)+
  labs(x = "adjusted parametric p-value",
       y = "adjusted non-parametric p-value")+
  xlim(-.1,1)+
  ylim(-.1,1)+
  theme(legend.key.height = unit(1, "mm"))
ggsave("./plots/NPX_compare_wilcox_lm.png",
       width = 4, height = 3, dpi = 300)

results %>%
  mutate(significance = case_when(
    disease_p.adjust < 0.05 & wilcox_p.adjust < 0.05 ~ "both",
    disease_p.adjust < 0.05 ~ "parametric only",
    wilcox_p.adjust < 0.05 ~ "non-parametric only",
    .default = "neither"
  )) %>%
  reframe(significance) %>%
  table

low_in_wilcox = results$assay[results$wilcox_p.adjust < 0.05 & 
                                 results$disease_p.adjust > 0.05]
library(ggbeeswarm)
NPX %>%
  filter(assay %in% low_in_wilcox) %>%
  ggplot(aes(x = disease, y = NPX))+
  geom_quasirandom(size = 1)+
  facet_wrap(~assay, scales = "free_y", nrow = 2)+
  theme_light(8)
ggsave("./plots/NPX_sig_in_wilcox_not_lm.png",
       dpi = 300, width = 5, height = 3)

low_in_lm = results$assay[results$wilcox_p.adjust > 0.05 & 
                            results$disease_p.adjust < 0.05]
NPX %>%
  filter(assay %in% low_in_lm) %>%
  ggplot(aes(x = disease, y = NPX))+
  geom_quasirandom(size = 1)+
  facet_wrap(~assay, scales = "free_y", nrow = 2)+
  theme_light(8)
ggsave("./plots/NPX_sig_in_lm_not_wilcox.png",
       dpi = 300, width = 5, height = 3)
