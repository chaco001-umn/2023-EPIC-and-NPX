rm(list = ls())
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(stringr)
library(ggrepel)
library(ggridges)
library(clusterProfiler)
library(ggbeeswarm)

# to re-run the creation of these objects:
#source("./NPX_load_data_and_wrangle.R")

load("./intermediate_data/NPX_matrix.Rdat")

disease_colors = c("B-ALL" = "#2D3047", "control" = "#FF9B51")

# For these plots, if an assay was marked as both Inflammation
# and Oncology, just change it to Inflammation, for better plotting
assay_metadata = assay_metadata %>%
  mutate(panel = ifelse(panel == "Olink Target 96 Inflammation(v.3024),Olink Target 96 Oncology II(v.7005)",
                        "Olink Target 96 Inflammation(v.3024)",
                        panel))

NPX = NPX %>% 
  filter(sample != "Sample Pool") %>%
  mutate(bmi = bmiz > 1)
sample_metadata = sample_metadata %>%
  filter(sample %in% colnames(NPX_matrix))

# we remove the underweight, because we are not sure
# if they should act more like healthy or overweight
underweight = sample_metadata$sample[sample_metadata$bmicat == "Underweight"]
# [1] "SX00002153" "SX000019C7" "SX000027E8" "SX00001DDD"
NPX = NPX %>%
  filter(!(sample %in% underweight))
NPX_matrix = NPX_matrix[,!(colnames(NPX_matrix) %in% underweight)]
sample_metadata = sample_metadata %>%
  filter(!(sample %in% underweight))
#####
# Statistics
#
# first we test a full-factorial model to see if the effect of 
# bmi differs by disease status. this is the case for one assay. 
results = data.frame()
for (this_assay in unique(NPX$assay)){
  dat = NPX %>% 
    filter(assay == this_assay) %>%
    filter(!is.na(NPX))
  lms = summary(lm(NPX ~ disease * bmi, data = dat))

  results = results %>% 
    rbind(data.frame(assay = this_assay, 
                     disease_p = lms$coefficients[2,4], 
                     bmi_p = lms$coefficients[3,4],
                     inter_p = lms$coefficients[4,4]))
}
results$inter_p.adjust = p.adjust(results$inter_p, method = "BH")
results$assay[results$inter_p.adjust < 0.1 ] # FURIN, NOMO1
NPX %>%
  filter(bmicat != "Underweight") %>%
  filter(assay %in% c("FURIN", "NOMO1")) %>%
  mutate(bmi = bmiz > 1) %>%
  ggplot(aes(x = disease, y = NPX, color = bmi, group = paste(disease, bmi)))+
  facet_wrap(~assay, ncol = 1, scales = "free")+
  stat_summary(fun = mean, shape = 20, size = 0.25,
               position = position_dodge(width = 0.75))+
  stat_summary(fun.data = mean_se, geom = "errorbar", 
               position = position_dodge(0.75), width = 0.5)+
  geom_quasirandom(dodge.width = 0.75, alpha = 0.5)+
  theme_light(8)+
  guides(color = guide_legend("bmiz > 1"))
ggsave("./plots/NPX_furin_nomo_interaction.png",
       dpi = 300, width = 4, height = 3)

#
# Since the interaction basically wasn't significant (in 2 of 239 tests),
# we drop that term and test both main effects. This is standard. 
# New test with no interaction term
results = data.frame()
for (this_assay in unique(NPX$assay)){
  dat = NPX %>% 
    filter(assay == this_assay) %>%
    filter(!is.na(NPX))
  lms = summary(lm(NPX ~ disease + bmi, data = dat))

  results = results %>% 
    rbind(data.frame(assay = this_assay, 
                     disease_p = lms$coefficients[2,4], 
                     disease_logFC = lms$coefficients[2,1],
                     bmi_p = lms$coefficients[3,4],
                     bmi_logFC = lms$coefficients[3,1]))
}
# adjust for multiple comparisons
results$disease_p.adjust = p.adjust(results$disease_p, method = "BH")
results$bmi_p.adjust = p.adjust(results$bmi_p, method = "BH")
# four were affecrted generally by bmi; show these
results$assay[results$bmi_p.adjust < 0.05] #[1] "GHRL"  "CDHR5" "APLP1" "SEZ6L"
NPX %>%
  filter(!is.na(bmiz)) %>%
  filter(assay %in% results$assay[results$bmi_p.adjust < 0.05])%>%
  mutate(bmi = bmiz > 1) %>%
  ggplot(aes(x = disease, y = NPX, color = bmi, group = paste(disease, bmi)))+
  facet_wrap(~assay, ncol = 2, scales = "free_y")+
  geom_quasirandom(dodge.width = 0.75, alpha = 0.5)+
  stat_summary(fun.data = mean_se, geom = "errorbar", color = "black",
               position = position_dodge(0.75), width = 0.5)+
  stat_summary(fun = mean, geom = "point",size = 1,color = "black",
               position = position_dodge(width = 0.75))+
  theme_light(8)+
  guides(color = guide_legend("bmiz > 1"))
ggsave("./plots/NPX_swarm_bmi_significant.png",
       dpi = 300, width = 4, height = 3)

# 128 assays were generally affected by disease status
results$assay[results$disease_p.adjust < 0.05] 
length(results$assay[results$disease_p.adjust < 0.05 & 
                       results$disease_logFC< -1])#16 down
results$assay[results$disease_p.adjust < 0.05 & results$disease_logFC > 1]#28 up

NPX = NPX %>% left_join(results)

# show a volcano plot
results %>%
  mutate(assay = ifelse(disease_p.adjust < 0.05 & abs(disease_logFC) > 1,
                        assay, NA)) %>%
  ggplot(aes(x = disease_logFC, y = -log10(disease_p.adjust),
             label = assay, size = !is.na(assay)))+
  scale_size_manual(values = c("FALSE" = 0.5, "TRUE" = 1))+
  geom_point()+
  geom_hline(yintercept = -log10(0.05), linetype = "dashed")+
  scale_x_continuous(breaks = c(-2,-1,0,1,2,3,4))+
  theme_light(12)+
  geom_text_repel(size = 2)+
  labs(x = "logFC (B-ALL vs. control)",
       y = "-log10(p)")+
  theme(legend.position = "none")
ggsave("./plots/NPX_volcano.png",
       dpi = 300, width = 5, height = 4)


## show ridgeplots for the significant, logFC > 1 changes
(a = NPX %>% 
    mutate(assay = factor(assay,
                          levels = unique(assay[
                            order(disease_p.adjust)
                          ]))) %>%
    filter(disease_p.adjust < 0.05) %>%
    filter(disease_logFC > 1) %>% 
    mutate(assay = factor(assay,
                          levels = unique(assay[order(disease_logFC)]))) %>%
    ggplot(aes(x = NPX, y = assay, fill = disease))+
    scale_fill_manual(values = disease_colors)+
    geom_density_ridges(alpha = 0.5, size = .1)+
    theme_light(8)+
    theme(panel.border = element_blank(),
          plot.title = element_text(hjust = 0.5,
                                    size = 8,
                                    face = "bold.italic"),
    )+
    labs(x = "NPX arbitrary units",y = "", title = "log2FC > 1")
)
(b = NPX %>% 
    mutate(assay = factor(assay,
                          levels = unique(assay[
                            order(disease_p.adjust)
                          ]))) %>%
    filter(disease_p.adjust <= 0.05) %>%
    filter(disease_logFC <=  -1) %>% 
    mutate(assay = factor(assay,
                          levels = unique(assay[order(disease_logFC,decreasing = TRUE)]))) %>%
    ggplot(aes(x = NPX, y = assay, fill = disease))+
    scale_fill_manual(values = disease_colors)+
    geom_density_ridges(alpha = 0.5, size = .1)+
    theme_light(8)+
    theme(panel.border = element_blank(),
          plot.title = element_text(hjust = 0.5,
                                    size = 8,
                                    face = "bold.italic"),
          legend.position = "none"
    )+
    labs(x = "NPX arbitrary units",
         y = "",
         title = "log2FC < -1")
)

ab = gridExtra::grid.arrange(b,a, ncol = 2, widths = c(1.5,2))
ggsave("./plots/NPX_ridgeplots_diff_over_logfc_1.pdf",
       plot = ab,
       width = 5, height = 4)
ggsave("./plots/NPX_ridgeplots_diff_over_logfc_1.png",
       plot = ab,
       width = 5, height = 4)

sorted_cols = sample_metadata$sample[order(paste(sample_metadata$disease,
                                                 sample_metadata$bmiz))]
library(DescTools)
NPX_winsor = apply(NPX_matrix, 1,
                   FUN = function(x) Winsorize(x)) %>%
  t() %>%
  apply(., 1,
        FUN = function(x) (x - mean(x)) / sd(x)) %>%
  t() 
NPX_winsor = NPX_winsor[complete.cases(NPX_winsor),]

(phm = NPX_winsor[row.names(NPX_winsor) %in% 
                    results$assay[results$disease_p.adjust < 0.001],
                  sorted_cols] %>%
    pheatmap( #scale = "row",
      annotation_col = sample_metadata %>%
        select(sample, disease, bmiz) %>%
        tibble::column_to_rownames("sample"),
      fontsize = 6,
      fontsize_row = 2.5,
      treeheight_row = 0,
      border_color = NA,
      # annotation_row = assay_metadata %>%
      #   select(assay, panel) %>%
      #   tibble::column_to_rownames("assay"),
      show_rownames = TRUE,
      show_colnames = FALSE,
      cluster_cols = FALSE,
      annotation_names_col = FALSE,
      annotation_colors = list(
        disease = disease_colors
      ))
)
ggsave("./plots/NPX_heatmap_significant_assays_not_clustered.png",
       plot = phm,
       width = 3, height = 3)

##
# Gene-set enrichment analysis on the disease data. 
# the stat is the signed -log10(p)
##

# function to extract a vector leading edge genes
get_leading_edge = function(gsea_result, description){
  gsea_result = as.data.frame(gsea_result)
  leading_edge = gsea_result$core_enrichment[gsea_result$Description == description]
  leading_edge = stringr::str_split(leading_edge, "/")[[1]]
  leading_edge
}

# helper func to plot
plot_leading_edge = function(gsea_result, NPX, description,
                             color = "disease"){
  leading_edge = get_leading_edge(gsea_result, description)
  if (color == "disease"){
    plt = NPX %>%
      filter(assay %in% leading_edge) %>%
      ggplot(aes(x = assay, y = NPX, color = disease))+
      scale_color_manual(values = disease_colors)    
  }else if (color == "bmi"){
    plt = NPX %>%
      filter(!is.na(bmiz)) %>%
      filter(assay %in% leading_edge) %>%
      ggplot(aes(x = assay, y = NPX, color = bmiz > 1))+
      scale_color_manual(values = c("TRUE" = "red","FALSE"="blue"))
  }
    plt+
    geom_quasirandom(size = 1, dodge.width = 1)+
    theme_light(8)+
    labs(x = "")+
    stat_summary(geom = "point", fun = mean, shape = "-", 
                 color = "gray", size = 4)+
    theme(strip.background = element_rect(fill = "lightgray"),
          strip.text = element_text(color = "black"))
}

# get the ranked list for gsea
disease_ranked_genelist = results %>%
  mutate(stat = -log10(disease_p) * sign(disease_logFC)) %>%
  pull(stat, name = assay) %>%
  sort(decreasing = TRUE)

# run gsea on BP
disease_gsea_result = gseGO(disease_ranked_genelist,ont = "BP",
                    maxGSSize = 140,
                    seed = 1,keyType = "SYMBOL",OrgDb = "org.Hs.eg.db")
disease_gsea_result = simplify(disease_gsea_result)

# plot the disease-related gsea
dp = dotplot(disease_gsea_result)+
  theme_light(8)
top_scatter= plot_leading_edge(disease_gsea_result, NPX, 
                               disease_gsea_result$Description[1])
mid_scatter = plot_leading_edge(disease_gsea_result, NPX,
                                disease_gsea_result$Description[2])+
  theme(legend.position = "none")
bottom_scatter = plot_leading_edge(disease_gsea_result, NPX, 
                                   disease_gsea_result$Description[3])+
  theme(legend.position = "none")
abc = gridExtra::grid.arrange(dp, top_scatter, mid_scatter,bottom_scatter,
                        layout_matrix = matrix(c(1,2,1,3,1,4), nrow = 3, byrow = TRUE),
                        widths = c(1, 1))
ggsave("./plots/NPX_gsea_disease.png",
       plot = abc, width = 8, height = 4)

# repeat above steps for bmi
bmi_ranked_genelist = results %>%
  mutate(stat = -log10(bmi_p) * sign(bmi_logFC)) %>%
  pull(stat, name = assay) %>%
  sort(decreasing = TRUE)

bmi_gsea_result = gseGO(bmi_ranked_genelist,ont = "BP",
                    maxGSSize = 140,
                    seed = 1,
                    keyType = "SYMBOL",
                    OrgDb = "org.Hs.eg.db")

bmi_gsea_result = simplify(bmi_gsea_result)
dp = dotplot(bmi_gsea_result)+
  theme_light(8)
top_scatter= plot_leading_edge(bmi_gsea_result, NPX, 
                               bmi_gsea_result$Description[1],
                               color ="bmi")
ab = gridExtra::grid.arrange(dp, top_scatter, nrow = 1, widths = c(1.5,2))
ggsave("./plots/NPX_gsea_bmi.png",
       plot = ab, width = 8, height = 2)

# save results table.
# this will the be significance table with certain PC luadings included
# also save as separate table the enrichment results

# enrichment results
enrich_tbl = as.data.frame(disease_gsea_result) %>%
  mutate(contrast = "disease (B-ALL vs. control") %>%
  rbind(as.data.frame(bmi_gsea_result) %>%
          mutate(contrast = "bmi ( > 1)")) %>%
  select(contrast,Description,ID,setSize,enrichmentScore,NES,pvalue,p.adjust,qvalue,rank,leading_edge,core_enrichment)
write.table(enrich_tbl, file = "./output/NPX_enrichment_table.tsv",
            sep = "\t")

# DE testing, and PC loading, results
results = NPX_winsor %>%
  t() %>%
  prcomp() %>%
  {.$rotation} %>%
  as.data.frame() %>%
  tibble::rownames_to_column("assay") %>%
  mutate(PC1_loading = PC1) %>%
  mutate(PC5_loading = PC5) %>%
  mutate(PC9_loading = PC9) %>%
  select(assay, PC1_loading, PC5_loading, PC9_loading) %>%
  right_join(results)
results = results %>%
  select(assay, disease_logFC, disease_p.adjust, bmi_logFC, bmi_p.adjust,
         PC1_loading, PC5_loading, PC9_loading)
write.table(results,"./output/NPX_stats_and_loadings.tsv",
            sep = "\t")
