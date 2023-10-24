rm(list = ls())
library(ggplot2)
library(dplyr)
library(tidyr)
library(pheatmap)
library(stringr)

# to re-run the creation of these objects:
#source("./NPX_load_data_and_wrangle.R")

load("./intermediate_data/NPX_matrix.Rdat")

panels = c("Olink Target 96 Inflammation\\(v\\.3024\\)",
           "Olink Target 96 Oncology II\\(v\\.7005\\)",
           "Olink Target 96 Metabolism\\(v\\.3405\\)")

# n assays per panel
sapply(panels, FUN = function(x){
  sum(str_detect(assay_metadata$panel,x))
})

# patients per factorial group
sample_metadata %>%
  filter(sample %in% colnames(NPX_matrix)) %>%
  mutate(bmi = bmiz > 1) %>%
  group_by(disease, bmi) %>%
  summarize(n())


NPX_all = NPX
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

(a = pheatmap(NPX_matrix,
         annotation_col = sample_metadata %>%
           select(sample, disease, bmiz) %>%
           tibble::column_to_rownames("sample"),
         fontsize = 6,
         treeheight_row = 10,
         annotation_row = assay_metadata %>%
           select(assay, panel) %>%
           tibble::column_to_rownames("assay"),
         legend = FALSE,
         show_rownames = FALSE,
         annotation_legend = FALSE,
         annotation_colors = list(
           disease = disease_colors
         ))
)

# try to winsorize to aid visualization 
# (squeeze extreme values to 5 and 95%ile)
library(DescTools)

NPX_winsor = apply(NPX_matrix, 1,
                   FUN = function(x) Winsorize(x)) %>%
  t() %>%
  apply(., 1,
                   FUN = function(x) (x - mean(x)) / sd(x)) %>%
  t() 
NPX_winsor = NPX_winsor[complete.cases(NPX_winsor),]
(b = pheatmap(NPX_winsor,
              #scale = "row",
              annotation_col = sample_metadata %>%
                select(sample, disease, bmiz) %>%
                tibble::column_to_rownames("sample"),
              fontsize = 6,
              treeheight_row = 10,
              annotation_row = assay_metadata %>%
                select(assay, panel) %>%
                tibble::column_to_rownames("assay"),
              show_rownames = FALSE,
              annotation_colors = list(
                disease = disease_colors
              ))
)

library(gridExtra)
ab = grid.arrange(arrangeGrob(grobs= list(a[[4]], b[[4]]),
                              ncol=2,
                              widths = c(1,1.5)))
ggsave("./plots/NPX_heatmaps.pdf", plot = ab, width = 12, height = 7)
ggsave("./plots/NPX_heatmaps.png", plot = ab, width = 12, height = 7)


## clustering of sample correlation matrix
(cormap = NPX_matrix %>%
  cor() %>%
  {.^2} %>%
  pheatmap(#scale = "row",
           annotation_col = sample_metadata %>%
             select(sample, disease, bmiz) %>%
             tibble::column_to_rownames("sample"),
           fontsize = 6,
           fontsize_col = 3,
           border_color = NA,
           annotation_names_col = FALSE,
           treeheight_row = 0,
           treeheight_col = 10,
           show_rownames = FALSE,
           annotation_colors = list(
             disease = disease_colors
           ))
)
ggsave("./plots/NPX_sample_cormap.png", plot = cormap, width = 3.5, height = 3)

# sorted heatmap of winsorized values
sample_order = sample_metadata %>%
  arrange(disease, bmiz) %>%
  pull(sample)
NPX_winsor = NPX_winsor[,sample_order]
(b = pheatmap(NPX_winsor,
              #scale = "row",
              cluster_cols = FALSE,
              annotation_col = sample_metadata %>%
                select(sample, disease, bmiz) %>%
                tibble::column_to_rownames("sample"),
              fontsize = 6,
              treeheight_row = 10,
              annotation_row = assay_metadata %>%
                select(assay, panel) %>%
                tibble::column_to_rownames("assay"),
              show_rownames = FALSE,
              annotation_colors = list(
                disease = disease_colors
              ))
)
ggsave("./plots/NPX_heatmap_all_sorted_by_disease_bmiz.png", 
       plot = b, width = 7, height = 7)


## PCA or PcoA 
NPX_winsor %>%
  #cor () %>%
  t() %>%
  prcomp() %>%
  {.$x} %>%
  as.data.frame() %>%
  tibble::rownames_to_column("sample") %>%
  left_join(sample_metadata) %>%
  ggplot(aes(x = PC1, y = PC2, color = disease))+
  geom_point()+
  scale_color_manual(values = disease_colors)+
  theme_light(8)+
  labs(x = paste0("PC1 (", NPX_winsor %>%
                    cor () %>%
                    prcomp() %>%
                    {100 * .$sdev[1] / sum(.$sdev)} %>%
                    round(2),
                  "%)"),
       y = paste0("PC2 (", NPX_winsor %>%
                    cor () %>%
                    prcomp() %>%
                    {100 * .$sdev[2] / sum(.$sdev)} %>%
                    round(2),
                  "%)"))
ggsave("./plots/NPX_PCA_winsor.pdf",
       dpi = 300, width = 5, height = 4)
ggsave("./plots/NPX_PCA_winsor.png",
       dpi = 300, width = 5, height = 4)

# which associates with bmiz? any?
x = NPX_winsor %>%
  t () %>%
  prcomp() %>%
  {.$x} %>%
  as.data.frame() %>%
  tibble::rownames_to_column("sample") %>%
  left_join(sample_metadata)
cors = c()
ps = c()
for (PC in 1:10){
  PC = x[,paste("PC", PC, sep = "")]
  cors = c(cors,
           cor(x$bmiz, PC))
  ps = c(ps,
         lm(PC ~ x$bmiz + x$disease) %>%
           summary() %>%
           coef() %>% 
           {.[2,4]})
}

plot(ps, cors)
text(x = ps,y = cors,labels = 1:10)
# The fifth and ninth principle component is the only one
# which significantly associates with bmiz
which(p.adjust(ps, "BH") < 0.05)

## PCA 3,4 with bmicat and disease 
cors[c(5,9)]^2
#[1] 0.17857281 0.09319526
NPX_winsor %>%
  t () %>%
  prcomp() %>%
  {.$x} %>%
  as.data.frame() %>%
  tibble::rownames_to_column("sample") %>%
  left_join(sample_metadata) %>%
  mutate(bmicat = ifelse(bmicat %in% 
                           c("Obesity","Overweight","Severe obesity"),
                         "Overweight or Obese",
                         bmicat)) %>%
  ggplot(aes(x = PC5, y = PC9, #shape = bmicat,
             color = bmiz))+
  geom_point()+
  scale_color_gradient(low = "green", high = "red")+
  #scale_color_manual(values = disease_colors)+
  theme_light(8)+
  labs(x = paste0("PC5 (", NPX_winsor %>%
                    cor () %>%
                    prcomp() %>%
                    {100 * .$sdev[5] / sum(.$sdev)} %>%
                    round(2),
                  "%)"),
       y = paste0("PC9 (", NPX_winsor %>%
                    cor () %>%
                    prcomp() %>%
                    {100 * .$sdev[9] / sum(.$sdev)} %>%
                    round(2),
                  "%)"))
ggsave("./plots/NPX_PCA_winsor_59_bmiz.pdf",
       dpi = 300, width = 5, height = 4)
ggsave("./plots/NPX_PCA_winsor_59_bmiz.png",
       dpi = 300, width = 5, height = 4)

#scatter
(a = NPX_winsor %>%
  t() %>%
  prcomp() %>%
  {.$x} %>%
  as.data.frame() %>%
  tibble::rownames_to_column("sample") %>%
  left_join(sample_metadata) %>%
  ggplot(aes(x = PC5, y = bmiz))+
  geom_point()+
  stat_smooth(method = "lm")+
  theme_light(8)+
  annotate("text",x = -5, y = 3,
           label = expression(paste("R"^2, " = 0.18")))
)
(b = NPX_winsor %>%
  t() %>%
  prcomp() %>%
  {.$x} %>%
  as.data.frame() %>%
  tibble::rownames_to_column("sample") %>%
  left_join(sample_metadata) %>%
  ggplot(aes(x = PC9, y = bmiz))+
  geom_point()+
  stat_smooth(method = "lm")+
  theme_light(8)+
  annotate("text",x = -5, y = 2.75,
           label = expression(paste("R"^2, " = 0.09")))
)
ab = gridExtra::grid.arrange(a,b, nrow = 1)
ggsave("./plots/NPX_PCA_vs_bmiz.pdf",
       plot = ab,
       dpi = 300, width = 10, height = 4)
ggsave("./plots/NPX_PCA_vs_bmiz.png",
       plot = ab,
       dpi = 300, width = 10, height = 4)
