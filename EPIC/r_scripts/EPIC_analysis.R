rm(list = ls())
#.libPaths(c("/home/riss/chaco001/projects/2023_turcotte/software/r_packages"))
source("./r_scripts/methylation_funcs.R")

########
# Load the data and add metadata
########
# 
# metadata = read.csv("./input/CombinedData_12152022.csv") %>%
#   mutate(Sample_Name = ID)
# 
# baseDir = "./input/2023_turcotte/Ryder_Project_001/"
# targets <- read.metharray.sheet(baseDir, pattern = "Sheet.csv")
# unique(targets$Sample_Name)
# metadata = left_join(targets, metadata)
# 
# RGSet <- read.metharray.exp(targets = metadata)
# 
# # gut-check
# with(metadata, paste(Slide, Array, sep = "_")) == colnames(RGSet)
# 
# # make the sample names easier to read
# sampleNames(RGSet) = metadata$Sample_Name
# 
# # remove the tube control
# ## Lets toss the positive control now
# keepers = metadata$Sample_Name != "NA10858_1"
# RGSet = RGSet[, keepers]
# metadata = metadata[keepers, ]
# # additionally, a bunch of healthy samples lack weight information, so lets toss those too
# # IMPORTANT NOTE: removing by bmicat NA tosses one sample which does have bmi.kg.m2. and which
# # is a suggested keeper. So if PIs want to use bmi.kg.m2, we can add back one samples
# keepers = !is.na(metadata$bmicat)
# RGSet = RGSet[, keepers]
# metadata = metadata[keepers, ] # 40 remain now
# #gut-check
# metadata$Sample_Name == colnames(RGSet)
# 
# 
# 
# # 1. QC--look for consistency in predicted sex vs. stated sex
# # note that there is one person where stated sex was F, but predicted
# # sex was male. Here, the prediction is just over threshold (-1.98 > -2).
# 
# mapped_set = mapToGenome(RGSet)
# sex = getSex(mapped_set)
# metadata$sex = sex$predictedSex
# metadata$xMed = sex$xMed
# metadata$yMed = sex$yMed
# metadata %>%
#   filter(!is.na(sex_MF)) %>%
#   filter(Sample_Name != "NA10858_1")  %>% # tube
#   mutate(sample = ifelse(Sample_Name %in% c("CB","SX00001A29"),
#                          Sample_Name, NA)) %>%
#   mutate(`predicted sex` = sex) %>%
#   mutate(`stated sex` = sex_MF) %>%
#   ggplot(aes(x = xMed, y = yMed, shape = `predicted sex`, color = `stated sex`,
#              label = sample))+
#   geom_point(size = 1)+
#   geom_abline(intercept = -2, slope = 1, linetype = "dashed")+
#   ggrepel::geom_text_repel(hjust = 0, show.legend = FALSE, size = 2)+
#   annotate("text", x = 11.5, y = 9.6, label = "default sex prediction threshold",
#            angle = 32, size = 2)+
#   theme_light(12)+
#   labs(x = "median X methylation",
#        y = "median Y methylation")
# ggsave("./plots/EPIC_qc_sex_prediction.png",
#        dpi = 300, width = 5, height = 3)
# 
# # 2. QC--check which samples have signals > threshold
# # show the samples which have median signals above the standard thresholds
# qc = getQC(preprocessRaw(RGSet))
# png("./plots/EPIC_qc_plotqc.png",width = 5, height = 5, res = 300, units = "in")
# plotQC(qc, badSampleCutoff = 10.5)
# dev.off()
# detP <- detectionP(RGSet)
# metadata = qc %>%
#   as.data.frame() %>%
#   mutate(Sample_Name = rownames(qc)) %>%
#   mutate(mean_detP = colMeans(detP)) %>%
#   mutate(avg_log2Intensity = (uMed + mMed) /2) %>%
#   left_join(metadata) %>%
#   mutate(suggested_keeper = ifelse(avg_log2Intensity > 10.5,
#                                    TRUE, FALSE))
# 
# metadata %>%
#   mutate(sample = str_sub(Sample_Name, -4, -1)) %>%
#   filter(!is.na(From)) %>%
#   ggplot(aes(x = avg_log2Intensity, y = mean_detP,
#              label = sample, color = bmiz > 1))+
#   geom_point(shape = 1)+
#   ggrepel::geom_text_repel(max.overlaps = 20, size = 2,
#                            force = 1, show.legend = FALSE)+
#   geom_vline(xintercept = 10.5, linetype = "dashed")+
#   labs(x = "average log2 probe\nintensity (higher better)",
#        y = "mean probe detection\np-value (lower better)")+
#   annotate("text", x = 10.5, y = 0.05, label = "default intensity QC threshold",
#            angle = 90, vjust = -1, size = 2)+
#   theme_light(12)
# ggsave("./plots/EPIC_qc_detP_and_log2_median_intensity_colored_by_obese.png",
#        dpi = 300, width = 5, height = 3)
# 
# ##########
# # Compare Normalization --  preprocessFunNorm for global differences
# # and preprocessQuantile for smaller differences. We end up being better off with preprocessQuantile
# ##########
# 
# quantile_set <- preprocessQuantile(RGSet)
# funnorm_set = preprocessFunnorm(RGSet)
# 
# # assuming we want overlapping peaks, quantile is the clear winner
# getBeta(RGSet) %>%
#   as.data.frame() %>%
#   pivot_longer(cols = colnames(.), names_to = "sample", values_to = "beta") %>%
#   mutate(normalization = "raw") %>%
#   rbind(getBeta(quantile_set) %>%
#           as.data.frame() %>%
#           pivot_longer(cols = colnames(.), names_to = "sample", values_to = "beta") %>%
#           mutate(normalization = "quantile")) %>%
#   rbind(getBeta(funnorm_set) %>%
#           as.data.frame() %>%
#           pivot_longer(cols = colnames(.), names_to = "sample", values_to = "beta") %>%
#           mutate(normalization = "funnorm")) %>%
#   mutate(normalization = factor(normalization,
#                                 levels = c("raw","funnorm","quantile"))) %>%
#   ggplot(aes(x = beta, color = sample))+
#   geom_density()+
#   facet_wrap(~normalization, ncol = 1)+
#   theme_light(12)
# ggsave("./plots/EPIC_densityplot_normalization_effect_on_beta.png",
#        dpi = 300, width = 7, height = 6)
# 
# # is the depth of the trough associated with sample quality?
# tmp = getBeta(quantile_set) %>%
#   as.data.frame() %>%
#   pivot_longer(cols = colnames(.), names_to = "Sample_Name", values_to = "beta") %>%
#   mutate(normalization = "quantile") %>%
#   left_join(metadata)
# a = tmp %>%
#   ggplot(aes(x = beta, color = suggested_keeper, group = Sample_Name))+
#   geom_density()+
#   theme_light(12)
# b = tmp %>%
#   ggplot(aes(x = beta, color = avg_log2Intensity > 10.5, group = Sample_Name))+
#   geom_density()+
#   theme_light(12)
# ab = gridExtra::grid.arrange(a,b,ncol = 1)
# ggsave("./plots/EPIC_qc_density_plot_diff_keeper_thresholds.png",
#        plot = b, dpi = 300, width = 5, height = 3)
# 
# 
# ### remove the suggested tossers
# keepers = metadata$suggested_keeper
# RGSet = RGSet[, keepers]
# metadata = metadata[keepers, ] # 22 remain now
# quantile_set = quantile_set[, keepers]
# detP = detP[, keepers]
# #gut-check
# metadata$Sample_Name == colnames(RGSet)
# metadata$Sample_Name == colnames(quantile_set)
# metadata$Sample_Name == colnames(detP)
# 
# # toss undetected probes
# detP <- detP[match(featureNames(quantile_set),rownames(detP)),]
# keep <- rowSums(detP < 0.01) >= (ncol(quantile_set) * 1)
# table(keep) # 50769 probes to toss, 815090 to keep
# # Subset the GenomicRatioSet
# quantile_set = quantile_set[keep,]
# RGSet = RGSet[keep, ]
# 
# # toss SNPS
# quantile_set = minfi::dropLociWithSnps(quantile_set)
# save(list = c("metadata","quantile_set", "RGSet"), file = "./intermediate_data/EPIC_data.Rdat")





load("./intermediate_data/EPIC_data.Rdat")

#0 some basic plots
metadata %>%
  ggplot(aes(x = bmicat))+
  geom_bar()


###
# PCA plots 
###
plot_MDS(quantile_set, metadata %>%
           mutate(group = paste(From, bmicat)), c(1,2), color = "age.y.", 
         size = "bmiz", shape = "sex_MF")+
  theme_light()+
  scale_color_gradient(low = "green", high = "darkblue")+
  ggrepel::geom_text_repel(aes(label = ifelse(
                                          str_sub(Sample_Name, -4, -1) %in% c("1EF9","10B0"),
                                          str_sub(Sample_Name, -4, -1), NA)),
                           max.overlaps = 1)
ggsave("./plots/EPIC_PCA12.png",
       dpi = 300, width = 8, height = 5)

plot_MDS(quantile_set, metadata %>%
           mutate(group = paste(From, bmicat)), c(3,4), color = "age.y.", 
         size = "bmiz", shape = "sex_MF")+
  theme_light()+
  scale_color_gradient(low = "green", high = "darkblue")
ggsave("./plots/EPIC_PCA34.png",
       dpi = 300, width = 8, height = 5)

plot_MDS(quantile_set, metadata %>%
           mutate(group = paste(From, bmicat)), c(5,6), color = "age.y.", 
         size = "bmiz", shape = "sex_MF")+
  theme_light()+
  scale_color_gradient(low = "green", high = "darkblue")
ggsave("./plots/EPIC_PCA56.png",
       dpi = 300, width = 8, height = 5)

plot_MDS(quantile_set, metadata %>%
           mutate(group = paste(From, bmicat)), c(7,8), color = "age.y.", 
         size = "bmiz", shape = "sex_MF")+
  theme_light()+
  scale_color_gradient(low = "green", high = "darkblue")
ggsave("./plots/EPIC_PCA78.png",
       dpi = 300, width = 8, height = 5)


#### hierarchical clustering of m-vals
rownames(metadata) = NULL

mvals = getM(quantile_set)
(phm = mvals %>%
    cor() %>%
    {. ^2} %>%
    pheatmap::pheatmap(annotation_col =
                         metadata %>%
                         tibble::column_to_rownames("Sample_Name") %>%
                         select(From, bmiz, sex_MF, age.y.),
                       fontsize = 8,
                       show_rownames = FALSE,
                       treeheight_row = 0)
)
ggsave("./plots/EPIC_heatmap_sample_r2.png",
       dpi = 300, width = 8, height = 6.3, plot = phm)

# toss sex chromosomes
library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
anno = getAnnotation(IlluminaHumanMethylationEPICanno.ilm10b4.hg19)
anno_sub <- anno[match(rownames(quantile_set),rownames(anno)),]
all(rownames(quantile_set) == rownames(anno_sub))
not_XY = ! ( anno_sub$chr %in% c("chrX", "chrY")) #
quantile_set = quantile_set[not_XY, ]
anno_sub = anno_sub[not_XY, ]
all(rownames(quantile_set) == rownames(anno_sub))
sum(! ( anno_sub$chr %in% c("chrX", "chrY"))) / nrow(quantile_set)  # all removed

mvals = getM(quantile_set)

# subset just the top 10k most variable for hierarchical clustering
var = apply(mvals,1, FUN = function(x) sd(x))
threshold = sort(var, decreasing = TRUE)[20000]
mvals_sub = mvals[var > threshold, ]

(phm = mvals_sub %>%

    pheatmap::pheatmap(annotation_col =
                         metadata %>%
                         tibble::column_to_rownames("Sample_Name") %>%
                         select(bmicat, age.y.),
                       fontsize = 8,
                       scale = "row",
                       show_rownames = FALSE,
                       treeheight_row = 0,
                       treeheight_col = 20,
                       annotation_names_col = FALSE
                       )
)
phm
ggsave("./plots/EPIC_heatmap_zscaled_20krows.png",
       dpi = 300, width = 5, height = 5, plot = phm)

col_order = metadata$Sample_Name[order(metadata$bmiz)]
(phm = mvals_sub[,col_order] %>%
    pheatmap::pheatmap(annotation_col =
                         metadata %>%
                         tibble::column_to_rownames("Sample_Name") %>%
                         select(bmiz, bmicat, age.y.),
                       fontsize = 8,
                       scale = "row",
                       cluster_cols = FALSE,
                       show_rownames = FALSE,
                       treeheight_row = 0,
                       treeheight_col = 0,
                       annotation_names_col = FALSE
    )
)
phm
ggsave("./plots/EPIC_heatmap_zscaled_20krows_sorted_cols.png",
       dpi = 300, width = 5, height = 5, plot = phm)



#######
# the final model, blocked on donor and Slide
#######

# as discussed, we drop the underweight, and we bin the overweight and up
keepers = metadata$Sample_Name[!is.na(metadata$bmiz) & metadata$bmicat != "Underweight"]
metadata = metadata %>%
  filter(Sample_Name %in% keepers) %>%
  mutate(overweight = bmiz > 1)
mvals = mvals[, keepers]
quantile_set = quantile_set[, keepers]

library(limma)
design = model.matrix(~0 + From + Slide + sex_MF+  overweight,
                      data = metadata)
fit = lmFit(mvals, design)
fit2 <- contrasts.fit(fit, coef = "overweightTRUE")
fit2 <- eBayes(fit2)

summary(decideTests(fit2)) # 1 down, 23 up

topTable(fit2, n = Inf, coef = "overweightTRUE",  p.value = 0.05)

beta_vals = getBeta(quantile_set)
sig_cpgs = rownames(topTable(fit2, n = Inf, coef = "overweightTRUE",  p.value = 0.05))
#plot_cpgs is a function in ./r_scripts/methylation_funcs.R
beta_vals[rownames(beta_vals) %in% sig_cpgs, ] %>%
  as.data.frame() %>%
  tibble::rownames_to_column("cpg") %>%
  pivot_longer(-cpg, names_to = "ID", values_to = "beta") %>%
  left_join(metadata) %>%
  mutate(overweight = factor(overweight,levels = c(TRUE,FALSE))) %>%
  left_join(topTable(fit2, n = Inf, coef = "overweightTRUE",  p.value = 0.05) %>%
              tibble::rownames_to_column("cpg")) %>%
  mutate(cpg = factor(cpg, levels = unique(cpg[order(logFC)]))) %>%
  ggplot(aes(x = cpg, y = beta, color = overweight,
             fill = overweight))+
  geom_point(position = position_dodge(width = 1))+
  stat_summary(geom = "bar", alpha = 0.3,
               fun = mean, aes(group = overweight), position = position_dodge())+
  theme_light(12)+
  coord_flip()+
  labs(x = "", y = "beta value")
ggsave("./plots/EPIC_dmp_beta_vs_overweight.png",
       dpi = 300, width = 8, height = 6)

(phm = beta_vals[rownames(beta_vals) %in% sig_cpgs, metadata$Sample_Name[order(metadata$bmiz)]] %>%
  pheatmap::pheatmap(treeheight_row = 0,
                     treeheight_col = 0,
                     fontsize = 8,border_color = NA,annotation_names_col = FALSE,
                     cluster_cols = FALSE,
                     annotation_col = metadata %>%
                       tibble::column_to_rownames("Sample_Name") %>%
                       mutate(overweight = ifelse(overweight, "yes", "no")) %>%
                       dplyr::select(overweight))
)
ggsave("./plots/EPIC_heatmap_dmp_beta_vs_overweight.png",
       plot = phm,
       dpi = 300, width = 5, height = 4)

sig_CpGs_relaxed = topTable(fit2, n = Inf, coef = "overweightTRUE",  p.value = 0.1)
sig_CpGs_relaxed %>%
  mutate(dir = logFC > 0) %>%
  pull(dir) %>% table # 22 down, 187 up in overweight

sig_anno = anno[rownames(sig_CpGs_relaxed),
                c("Name","chr","pos","strand",
                  "UCSC_RefGene_Name",
                  "UCSC_RefGene_Group",
                  "Relation_to_Island", 
                  "Regulatory_Feature_Group")] %>%
  as.data.frame() %>%
  left_join(sig_CpGs_relaxed %>%
              tibble::rownames_to_column("Name"))
write.table(sig_anno, "./output/EPIC_topcpgs.tsv")

library(missMethyl)
gst_down <- gometh(sig.cpg=row.names(toptbl %>%
                                  filter(logFC < 0)), all.cpg=row.names(fit2), collection="GO",
              plot.bias=TRUE)
# none even close to significant
gst_down %>% 
  filter(FDR < 0.25)
gst_up <- gometh(sig.cpg=row.names(toptbl %>%
                                       filter(logFC > 0)), all.cpg=row.names(fit2), collection="GO",
                   plot.bias=TRUE)
gst_up %>% 
  filter(FDR < 0.25)
