rm(list = ls())
library(tidyr)
library(dplyr)
library(ggplot2)

# load data and format
# all of the data seems to have gone into this one, except for 6 samples. 
NPX = read.csv("./Ryder_Project_002_Plasma_Data_Package/Ryder_Project_002_Plasma_NPX.csv") %>%
  pivot_longer(-c(sample), names_to = "assay", values_to = "NPX") %>%
  group_by(assay) %>%
  mutate(detected = NPX >= NPX[sample == "LOD"]) %>%
  mutate(plates = "plasma") %>%
  ungroup() %>%
  rbind(
    read.csv("./Ryder_Project_002_Serum_Data_Package/Ryder_Project_002_Serum_NPX.csv") %>%
    pivot_longer(-c(sample), names_to = "assay", values_to = "NPX") %>%
    group_by(assay) %>%
    mutate(detected = NPX >= NPX[sample == "LOD"]) %>%
    mutate(plates = "serum") %>%
    ungroup()
  ) %>%
  filter(!is.na(NPX))# grabbed a few accidental empty columns
  
sample_metadata = read.csv("./CombinedData_12152022.csv") %>%
  mutate(sample = ID) %>%
  dplyr::select(-ID) %>% 
  mutate(disease = ifelse(From == "CEC", "control", "B-ALL")) %>%
  mutate(disease = factor(disease, levels = c("control","B-ALL"))) 

make_row1_colnames = function(df){
  names(df) = df[1,]
  df[-1,]
}

assay_metadata = read.csv("./Ryder_Project_002_Plasma_Data_Package/assay_metadata.csv",
                          header = FALSE) %>%
  t() %>%
  as.data.frame() %>%
  make_row1_colnames() %>%
  mutate(assay = Assay) %>%
  dplyr::select(-Assay) %>%
  group_by(assay, `Uniprot ID`) %>%
  summarize(panel = paste(Panel, collapse = ","))

qc_data = read.csv("./Ryder_Project_002_Plasma_Data_Package/qc_data.csv",
                   header = FALSE) %>%
  t() %>%
  as.data.frame() %>%
  make_row1_colnames() %>%
  pivot_longer(-c(Panel, Assay),
               names_to = "sample") %>%
  mutate(panel = stringr::str_split(Panel, " ", simplify = TRUE)[,4]) %>%
  filter(value %in% c("Warning", "Fail")) %>%
  group_by(sample) %>%
  summarize(n_warnings = n())

# remove bad samples with at least two warnings
bad_samples = c("SX000007D4", "SX00001FAD","SX00001EF9")
# note other samples with one warning
warning_samples = c("SX000026E5", "130671", "231002")

NPX = left_join(NPX, sample_metadata, by = "sample") %>%
  left_join(assay_metadata) %>%
  filter(!(sample %in% bad_samples)) %>%
  mutate(warning = ifelse(sample %in% warning_samples,
                          TRUE, FALSE))

# convert LOD from a sample to its own column
NPX = NPX %>%
  filter(sample == "LOD", plates == "plasma") %>%
  mutate(LOD = NPX) %>%
  select(assay, LOD) %>%
  right_join(NPX, by = "assay") %>%
  filter(sample != "LOD")

# find assays with all samples below LOD
undetected_assays = NPX %>%
  filter(!(sample %in% c("Sample Pool",
                         "LOD"))) %>%
  group_by(assay) %>%
  filter(0 == sum(detected)) %>%
  ungroup() %>%
  pull(assay) %>% unique

#  [1] "MCP.3"     "GDNF"      "IL.20RA"   "IL2"       "TSLP"      "SLAMF1"   
#.     "FGF.5"     "IL.15RA"   "IL.22.RA1" "Beta.NGF"  "ARTN"      "IL.20"    
#  [13] "CCL28"     "IL33"      "IL4"       "LIF"       "NRTN"      "NT.3"  

# remove fully undetected assays
NPX = NPX %>%
  filter(!(assay %in% undetected_assays))

NPX %>%
  filter(!(sample %in% c("Sample Pool",
                         "LOD"))) %>%
  group_by(assay) %>%
  summarize(n = sum(detected)) %>%
  mutate(assay = factor(assay,
                        levels = assay[order(n,
                                            decreasing = TRUE)])) %>%
  filter(n < 86) %>%
  ggplot(aes(x = assay, y = n, fill = n < 20))+
  geom_bar(stat = "identity")+
  coord_flip()+
  scale_fill_manual(values = c("grey","red"))+
  theme_light(6)+
  theme(legend.position = "none")+
  labs(x = "", y = "n > LOD")
ggsave("./plots/NPX_n_over_LOD_barplot.png",
       dpi = 300, width = 2, height = 5)

# need at least 25% of samples to have detected
lowdetected_assays = NPX %>%
  filter(!(sample %in% c("Sample Pool",
                         "LOD"))) %>%
  group_by(assay) %>%
  filter(sum(detected) < 20) %>%
  ungroup() %>%
  pull(assay) %>% unique
#[1] "IL7"        "IL.17C"     "IL.17A"     "IL.2RB"     "IL.1.alpha"
#[6] "TGF.alpha"  "FGF.23"     "IL.10RA"    "IL.24"      "IL13"      
#[11] "SIRT2"      "EN.RAGE"    "CASP.8"     "CX3CL1"     "ST1A1"     
#[16] "IL5"        "S100P"      "DIABLO"     "NQO2"  
NPX = NPX %>%
  filter(!(assay %in% lowdetected_assays))


# convert the data to a matrix
NPX_matrix = NPX %>%
  filter(sample != "Sample Pool") %>%
  mutate(NPX = ifelse(NPX < LOD, LOD, NPX)) %>%
  filter(!is.na(bmiz)) %>%
  select(sample, assay, NPX) %>%
  pivot_wider(names_from = "assay", values_from = "NPX") %>%
  tibble::column_to_rownames("sample") %>%
  as.matrix() %>% 
  t()

save(NPX, NPX_matrix, sample_metadata, assay_metadata, 
     file = "./intermediate_data/NPX_matrix.Rdat")
