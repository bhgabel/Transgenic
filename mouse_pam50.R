library(genefu)
library(tidyverse)
library(readxl)

# Load data from GEO mice
mat <- read_delim("Mouse/GSE27101-GPL4134_series_matrix.txt", delim='\t',
                  comment='!')

annot <- read_delim("Mouse/GPL4134_old_annotations.txt", delim='\t',
                    comment='#', skip=1)
problems(annot)

pam50 <- read.csv("pam50_gene_list.csv")

annot.pam50 <- annot %>%
  filter(tolower(GENE_SYMBOL) %in% tolower(pam50$probe)) %>% 
  arrange(GENE_SYMBOL)

mat.pam50 <- mat %>% filter(ID_REF %in% annot.pam50$ID) %>% 
  left_join(select(annot.pam50, 'ID', 'GENE_SYMBOL'), by=c('ID_REF' = 'ID')) %>% 
  relocate(GENE_SYMBOL, .after=1) %>% 
  arrange(GENE_SYMBOL)

mat.pam50.mean <- mat.pam50 %>% group_by(GENE_SYMBOL) %>%
  summarise_at(vars(GSM661689:GSM662250), mean)

mat.pam50.mean$GENE_SYMBOL <- toupper(mat.pam50.mean$GENE_SYMBOL)
mat.pam50.mean <- column_to_rownames(mat.pam50.mean, 'GENE_SYMBOL')

mat.pam50.mean <- data.frame(t(mat.pam50.mean))
mat.pam50.mean <- rownames_to_column(mat.pam50.mean, var="ID")

# Load data from transgenic mice
trans <- read_excel("Mouse/20250609 MLH1 MSH2 Tg Mice Tumors PAM50.xlsx")
temp <- data.frame(t(trans))
trans <- temp[-1, ]
colnames(trans) <- temp[1, ]

tg.mice <- trans[54:60,]
tg.mice[] <- lapply(tg.mice, as.numeric)
tg.mice <- as.data.frame(scale(tg.mice))
tg.mice <- rownames_to_column(tg.mice, var="ID")

mice <- full_join(tg.mice, mat.pam50.mean)


#classify patients with PAM50
data("pam50.robust")
gene_info <- read.csv("pam50_gene_list.csv")

#rename genes to match subtyping call
temp <- mice %>%
  rename(any_of(c("CDCA1" = "NUF2", "KNTC2" = "NDC80", "ORC6L" = "ORC6"))) %>% 
  dplyr::select(any_of(gene_info$probe))

pam50.pred <- molecular.subtyping(sbt.model = "pam50", data = temp,
                                  annot = gene_info, do.mapping = FALSE)

mice$PAM50 <- factor(pam50.pred$subtype,
                      levels=c("Basal", "Normal", "Her2", "LumA", "LumB"))

summary(mice$PAM50)

probs <- data.frame(mice$ID, mice$PAM50, pam50.pred$subtype.proba)


write.csv(probs, file="mouse_pam50_zscores.csv", row.names=F)
