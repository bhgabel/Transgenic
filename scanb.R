library(tidyverse)
library(scales)
library(ggbiplot)

scanb <- read.csv("scanb_prepped.csv", header=T)

scanb$PAM50 <- factor(scanb$PAM50, levels=c("Basal", "Normal", "Her2", "LumA", "LumB"))

#enrichment by MMR

ggplot(data=subset(scanb, !is.na(MMR)), aes(x=MMR, fill=PAM50)) +
  geom_bar(position="fill", stat="count", color="black") +
  # geom_text(stat="count", position=position_fill(vjust=0.5),
  #           aes(label=after_stat(count)), color="white") +
  theme_classic() +
  labs(title="SCAN-B PAM50 Enrichment by MMR Loss", y="Percentage", x=NULL) +
  scale_x_discrete(labels=c("Low MLH1", "Low MSH2", "Rest")) +
  scale_fill_manual(values=c('#E3E418', '#27AD81', '#31688E', '#443A83','#471164')) +
  scale_y_continuous(expand=c(0,0), labels=percent) +
  theme(axis.text.x=element_text(size=rel(1.5)),
        axis.text.y=element_text(size=rel(1.3)),
        axis.title.y=element_text(size=rel(1.5)),
        plot.title=element_text(size=rel(1.5), hjust=0.3),
        legend.text=element_text(size=rel(1.2)),
        legend.title=element_text(size=rel(1.3)))
ggsave("Images/SCANB_enrichment.tiff", dpi=600)

sink(file="SCANB_enrichment_stats.txt")
print("Counts")
table(scanb$PAM50, scanb$MMR)
print("Proportions")
round(proportions(table(scanb$PAM50, scanb$MMR), margin=2)*100, digits=1)
print("Overall")
chisq.test(table(scanb$PAM50, scanb$MMR))
print("MLH1 low vs rest - Basal")
fisher.test(table(scanb$PAM50 == "Basal", scanb$MMR == "MLH1"))
print("MSH2 low vs rest - Luminal A")
fisher.test(table(scanb$PAM50 == "LumA", scanb$MMR == "MSH2"))
print("MSH2 low vs rest - Luminal:")
fisher.test(table(scanb$PAM50 == "LumA" | scanb$PAM50 == "LumB", scanb$MMR == "MSH2"))
sink()

# cell cycle heatmap
cellcycle <- dplyr::select(scanb, all_of(c("StringTieName", "CCNC", "CDK3",
                           "CCND1", "CDK4", "CDK6", "CCNE1", "CDK2", "CCNA2",
                           "CDK1", "CCNB1", "MMR", "PAM50")))

cellcycle <- column_to_rownames(StringTieName)

#create df of just avg values
ccmeans <- cellcycle %>% group_by(MMR) %>% summarise_at(vars(CCNC:CCNB1), mean, na.rm=T)
ccmeans <- as.data.frame(ccmeans) %>% column_to_rownames(var="MMR")

#heatmap annotations and colors
annot_col <- select(cellcycle, "MMR", "PAM50")
annot_row <- data.frame(Phase=factor(c("G0/G1", "G0/G1", "G1/S", "G1/S", "G1/S",
                                       "G1/S", "G1/S/G2", "S/G2", "M", "M"),
                                     levels=c("G0/G1", "G1/S", "G1/S/G2", "S/G2", "M"),
                                     ordered=T),
                        row.names=colnames(cellcycle)[2:11])

color <- list("MMR"=c("None"="grey", "MLH1"="blue", "MSH2"="yellow"),
              "PAM50"=c("Basal"='#E3E418', "Normal"='#27AD81',
                        "Her2"='#31688E', "LumA"='#443A83', "LumB"='#471164'))

#overall heatmap
pheatmap(t(cellcycle[, c(2:11)]), scale="row",
         color=colorRampPalette(c("blue", "white", "red"))(100),
         show_colnames=F, cluster_rows=F, #cluster_cols=F,
         annotation_row=annot_row, legend=F,
         annotation_col=annot_col, annotation_colors=color,
         main="Differential Cell Cycle Markers in TCGA")
         #filename="Images/TCGA_heatmap_cellcycle_clustered.png")

#heatmap of mean expression grouped by MMR
pheatmap(mat=t(ccmeans),
         color=colorRampPalette(c("blue", "white", "red"))(100),
         cluster_rows=F, cluster_cols=F,
         annotation_row=annot_row, annotation_names_row=F,
         display_numbers=T, number_color="black",
         labels_col=c("MLH1", "MSH2", "Rest"), angle_col=0,
         main="Mean RSEM Expression by MMR Deficiency")
         #filename="Images/TCGA_heatmap_cellcycle_mean.png")
