# 1. Make deseq file using locus tags identified by vince during rna dohmain progect
```sh
cd ~/mutans_usa/03-ADS_operon_HOMD
cat <(head -n 1 ../homd_map/read_counts.txt) <(grep -wf <(grep -Ew "arcA|arcB|arcC|arcD|arcT|arcR|queA|ccpA|ntcA|argR|comDE|ciaRH|vicRK" ~/rna_dohmain/homd_map/annotations.ads.txt | grep -w Streptococcus | awk '{print $1, $11}'  | awk '{print $1}') ../homd_map/read_counts.txt) > read_counts.strep.full_ads.txt
```
# 2. Run deseq for it
```R
library(DESeq2, warn.conflicts = F, quietly = T)
library(apeglm, warn.conflicts = F, quietly = T)
library(EnhancedVolcano, warn.conflicts = F, quietly = T)
library(dplyr, warn.conflicts = F, quietly = T)
library(viridis, warn.conflicts = F, quietly = T)
library(phyloseq, warn.conflicts = F, quietly = T)
library(phytools, warn.conflicts = F, quietly = T)
library(phyloseq.extended, warn.conflicts = F, quietly = T)
library(tidyr)
library(ggpubr)
library(ggtree)
library(gridExtra)
library(patchwork)
library("cowplot")
require(phylobase)
library(phangorn)
library(treeio)
library(tidyverse)
setwd("~/mutans_usa/03-ADS_operon_HOMD")
homd <- read.csv("~/rna_dohmain/homd_map/annotations.ads.txt", header=T, sep="\t", quote="")
homd2 <- filter(homd, Genus == "Streptococcus")

# reload data to filter samples of interest
metadata <- read.table("~/mutans_usa/map.txt", header=T, sep="\t")
# remove dashes from health categories or it will mess up downstream processing
# metadata$aliquot_type <- sub("-", "", metadata$aliquot_type)
row.names(metadata) <- metadata$sample_id
# read in gene counts file
genecounts <- read.table("~/mutans_usa/03-ADS_operon_HOMD/read_counts.strep.full_ads.txt", header=T, sep="\t", row.names=1)
# fix sample names in gene counts so they match the metadata
colnames(genecounts) <- sub("^X", "UF", colnames(genecounts))
genecounts <- genecounts[, -ncol(genecounts)]
# filter by HIV group
# submap <- metadata[metadata$tooth_health == "H",]
# filter out enamel cavity
submap <- metadata[metadata$tooth_health == "H" | metadata$tooth_health == "D" ,]
# filter gene count
subcount <- genecounts[, colnames(genecounts) %in% row.names(submap)]
# add pseudocount to avoid errors with size factor estimation
subcount <- subcount + 1
# reorder columns by metadata 
submap <- submap[colnames(subcount), ]
submap <- submap[order(colnames(subcount)),]
submap <- submap[match(colnames(subcount), submap$sample_id), ]
# colnames(genecounts)
# rownames(metadata)
# check to make sure that sample ids match between gene counts and metadata
setdiff(rownames(submap), colnames(subcount))
table(colnames(subcount)==submap$sample_id) # should return all true
# sum togther ads genes
# Create a new column with the part before the underscore
arc_group <- c("arcA", "arcB", "arcC", "arcD", "arcT")
arcR_group <- c("arcR")
queA_group <- c("queA")
ccpA_group <- c("ccpA")
ntcA_group <- c("ntcA")
argR_group <- c("argR")
comDE_group <- c("comDE")
ciaRH_group <- c("ciaRH")
vicRK_group <- c("vicRK")

counts_with_info <- homd2 %>%
  select(locus_tag, SEQ_ID, gene_corrected) %>%
  filter(gene_corrected %in% c(arc_group, arcR_group, queA_group, ccpA_group, ntcA_group, argR_group, comDE_group, ciaRH_group, vicRK_group)) %>%
  left_join(as.data.frame(subcount) %>% 
              tibble::rownames_to_column("locus_tag"), by = "locus_tag")
#subset counts
arc_df <- counts_with_info %>%
  filter(gene_corrected %in% arc_group)
arcR_df <- counts_with_info %>%
  filter(gene_corrected %in% arcR_group)
queA_df <- counts_with_info %>%
  filter(gene_corrected %in% queA_group)
ccpA_df <- counts_with_info %>%
  filter(gene_corrected %in% ccpA_group)
ntcA_df <- counts_with_info %>%
  filter(gene_corrected %in% ntcA_group)
argR_df <- counts_with_info %>%
  filter(gene_corrected %in% argR_group)
comDE_df <- counts_with_info %>%
  filter(gene_corrected %in% comDE_group)
ciaRH_df <- counts_with_info %>%
  filter(gene_corrected %in% ciaRH_group)
vicRK_df <- counts_with_info %>%
  filter(gene_corrected %in% vicRK_group)
# sum counts per sample
arc_sum <- arc_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
arc_sum <- arc_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_arcABCDT"))

arcR_sum <- arcR_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
arcR_sum <- arcR_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_arcR"))

queA_sum <- queA_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
queA_sum <- queA_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_queA"))

ccpA_sum <- ccpA_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
ccpA_sum <- ccpA_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_ccpA"))

ntcA_sum <- ntcA_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
ntcA_sum <- ntcA_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_ntcA"))

argR_sum <- argR_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
argR_sum <- argR_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_argR"))

comDE_sum <- comDE_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
comDE_sum <- comDE_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_comDE"))

ciaRH_sum <- ciaRH_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
ciaRH_sum <- ciaRH_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_ciaRH"))

vicRK_sum <- vicRK_df %>%
  group_by(SEQ_ID) %>%
  summarise(across(where(is.numeric), sum, na.rm = TRUE)) 
vicRK_sum <- vicRK_sum %>%
  mutate(SEQ_ID = paste0(SEQ_ID, "_vicRK"))

#combine
all(colnames(arc_sum) == colnames(arcR_sum)) && all(colnames(arc_sum) == colnames(queA_sum)) && all(colnames(arc_sum) == colnames(ccpA_sum)) && all(colnames(arc_sum) == colnames(ntcA_sum)) && all(colnames(arc_sum) == colnames(argR_sum)) && all(colnames(arc_sum) == colnames(comDE_sum)) && all(colnames(arc_sum) == colnames(ciaRH_sum)) && all(colnames(arc_sum) == colnames(vicRK_sum))
summed_subcount <- rbind(arc_sum, arcR_sum, queA_sum, ccpA_sum, ntcA_sum, argR_sum, comDE_sum, ciaRH_sum, vicRK_sum)
summed_subcount[is.na(summed_subcount)] <- 0
summed_subcount <- as.data.frame(summed_subcount)
row.names(summed_subcount) <- summed_subcount$SEQ_ID
summed_subcount$SEQ_ID <- NULL
summed_subcount <- round(summed_subcount)

# create deseq object
star_results <- DESeqDataSetFromMatrix(countData = summed_subcount, colData = submap, design = ~tooth_health)
star_results <- star_results[rowSums(counts(star_results)) >= 50,]
star_results
star_results$tooth_health <- factor(star_results$tooth_health, levels=c("D", "H"))

# run deseq
ptm <- proc.time()
se_star <- DESeq(star_results, fitType="local")
proc.time() - ptm 
# normalize counts
norm_counts <- log2(counts(se_star, normalized = TRUE)+1)

res <- results(se_star, alpha=0.05)
# order by p value
res <- res[order(res$padj),]
paste("number of genes with adjusted p value lower than 0.05: ", sum(res$padj < 0.05, na.rm=TRUE))
summary(res)
# [1] "number of genes with adjusted p value lower than 0.05:  99"

# out of 1455 with nonzero total read count
# adjusted p-value < 0.05
# LFC > 0 (up)       : 74, 5.1%
# LFC < 0 (down)     : 25, 1.7%
# outliers [1]       : 291, 20%
# low counts [2]     : 500, 34%
# (mean count < 7)
# [1] see 'cooksCutoff' argument of ?results
# [2] see 'independentFiltering' argument of ?results

# health is positive, dentin cavity negative
resLFC <- lfcShrink(se_star, coef="tooth_health_H_vs_D", type="apeglm")
resLFC <- resLFC[order(resLFC$padj),]
paste("number of genes with adjusted p value lower than 0.05: ", sum(resLFC$padj < 0.05, na.rm=TRUE))
summary(resLFC)
# [1] "number of genes with adjusted p value lower than 0.05:  91"

# out of 1455 with nonzero total read count
# adjusted p-value < 0.1
# LFC > 0 (up)       : 158, 11%
# LFC < 0 (down)     : 33, 2.3%
# outliers [1]       : 291, 20%
# low counts [2]     : 416, 29%
# (mean count < 4)
# [1] see 'cooksCutoff' argument of ?results
# [2] see 'independentFiltering' argument of ?results
baseMeanPerLvl <- sapply( levels(se_star$tooth_health), function(lvl) rowMeans( counts(se_star,normalized=TRUE)[,se_star$tooth_health== lvl] ) )
resLFC_df <- as.data.frame(resLFC)
baseMeanPerLvl_df <- as.data.frame(baseMeanPerLvl)
baseMeanPerLvl_df$gene_id <- rownames(as.data.frame(baseMeanPerLvl_df))
resLFC_df$gene_id <- rownames(resLFC_df)
#get baseman
# basemean_norm=rowMeans(counts(se_star, normalized=TRUE))


combined_df <- merge(resLFC_df, baseMeanPerLvl_df, by = "gene_id", all.x = TRUE)
rownames(combined_df) <- combined_df$gene_id
combined_df$gene_id <- NULL

# write results to file
resdf <- as.data.frame(combined_df)
homd2 <- filter(homd, Genus == "Streptococcus")
arcABCDT_seqids <- homd2 %>%
  filter(gene_corrected %in% arc_group) %>%
  pull(locus_tag) %>%
  unique()        
arcR_seqids <- homd2 %>%
  filter(gene_corrected %in% arcR_group) %>%
  pull(locus_tag) %>%
  unique() 
queA_seqids <- homd2 %>%
  filter(gene_corrected %in% queA_group) %>%
  pull(locus_tag) %>%
  unique() 
ccpA_seqids <- homd2 %>%
  filter(gene_corrected %in% ccpA_group) %>%
  pull(locus_tag) %>%
  unique()     
ntcA_seqids <- homd2 %>%
  filter(gene_corrected %in% ntcA_group) %>%
  pull(locus_tag) %>%
  unique()  
argR_seqids <- homd2 %>%
  filter(gene_corrected %in% argR_group) %>%
  pull(locus_tag) %>%
  unique()    
comDE_seqids <- homd2 %>%
  filter(gene_corrected %in% comDE_group) %>%
  pull(locus_tag) %>%
  unique()
ciaRH_seqids <- homd2 %>%
  filter(gene_corrected %in% ciaRH_group) %>%
  pull(locus_tag) %>%
  unique()  
vicRK_seqids <- homd2 %>%
  filter(gene_corrected %in% vicRK_group) %>%
  pull(locus_tag) %>%
  unique()  
homd2$locus_tag_new <- homd2$locus_tag
homd2$locus_tag_new[homd2$locus_tag %in% arcABCDT_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% arcABCDT_seqids], "_arcABCDT")
homd2$locus_tag_new[homd2$locus_tag %in% arcR_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% arcR_seqids], "_arcR")
homd2$locus_tag_new[homd2$locus_tag %in% queA_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% queA_seqids], "_queA")
homd2$locus_tag_new[homd2$locus_tag %in% ccpA_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% ccpA_seqids], "_ccpA")
homd2$locus_tag_new[homd2$locus_tag %in% ntcA_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% ntcA_seqids], "_ntcA")
homd2$locus_tag_new[homd2$locus_tag %in% argR_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% argR_seqids], "_argR")
homd2$locus_tag_new[homd2$locus_tag %in% comDE_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% comDE_seqids], "_comDE")
homd2$locus_tag_new[homd2$locus_tag %in% ciaRH_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% ciaRH_seqids], "_ciaRH")
homd2$locus_tag_new[homd2$locus_tag %in% vicRK_seqids] <- 
  paste0(homd2$locus_tag[homd2$locus_tag %in% vicRK_seqids], "_vicRK")

homd2$locus_tag <- NULL
homd2$gene <- NULL
homd2$gene_base <- NULL
homd2$gene_corrected <- NULL
homd2 <- homd2[grepl("arc|que|ccp|ntc|arg|com|cia|vic", homd2$locus_tag_new), ]
homd2 <- homd2 %>%
  mutate(
    locus_tag = str_replace(locus_tag_new, "_[^_]+_", "_")
  )
homd2$locus_tag_new <- NULL
homd3 <- distinct(homd2)
ann <- homd3[homd3$locus_tag %in% rownames(resdf),]
# reorder
rownames(ann) <- ann$locus_tag
sortrow <- rownames(ann)[order(match(rownames(resdf), rownames(ann)))]

resdf <- resdf[sortrow, , drop=FALSE]
ann <- ann[sortrow, , drop=FALSE]
# check that locus tags match between the two dataframes
table(rownames(resdf)==rownames(ann)) # should all return true
# if all are true, merge together
resdf <- cbind(resdf, ann)
resdf$genus <- resdf$Genus

colnames(resdf)[1:5] <- paste0(colnames(resdf)[1:5], "_HvD")
head(resdf)
resdf <- resdf[!is.na(resdf$Species), ]

write.table(resdf, file="deseq_results_ADS_UF-all.txt", quote=F, sep="\t")
save.image("ads_UF.RData")
```
# 3. Make heatmap
```R
library(DESeq2, warn.conflicts = F, quietly = T)
library(apeglm, warn.conflicts = F, quietly = T)
library(EnhancedVolcano, warn.conflicts = F, quietly = T)
library(dplyr, warn.conflicts = F, quietly = T)
library(viridis, warn.conflicts = F, quietly = T)
library(phyloseq, warn.conflicts = F, quietly = T)
library(phytools, warn.conflicts = F, quietly = T)
library(phyloseq.extended, warn.conflicts = F, quietly = T)
library(tidyr)
library(ggpubr)
library(ggtree)
library(gridExtra)
library(patchwork)
library("cowplot")
require(phylobase)
library(phangorn)
library(stringr)
library(tidyverse)
library(paletteer)
library(ggtreeExtra) 
setwd("~/mutans_usa/03-ADS_operon_HOMD")
load("ads_UF.RData")

#make tree
tree <- read.tree("/home/suzanne/rna_dohmain/07-ads_expression/vince_trees/strep_ads_operon/strep_606.ads_full_clean.treefile")
tree$node.label <- NULL
tree.root <- phytools::midpoint_root(tree)
tip_labels <- gsub("'","",rev(tree.root$tip.label))
gsub("'","",rev(tree$tip.label))

#Collapse and average by arc genes
filt_tooth <- filter(resdf, Genus == "Streptococcus")
filt_tooth2 <- filt_tooth %>% select('H', 'D', 'SEQ_ID', 'locus_tag', 'Corrected_Species','padj_HvD', 'log2FoldChange_HvD')

resdf <- resdf[, !duplicated(names(resdf))]
joined_df <- resdf
# joined_df$Strain_GCA <- paste0(joined_df$Genus_Species_Strain,"_",joined_df$GCA)

# group and get average base mean
group_SEQ <- joined_df %>%
  group_by(SEQ_ID, Corrected_Species, locus_tag) %>%
  summarise(
    up_HvD = sum(padj_HvD < 0.05 & log2FoldChange_HvD > 0, na.rm = TRUE),
    down_HvD = sum(padj_HvD < 0.05 & log2FoldChange_HvD < 0, na.rm = TRUE),
    average_baseMean_H = mean(H, na.rm = TRUE),
    average_baseMean_D = mean(D, na.rm = TRUE),
  )
group_SEQ <- as.data.frame(group_SEQ)


all((group_SEQ$down_HvD > 0) + (group_SEQ$up_HvD > 0) <= 1)
group_SEQ$one_HvD <- ifelse(group_SEQ$down_HvD >0, "D", ifelse(group_SEQ$up_HvD >0, "H", "not_significant"))


group_arcABCDT_tooth <- group_SEQ[grepl("arcABCDT", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_arcABCDT_tooth) <- group_arcABCDT_tooth$SEQ_ID
group_arcABCDT_tooth <-  dplyr::rename(group_arcABCDT_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_arcABCDT_tooth$SEQ_ID <- NULL

group_arcR_tooth <- group_SEQ[grepl("arcR", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_arcR_tooth) <- group_arcR_tooth$SEQ_ID
group_arcR_tooth <-  dplyr::rename(group_arcR_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_arcR_tooth$SEQ_ID <- NULL

group_queA_tooth <- group_SEQ[grepl("queA", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_queA_tooth) <- group_queA_tooth$SEQ_ID
group_queA_tooth <-  dplyr::rename(group_queA_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_queA_tooth$SEQ_ID <- NULL

group_ccpA_tooth <- group_SEQ[grepl("ccpA", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_ccpA_tooth) <- group_ccpA_tooth$SEQ_ID
group_ccpA_tooth <-  dplyr::rename(group_ccpA_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_ccpA_tooth$SEQ_ID <- NULL

group_ntcA_tooth <- group_SEQ[grepl("ntcA", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_ntcA_tooth) <- group_ntcA_tooth$SEQ_ID
group_ntcA_tooth <-  dplyr::rename(group_ntcA_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_ntcA_tooth$SEQ_ID <- NULL

group_argR_tooth <- group_SEQ[grepl("argR", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_argR_tooth) <- group_argR_tooth$SEQ_ID
group_argR_tooth <-  dplyr::rename(group_argR_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_argR_tooth$SEQ_ID <- NULL

group_comDE_tooth <- group_SEQ[grepl("comDE", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H,, average_baseMean_D)
row.names(group_comDE_tooth) <- group_comDE_tooth$SEQ_ID
group_comDE_tooth <-  dplyr::rename(group_comDE_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_comDE_tooth$SEQ_ID <- NULL

group_ciaRH_tooth <- group_SEQ[grepl("ciaRH", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_ciaRH_tooth) <- group_ciaRH_tooth$SEQ_ID
group_ciaRH_tooth <-  dplyr::rename(group_ciaRH_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_ciaRH_tooth$SEQ_ID <- NULL

group_vicRK_tooth <- group_SEQ[grepl("vicRK", group_SEQ$locus_tag), ] %>%
  filter(SEQ_ID %in% tree.root$tip.label) %>% select(SEQ_ID, average_baseMean_H, average_baseMean_D)
row.names(group_vicRK_tooth) <- group_vicRK_tooth$SEQ_ID
group_vicRK_tooth <-  dplyr::rename(group_vicRK_tooth,
    H = average_baseMean_H,
    # E = average_baseMean_E,
    D = average_baseMean_D
  )
group_vicRK_tooth$SEQ_ID <- NULL

# pruned_tree <- keep.tip(tree.root, group_SEQ$SEQ_ID)
group_SEQ <- group_SEQ %>%
  mutate(
    species_part = str_replace(Corrected_Species, "^[^_]+_", ""),
    species2 = paste0(species_part, "_", SEQ_ID)                  
  )

# fix group SEQ
group_SEQ_arcABCDT <- group_SEQ[grepl("arcABCDT", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_arcABCDT), value = TRUE)
group_SEQ_arcABCDT <- group_SEQ_arcABCDT %>%
  rename_with(.fn = ~ paste0(., "_arcABCDT"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_arcABCDT), value = TRUE)
group_SEQ_arcABCDT<-select(group_SEQ_arcABCDT,  "SEQ_ID", "Corrected_Species", "species2", one_cols)

group_SEQ_arcR <- group_SEQ[grepl("arcR", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_arcR), value = TRUE)
group_SEQ_arcR <- group_SEQ_arcR %>%
  rename_with(.fn = ~ paste0(., "_arcR"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_arcR), value = TRUE)
group_SEQ_arcR<-select(group_SEQ_arcR, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_queA <- group_SEQ[grepl("_queA", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_queA), value = TRUE)
group_SEQ_queA <- group_SEQ_queA %>%
  rename_with(.fn = ~ paste0(., "_queA"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_queA), value = TRUE)
group_SEQ_queA<-select(group_SEQ_queA, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_ccpA <- group_SEQ[grepl("_ccpA", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_ccpA), value = TRUE)
group_SEQ_ccpA <- group_SEQ_ccpA %>%
  rename_with(.fn = ~ paste0(., "_ccpA"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_ccpA), value = TRUE)
group_SEQ_ccpA<-select(group_SEQ_ccpA, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_ntcA <- group_SEQ[grepl("_ntcA", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_ntcA), value = TRUE)
group_SEQ_ntcA <- group_SEQ_ntcA %>%
  rename_with(.fn = ~ paste0(., "_ntcA"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_ntcA), value = TRUE)
group_SEQ_ntcA<-select(group_SEQ_ntcA, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_argR <- group_SEQ[grepl("_argR", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_argR), value = TRUE)
group_SEQ_argR <- group_SEQ_argR %>%
  rename_with(.fn = ~ paste0(., "_argR"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_argR), value = TRUE)
group_SEQ_argR<-select(group_SEQ_argR, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_comDE <- group_SEQ[grepl("_comDE", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_comDE), value = TRUE)
group_SEQ_comDE <- group_SEQ_comDE %>%
  rename_with(.fn = ~ paste0(., "_comDE"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_comDE), value = TRUE)
group_SEQ_comDE<-select(group_SEQ_comDE, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_ciaRH <- group_SEQ[grepl("_ciaRH", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_ciaRH), value = TRUE)
group_SEQ_ciaRH <- group_SEQ_ciaRH %>%
  rename_with(.fn = ~ paste0(., "_ciaRH"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_ciaRH), value = TRUE)
group_SEQ_ciaRH<-select(group_SEQ_ciaRH, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_SEQ_vicRK <- group_SEQ[grepl("_vicRK", group_SEQ$locus_tag), ]
one_cols <- grep("^one_", names(group_SEQ_vicRK), value = TRUE)
group_SEQ_vicRK <- group_SEQ_vicRK %>%
  rename_with(.fn = ~ paste0(., "_vicRK"), .cols = one_cols)
one_cols <- grep("^one_", names(group_SEQ_vicRK), value = TRUE)
group_SEQ_vicRK<-select(group_SEQ_vicRK, "SEQ_ID", "Corrected_Species", "species2" , one_cols)

group_split <- group_SEQ_arcABCDT %>%
  left_join(group_SEQ_arcR, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_queA, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_ccpA, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_ntcA, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_argR, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_comDE, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_ciaRH, by = c("SEQ_ID", "Corrected_Species", "species2")) %>%
  left_join(group_SEQ_vicRK, by = c("SEQ_ID", "Corrected_Species", "species2"))
head(group_split)
#expand to include all tip labels
rownames(group_split) <- group_split$SEQ_ID
all_seq_ids <- tree$tip.label
missing_seq_ids <- setdiff(all_seq_ids, group_split$SEQ_ID)
missing_data <- data.frame(matrix(NA, nrow = length(missing_seq_ids), ncol = ncol(group_split)))
rownames(missing_data) <- missing_seq_ids
colnames(missing_data) <- colnames(group_split)
group_split_joined <- rbind(group_split, missing_data)
group_split_joined <- group_split_joined[order(rownames(group_split_joined)), ]
group_split_joined$SEQ_ID<- row.names(group_split_joined) 
head(group_split_joined)
group_split_joined$one_HvD_arcABCDT[is.na(group_split_joined$one_HvD_arcABCDT)] <- "not_significant"
group_split_joined$species2[is.na(group_split_joined$species2)] <- "none"
group_split_joined$one_HvD_arcABCDT[is.na(group_split_joined$one_HvD_arcABCDT)] <- "not_significant"
group_split_joined$one_HvD_ntcA[is.na(group_split_joined$one_HvD_ntcA)] <- "not_significant"
# Vector of target genes to check
homd <- read.csv("~/rna_dohmain/homd_map/annotations.ads.txt", header=T, sep="\t", quote="")
target_genes <- c("arcA", "arcB", "arcC", "arcD", "arcT", "arcR", "queA", "ntcA", "ccpA", "argR", "comDE", "ciaRH", "vicRK")
df <- homd[, c("SEQ_ID", "gene_corrected")]
df_unique <- unique(df)
genes_present <- tapply(df_unique$gene_corrected, df_unique$SEQ_ID, unique)

missing_genes <- lapply(genes_present, function(genes) {
  setdiff(target_genes, genes)
})
missing_summary <- data.frame(
  SEQ_ID = names(missing_genes),
  missing_genes = sapply(missing_genes, function(x) paste(x, collapse = "_"))
)
missing_summary <- missing_summary[missing_summary$missing != "", ]
group_split_joined_full <- left_join(group_split_joined, missing_summary, by  = "SEQ_ID")
group_split_joined_full$missing_genes[is.na(group_split_joined_full$missing)] <- "none"
group_split_joined_full <- group_split_joined_full %>%
  mutate(
    missing_ccpA = if_else(str_detect(missing_genes, "ccpA"), "ccpA", "none"),
    has_argR = if_else(str_detect(missing_genes, "argR"), "none", "argR"),
    missing_comDE = if_else(str_detect(missing_genes, "comDE"), "comDE", "none"),
    missing_ciaRH = if_else(str_detect(missing_genes, "ciaRH"), "ciaRH", "none"),
    missing_vicRK = if_else(str_detect(missing_genes, "vicRK"), "vicRK", "none"),
    missing_operon = missing_genes %>%
      str_remove_all("_?ccpA") %>%
      str_remove_all("_?argR") %>%
      str_remove_all("_?comDE")%>%
      str_remove_all("_?vicRK")%>%
      str_remove_all("_?ciaRH")%>%
      str_replace_all("__+", "_") %>%
      str_replace_all("^_|_$", "") %>%
      if_else(. == "", "none", .)
  )

increased_by <- .0015
first_tip <- 2.05
# pruned_tree <- keep.tip(tree.root, group_SEQ$SEQ_ID)
# pruned_tree <- drop.tip(tree.root, setdiff(tree.root$tip.label, group_SEQ$SEQ_ID))
# pruned.root <- midpoint_root(pruned_tree)

p <- ggtree::ggtree(tree.root) %<+% group_SEQ +
  geom_tiplab(aes(label=species2), align = TRUE, size = 3.5, offset = 0.0) +
  geom_tippoint(aes(color = one_HvD, x = first_tip), size = 7, shape = 15) +
  scale_color_manual(
    name = "H vs D",
    values = c("D" = "#AA0A3B", "H" = "#24B45A", "not_significant" = "#7F7F7F")
  ) +
  theme(legend.position = "top")

pdf("tree.strep_ref.uf.pdf", height = 134, width =15)
  gheatmap(p,
         group_arcABCDT_tooth,
         width = 0.05,
         offset = 0.52,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") +
  scale_fill_gradient(low = "white", high = "black", na.value = "white")
dev.off()
system("~/.iterm2/imgcat tree.strep_ref.uf.pdf")

pdf("tree.strep_ref.uf.log10.pdf", height = 135, width =15)
  gheatmap(p,
         log10(group_arcABCDT_tooth),
         width = 0.05,
         offset = 0.52,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") +
  scale_fill_gradient(low = "white", high = "black", na.value = "white")
dev.off()
system("~/.iterm2/imgcat tree.strep_ref.uf.log10.pdf")


# add regulatory
group_split_joined_full$HvD_arcR_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_arcR == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_arcR %in% c("H", "D") & one_HvD_arcR != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_arcR) | one_HvD_arcR %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_arcR %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
group_split_joined_full$HvD_queA_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_queA == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_queA %in% c("H", "D") & one_HvD_queA != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_queA) | one_HvD_queA %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_queA %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
group_split_joined_full$HvD_ccpA_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_ccpA == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_ccpA %in% c("H", "D") & one_HvD_ccpA != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_ccpA) | one_HvD_ccpA %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_ccpA %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
group_split_joined$HvD_ntcA_regulation <- with(group_split_joined, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_ntcA == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_ntcA %in% c("H", "D") & one_HvD_ntcA != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_ntcA) | one_HvD_ntcA %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_ntcA %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
group_split_joined_full$HvD_argR_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_argR == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_argR %in% c("H", "D") & one_HvD_argR != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_argR) | one_HvD_argR %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_argR %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
))
group_split_joined_full$HvD_comDE_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_comDE == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_comDE %in% c("H", "D") & one_HvD_comDE != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_comDE) | one_HvD_comDE %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_comDE %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
group_split_joined_full$HvD_ciaRH_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_ciaRH == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_ciaRH %in% c("H", "D") & one_HvD_ciaRH != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_ciaRH) | one_HvD_ciaRH %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_ciaRH %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
group_split_joined_full$HvD_vicRK_regulation <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H", "D") & one_HvD_vicRK == one_HvD_arcABCDT, "pos_reg",
  ifelse(
    one_HvD_arcABCDT %in% c("H", "D") & one_HvD_vicRK %in% c("H", "D") & one_HvD_vicRK != one_HvD_arcABCDT, "neg_reg",
    ifelse(
      one_HvD_arcABCDT %in% c("H", "D") & (is.na(one_HvD_vicRK) | one_HvD_vicRK %in% c("NaN", "not_significant")), "no_reg",
      ifelse(
        (is.na(one_HvD_arcABCDT) | one_HvD_arcABCDT %in% c("NaN", "not_significant")) & one_HvD_vicRK %in% c("H", "D"), "reg",
        "none"
      )
    )
  )
))
# add direction
group_split_joined_full$HvD_arcR_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_arcR %in% c("H"), "no_H", ifelse(one_HvD_arcR %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_queA_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_queA %in% c("H"), "no_H", ifelse(one_HvD_queA %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_ccpA_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_ccpA %in% c("H"), "no_H", ifelse(one_HvD_ccpA %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_ntcA_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_ntcA %in% c("H"), "no_H", ifelse(one_HvD_ntcA %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_argR_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_argR %in% c("H"), "no_H", ifelse(one_HvD_argR %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_comDE_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_comDE %in% c("H"), "no_H", ifelse(one_HvD_comDE %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_ciaRH_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_ciaRH %in% c("H"), "no_H", ifelse(one_HvD_ciaRH %in% c("D"), "no_D", "not_significant")))))
group_split_joined_full$HvD_vicRK_direction <- with(group_split_joined_full, ifelse(
  one_HvD_arcABCDT %in% c("H"), "health",ifelse(one_HvD_arcABCDT %in% c("D"), "disease", ifelse(one_HvD_vicRK %in% c("H"), "no_H", ifelse(one_HvD_vicRK %in% c("D"), "no_D", "not_significant")))))

group_split_joined_full$HvD_arcR_comb <- paste0(group_split_joined_full$HvD_arcR_direction, "_", group_split_joined_full$HvD_arcR_regulation)
group_split_joined_full$HvD_comDE_comb <- paste0(group_split_joined_full$HvD_comDE_direction, "_", group_split_joined_full$HvD_comDE_regulation)
group_split_joined_full$HvD_queA_comb <- paste0(group_split_joined_full$HvD_queA_direction, "_", group_split_joined_full$HvD_queA_regulation)
group_split_joined_full$HvD_ccpA_comb <- paste0(group_split_joined_full$HvD_ccpA_direction, "_", group_split_joined_full$HvD_ccpA_regulation)
group_split_joined_full$HvD_ntcA_comb <- paste0(group_split_joined_full$HvD_ntcA_direction, "_", group_split_joined_full$HvD_ntcA_regulation)
group_split_joined_full$HvD_argR_comb <- paste0(group_split_joined_full$HvD_argR_direction, "_", group_split_joined_full$HvD_argR_regulation)
group_split_joined_full$HvD_ciaRH_comb <- paste0(group_split_joined_full$HvD_ciaRH_direction, "_", group_split_joined_full$HvD_ciaRH_regulation)
group_split_joined_full$HvD_vicRK_comb <- paste0(group_split_joined_full$HvD_vicRK_direction, "_", group_split_joined_full$HvD_vicRK_regulation)
sig_colors <- c(
  "health_pos_reg" = "#EE7600",
  "disease_pos_reg" = "#1c1c84",
  "health_neg_reg" = "#FFB92E",
  "disease_neg_reg" = "skyblue",
  "no_H_reg" = "tan4",
  "no_D_reg" = "#EEC591",
  "health_no_reg" = "#ffffff",
  "disease_no_reg" = "#ffffff",
  "health_NA" = "#ffffff" ,
  "disease_NA" = "#ffffff",
  "not_significant_none" = "#ffffff",
  "D" = "#AA0A3B", "H" = "#24B45A", "not_significant" = "#7F7F7F")


row.names(group_split_joined_full) <- group_split_joined_full$SEQ_ID
long_comb <- group_split_joined_full %>%
  select(SEQ_ID, ends_with("_comb"), one_HvD_arcABCDT) %>%
  pivot_longer(
    cols = -SEQ_ID,
    names_to = "variable",
    values_to = "value"
  ) %>%
  mutate(variable = sub("_comb$", "", variable))

long_reg <- group_split_joined_full %>%
  select(SEQ_ID, ends_with("_regulation")) %>%
  pivot_longer(
    cols = -SEQ_ID,
    names_to = "variable",
    values_to = "regulation"
  ) %>%
  mutate(variable = sub("_regulation$", "", variable)) 

heatmap_long <- long_comb %>%
  full_join(long_reg, by = c("SEQ_ID", "variable")) %>%
  select(SEQ_ID, variable, value, regulation)

heatmap_long$value <- factor(heatmap_long$value, levels = names(sig_colors))
heatmap_long$variable <- factor(heatmap_long$variable, levels = c("one_HvD_arcABCDT", "HvD_argR", "HvD_comDE", "HvD_ciaRH", "HvD_vicRK", "HvD_ccpA", "HvD_arcR", 
  "HvD_queA", "HvD_ntcA"))

filter(heatmap_long,SEQ_ID == "SEQF1527.1")
unique(filter(heatmap_long,variable == "HvD_ntcA")$value)

increased_by <- .045
first_tip <- 1.85
second_tip <- first_tip + increased_by + 0.01
third_tip <- second_tip + increased_by + 0.01
fourth_tip <-0.14
fifth_tip <- fourth_tip + increased_by
sixth_tip <- fifth_tip + increased_by
seventh_tip <- sixth_tip + increased_by
eighth_tip <- seventh_tip + increased_by
ninth_tip <- eighth_tip + increased_by
tenth_tip <- ninth_tip + increased_by
eleventh_tip <- tenth_tip + increased_by
twelth_tip <- eleventh_tip + increased_by

# pruned_tree <- keep.tip(tree.root, group_SEQ$SEQ_ID)
# pruned_tree <- drop.tip(tree.root, setdiff(tree.root$tip.label, group_SEQ$SEQ_ID))
# pruned.root <- midpoint_root(pruned_tree)

p <- ggtree(tree.root) %<+% group_split_joined_full +
  geom_tiplab(aes(label = species2), align = TRUE, size = 3.5, offset = 0.0) +
  geom_tippoint(aes(color = missing_operon, alpha = missing_operon, x = first_tip), size = 6, shape = 8, stroke =2) +
  scale_color_manual(
    name = "Missing genes",
    values = c(
     "arcR_queA_ntcA"             = "#417BA1", 
     "arcT_arcR_queA"             = "#F81493",  
     "arcD_arcT_arcR_queA"        = "#43B284", 
     "arcR_queA"                  = "#F89903",
     "ntcA"                       = "#9467BD",
     "queA"                       = "#CD3806",
     "none"                       = "white",   
     "arcA"                       = "white"
    ), na.value = "white"
  ) +
  ggnewscale::new_scale_color() +
  geom_tippoint(aes(color = missing_ccpA, alpha = missing_ccpA, x = second_tip), size = 6, shape = 8, stroke =2) +
  scale_color_manual(
    name = "Missing genes",
    values = c(
     "none"             = "white",  
     "ccpA"             = "black"
    ), na.value = "white"
  ) +
  ggnewscale::new_scale_color() +
  geom_tippoint(aes(color = has_argR, alpha = has_argR, x = third_tip), size = 6, shape = 8, stroke =2) +
  scale_color_manual(
    name = "Has argR",
    values = c(
     "argR"             = "#967969",
     "none"             = "white"
    ), na.value = "white"
  ) +
  scale_alpha_manual(
    values = c(
     "arcR_queA_ntcA" = 1, 
     "arcT_arcR_queA" = 1,  
     "arcD_arcT_arcR_queA" = 1, 
     "arcR_queA" = 1,
     "ntcA" = 1,
     "queA" = 1,
     "arcA" = 0, 
     "none" = 0.00,   
     "argR" = 1,
     "ccpA" = 1  
    ), na.value = 0.00,
    guide = "none" 
  ) +
  ggnewscale::new_scale_color() +
  ggnewscale::new_scale_fill() + 
  geom_fruit(
    data = heatmap_long,
    geom = geom_tile,
    mapping = aes(x = variable, y = SEQ_ID, fill = value),
    offset = fourth_tip,
    pwidth = 0.15
  ) +
  scale_fill_manual(values = sig_colors, na.value = "white") +
  theme(legend.position = "right") +
  ggnewscale::new_scale_color() +
  ggnewscale::new_scale_fill() 

increase_off <- 0.1
offset_1 <- 0.68
offset_2 <- offset_1 + increase_off
offset_3 <- offset_2 + increase_off
offset_4 <- offset_3 + increase_off
offset_5 <- offset_4 + increase_off
offset_6 <- offset_5 + increase_off
offset_7 <- offset_6 + increase_off
offset_8 <- offset_7 + increase_off
offset_9 <- offset_8 + increase_off

width_heat <- 0.06
p1 <-  gheatmap(p,
         log10(group_arcABCDT_tooth),
         width = width_heat,
         offset = offset_1,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p2 <-  gheatmap(p1,
         log10(group_argR_tooth),
         width = width_heat,
         offset = offset_2,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p3 <-  gheatmap(p2,
         log10(group_comDE_tooth),
         width = width_heat,
         offset = offset_3,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p4 <-  gheatmap(p3,
         log10(group_ciaRH_tooth),
         width = width_heat,
         offset = offset_4,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p5 <-  gheatmap(p4,
         log10(group_vicRK_tooth),
         width = width_heat,
         offset = offset_5,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p6 <-  gheatmap(p5,
         log10(group_ccpA_tooth),
         width = width_heat,
         offset = offset_6,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p7 <-  gheatmap(p6,
         log10(group_arcR_tooth),
         width = width_heat,
         offset = offset_7,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black") 
p8 <-  gheatmap(p7,
         log10(group_queA_tooth),
         width = width_heat,
         offset = offset_8,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black")

pdf("tree.strep_reg.uf.log10.pdf", height = 135, width =30)
gheatmap(p8,
         log10(group_ntcA_tooth),
         width = width_heat,
         offset = offset_9,
         colnames_position = "top",
         # colnames_angle = 45,
         # colnames_offset_y =.8,
         font.size = 3,
         color = "black")+
      scale_fill_gradient(low = "white", high = "black", na.value = "white")
dev.off()
system("~/.iterm2/imgcat tree.strep_reg.uf.log10.pdf")

pdf("tree.strep_reg.uf.log10.pdf", height = 135, width =30)
gheatmap(p)
dev.off()
system("~/.iterm2/imgcat tree.strep_reg.uf.log10.pdf")

comb_cols <- group_split_joined_full %>%
  select(Corrected_Species, ends_with("_comb"))
comb_long <- comb_cols %>%
  pivot_longer(
    cols = -Corrected_Species,
    names_to = "variable",
    values_to = "value"
  )

counts_by_species <- comb_long %>%
  group_by(Corrected_Species, variable, value) %>%
  summarise(count = n(), .groups = "drop") %>%
  arrange(Corrected_Species, desc(count))

counts_combined_simple <- counts_by_species %>%
  mutate(
    value_grouped = case_when(
      value %in% c("health_no_reg", "disease_no_reg", "health_NA", "disease_NA", "not_significant_none") ~ "no_reg",
      TRUE ~ value
    )
  ) %>%
  group_by(Corrected_Species, variable, value_grouped) %>%
  summarise(count = sum(count), .groups = "drop") %>%
  arrange(Corrected_Species, desc(count))

print(counts_combined_simple,n= 229)
unique(counts_combined_simple$value_grouped)


filt_tooth_avg <- filt_tooth %>%
  group_by(Corrected_Species) %>%
  summarise(
    avg_baseMean_HvD = mean(baseMean_HvD, na.rm = TRUE),
    avg_D = mean(D, na.rm = TRUE),
    avg_H = mean(H, na.rm = TRUE)
  )
filt_tooth_avg <- filt_tooth %>%
  group_by(Corrected_Species, SEQ_ID) %>%
  summarise(
    avg_baseMean_HvD = mean(baseMean_HvD, na.rm = TRUE),
    avg_D = mean(D, na.rm = TRUE),
    avg_H = mean(H, na.rm = TRUE),
    .groups = "drop"  # Optional: ungroup result
  ) %>%
  arrange(desc(avg_baseMean_HvD))
  ```

