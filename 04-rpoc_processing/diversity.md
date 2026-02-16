# 1. Make phyloseq object
```R
library(phyloseq)
library(Biostrings)
library(metagMisc)
setwd("~/mutans_usa/04-rpoc_processing")
#rpoc
#frequency
seqtab_rpoc <- read.table("./sequence_table.merged.txt", header=T, row.names=1)
asv_rpoc <-otu_table(seqtab_rpoc, taxa_are_rows=F)
#taxonomy
tax_tab_rpoc <- read.table("./taxonomy_bac2.txt", header=F, row.names=1, sep="\t")
tax_rpoc <- tax_table(as.matrix(tax_tab_rpoc))
#ref sequences
refseq_rpoc <- Biostrings::readDNAStringSet("./rep_set.fa")
#metadata
metadata <- read.csv("../map.txt", sep="\t", header=T, row.names=1)

map <- sample_data(metadata)
#merge into one phyloseq object
rpoc.pd <- merge_phyloseq(asv_rpoc, tax_rpoc, refseq_rpoc, map)
ps.dat <- prune_samples(sample_sums(rpoc.pd) > 1000, rpoc.pd)
ps.dat <- phyloseq_filter_prevalence(ps.dat, prev.trh=0.001, abund.trh=50, threshold_condition="OR")
# work around
otu <- t(as.data.frame(otu_table(ps.dat)))

prev_counts <- rowSums(otu > 0)
prevalence <- prev_counts / ncol(otu)

# total abundance per OTU
abundances <- rowSums(otu)

# apply filters
keep_taxa <- (prevalence > 0.02) | (abundances > 50)

# Prune to keep only passing OTUs
ps.dat <- prune_taxa(keep_taxa, ps.dat)

save.image("./ps.RData")
```
# 2. Run corncob
```R
library(coda4microbiome)
library(tidyverse)
library(phyloseq)

setwd("~/mutans_usa/04-rpoc_processing")
load("./ps.RData")
glom <- tax_glom(ps.dat, taxrank=rank_names(ps.dat)[7])
ps.dat.sub <- subset_samples(glom, tooth_health == "D" | tooth_health == "H")# remove any taxa with fewer than 50 counts and in at least 10% of samples post merging
sub <- filter_taxa(ps.dat.sub , function(x) sum(x > 15) > (0.05*length(x)), TRUE)
# pull data
dat <- t(as.data.frame(otu_table(sub)))
map <- sample_data(sub)

# get corresponding taxonomy name for each asv
taxa <- as(tax_table(sub), "matrix")
taxadf <- as.data.frame(taxa)
orderdf <- dplyr::select(taxadf, V8)
orderdf <- orderdf %>%
    rownames_to_column(var = "ASV")
# rename ASV at species level
dat <- as.data.frame(dat)
dat <- dat %>% 
    rownames_to_column(var = "ASV")
dat <- left_join(dat, orderdf, by=c('ASV'='ASV'))  
rownames(dat) <- paste(dat$V8, dat$ASV, sep="_")
dat <- dat[2:(length(dat)-1)] #remove last column
dat <- as.matrix(t(dat))

# merge metadata with asv table so response variable in same order
dat <- merge(dat, map, by="row.names")
# fix row names
rownames(dat) <- dat$Row.names

# define data and response variable
dif <- dim(dat)[2] - dim(map)[2]
x <- dat[,2:dif]
# make sure only numeric data
x <- select_if(x, is.numeric)
x# response variable
y <- as.factor(dat$tooth_health)
y
# z <- data.frame(Tooth_Classification = as.factor(dat$sex)) #possible cofound

geo_its <- coda_glmnet(x=x,y=y)
geo_its
sum(geo_its$`log-contrast coefficients`)

#positive taxa
coef<-geo_its$`log-contrast coefficients`
positives<-which(coef>=0)
op<-order(coef[positives], decreasing = TRUE)
geo_its$taxa.name[positives[op]]
#negative taxa
negatives<-which(coef<0)
on<-order(abs(coef[coef<0]), decreasing = TRUE)
geo_its$taxa.name[negatives[on]]

pdf("./bal.tooth.uf.species.pdf")
geo_its$`signature plot`
geo_its$`predictions plot`
dev.off()
system("~/.iterm2/imgcat ./bal.tooth.uf.species.pdf")

ps.dat.sub <- subset_samples(ps.dat, tooth_health == "D" | tooth_health == "H")# remove any taxa with fewer than 50 counts and in at least 10% of samples post merging
sub <- filter_taxa(ps.dat.sub , function(x) sum(x > 15) > (0.05*length(x)), TRUE)
# pull data
dat <- t(as.data.frame(otu_table(sub)))
map <- sample_data(sub)

# get corresponding taxonomy name for each asv
taxa <- as(tax_table(sub), "matrix")
taxadf <- as.data.frame(taxa)
orderdf <- dplyr::select(taxadf, V8)
orderdf <- orderdf %>%
    rownames_to_column(var = "ASV")
# rename ASV at species level
dat <- as.data.frame(dat)
dat <- dat %>% 
    rownames_to_column(var = "ASV")
dat <- left_join(dat, orderdf, by=c('ASV'='ASV'))  
rownames(dat) <- paste(dat$V8, dat$ASV, sep="_")
dat <- dat[2:(length(dat)-1)] #remove last column
dat <- as.matrix(t(dat))

# merge metadata with asv table so response variable in same order
dat <- merge(dat, map, by="row.names")
# fix row names
rownames(dat) <- dat$Row.names

# define data and response variable
dif <- dim(dat)[2] - dim(map)[2]
x <- dat[,2:dif]
# make sure only numeric data
x <- select_if(x, is.numeric)
x# response variable
y <- as.factor(dat$tooth_health)
y
# z <- data.frame(Tooth_Classification = as.factor(dat$sex)) #possible cofound

geo_its <- coda_glmnet(x=x,y=y)
geo_its
sum(geo_its$`log-contrast coefficients`)

#positive taxa
coef<-geo_its$`log-contrast coefficients`
positives<-which(coef>=0)
op<-order(coef[positives], decreasing = TRUE)
geo_its$taxa.name[positives[op]]
#negative taxa
negatives<-which(coef<0)
on<-order(abs(coef[coef<0]), decreasing = TRUE)
geo_its$taxa.name[negatives[on]]

pdf("./bal.HvD.uf.asv.pdf", height = 15)
geo_its$`signature plot`
geo_its$`predictions plot`
dev.off()
system("~/.iterm2/imgcat ./bal.HvD.uf.asv.pdf")
```
# 3. Run corncob
```R
library(phyloseq)
library(corncob)
library(magrittr)

set.seed(12349)
setwd("~/mutans_usa/04-rpoc_processing")
load("./ps.RData")
glom <- tax_glom(ps.dat, taxrank=rank_names(ps.dat)[7])

ps.dat.sub <- subset_samples(glom, tooth_health == "D" | tooth_health == "H")
da_analysis <- differentialTest(formula = ~ tooth_health,
                               phi.formula = ~ tooth_health,
                               formula_null = ~ 1,
                               phi.formula_null = ~ tooth_health,
                               test = "Wald",
                               boot = FALSE,
                               data = ps.dat.sub,
                               fdr_cutoff = 0.05)
da_analysis$signficant_taxa

pdf("./diffab.uf.HvD.pdf", width = 20)
plot(da_analysis, level=c("V8"))
dev.off()
system("~/.iterm2/imgcat ./diffab.HvD.uf.species.pdf")

ps.dat.sub <- subset_samples(ps.dat, tooth_health == "D" | tooth_health == "H")
da_analysis <- differentialTest(formula = ~ tooth_health,
                               phi.formula = ~ tooth_health,
                               formula_null = ~ 1,
                               phi.formula_null = ~ tooth_health,
                               test = "Wald",
                               boot = FALSE,
                               data = ps.dat.sub,
                               fdr_cutoff = 0.05)
da_analysis$signficant_taxa

pdf("./diffab.HvD.uf.asv.pdf", width = 20)
plot(da_analysis, level=c("V8"))
dev.off()
system("~/.iterm2/imgcat ./diffab.HvD.uf.asv.pdf")
```