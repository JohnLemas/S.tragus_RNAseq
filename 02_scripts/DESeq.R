#######################################

#__Date:__ 12-21-2026
#__Author:__ John M. Lemas
#__Script:__ DESeq2.R

######################################

# List of packages required
packages <- c("DESeq2", "tidyverse")

# if not installed, install and load it
for (package in packages) {
  if (!(package %in% rownames(installed.packages()))) {
    BiocManager::install(package)
  }
  library(package, character.only = TRUE)
}

#################################################

message("Setting working directory")
setwd("/Users/jmlemas/Library/CloudStorage/OneDrive-MichiganStateUniversity/S.tragus_RNAseq/")
message("creating output directories")
out <- "03_outputs/04_DESeq2/"
dir.create(out)

shoot_out <- paste0(out, "Shoot")
dir.create(shoot_out)

root_out <- paste0(out, "Root")
dir.create(root_out)

# Read in the counts data:
message("reading counts data file")
countsData <- read.table(file = "03_outputs/03_featurecounts/SalTr.counts_multi_fraction.txt", header = FALSE, row.names = 1, skip = 2) # 

# Read in the metadata:
message("reading metadata file")
metadata <- read.table(file = "01_inputs/SalTr_metadata.txt", header = FALSE)

message("reformatting headers for analysis")
# Insert header for metadata:
colnames(metadata) <- c("fasta1", "fasta2", "names1", "names2", "type", "trt", "time", "rep")

# insert header for counts data:
colnames(countsData) <- c("chr", "start", "stop", "strand", "length", as.vector(metadata$names1))

# Subset counts data for analysis:
message("subset counts data table")
countColNum <- dim(countsData)[2]

head(countsData[,6:countColNum])
dim(countsData[,6:countColNum])

# We only want the sample names and the counts for each gene. Save just the subset as an object called cts:
message("creating cts object")
cts <- as.matrix(countsData[,6:countColNum])

# Used -M --fraction in featurecounts to deal with multimapping,
# so we need to round the counts data to whole numbers
cts <- round(cts)

# Create row headers with selected labels:
rownames(metadata)<- metadata$names1

# Subset selected factors into a new object:
message("creating coldata")
coldata <- metadata[,c("type","trt", "time", "rep")]
coldata$type <- factor(coldata$type, levels = c("Shoot","Root"))
coldata$trt <- factor(coldata$trt, levels = c("Contl","NaCl","Cold"))
coldata$time <- as.factor(coldata$time)
coldata$rep <- as.factor(coldata$rep)

#Check that the names match  --> Should be TRUE
all(rownames(coldata) == colnames(cts))

# Combine trt and time into a single factor
coldata$condition <- factor(paste(coldata$trt, coldata$time, sep = "_"))

# Set the 0 hat control as the reference level
coldata$condition <- relevel(coldata$condition, ref = "Contl_0")

# Subset metadata and counts by tissue
message("subset tissue types for separate analysis")
shoot_idx <- coldata$type == "Shoot"
root_idx  <- coldata$type == "Root"

message("running DESeq2 design ~ condition for each tissue type")
dds_shoot <- DESeqDataSetFromMatrix(countData = cts[, shoot_idx],
                                    colData   = coldata[shoot_idx, ],
                                    design    = ~ condition)

dds_root  <- DESeqDataSetFromMatrix(countData = cts[, root_idx],
                                    colData   = coldata[root_idx, ],
                                    design    = ~ condition)

message("filtering genes for those with greater than 10 counts in at least three replicates")
dds_shoot <- DESeq(dds_shoot)
keep <- rowSums(counts(dds_shoot) >= 10) >= 3
dds_shoot <- dds_shoot[keep,]

dds_root  <- DESeq(dds_root)
keep <- rowSums(counts(dds_root) >= 10) >= 3
dds_root <- dds_root[keep,]

head(cts)
head(coldata)

cts <- as.data.frame(cts)
coldata <- as.data.frame(coldata)

message("writing out cts and coldata")
write_delim(cts, file = file.path(out, "cts.txt"), delim = "\t")
write_delim(coldata, file = file.path(out, "coldata.txt"), delim = "\t")
message("writing out DESeq dds objects")
saveRDS(dds_shoot, file = file.path(shoot_out, "dds_shoot.rds"))
saveRDS(dds_root,  file = file.path(root_out,  "dds_root.rds"))

############## Results files #####################

# --- Salt treated shoot tissues 24 HAT --- #
message("running results for salt treated shoot tissues 24 HAT")
res_sh_salt24 <- results(dds_shoot,
                       contrast=c("condition", "NaCl_24", "Contl_0"))

summary(res_sh_salt24)
saveRDS(res_sh_salt24, file = file.path(shoot_out, "res_salt24.rds"))

# --- Salt treated root tissues 24 HAT --- #
message("running results for salt treated root tissues 24 HAT")
res_rt_salt24 <- results(dds_root,
                         contrast=c("condition", "NaCl_24", "Contl_0"))

summary(res_rt_salt24)
saveRDS(res_rt_salt24, file = file.path(root_out, "res_salt24.rds"))

# --- Cold treated shoot tissues 24 HAT --- #
message("running results for cold treated shoot tissues 24 HAT")
res_sh_cold24 <- results(dds_shoot,
                         contrast=c("condition", "Cold_24", "Contl_0"))

summary(res_sh_cold24)
saveRDS(res_sh_cold24, file.path(shoot_out, "res_cold24.rds"))

# --- Cold treated root tissues 24 HAT --- #
message("running results for cold treated root tissues 24 HAT")
res_rt_cold24 <- results(dds_root,
                           contrast = c("condition","Cold_24","Contl_0"))

summary(res_rt_cold24)
saveRDS(res_rt_cold24, file.path(root_out, "res_cold24.rds"))

# --- Shoot cold 24 versus salt 24 --- #
message("running results for cold versus salt treatment in shoot tissues 24 HAT")
res_sh_salt24_vs_cold24 <- results(dds_shoot,
                                   contrast = c("condition", "NaCl_24", "Cold_24"))

summary(res_sh_salt24_vs_cold24)
saveRDS(res_sh_salt24_vs_cold24, file.path(shoot_out, "res_cold24_vs_salt24.rds"))

# --- Root cold 24 versus salt 24 --- #
message("running results for cold versus salt treatment in root tissues 24 HAT")
res_rt_salt24_vs_cold24 <- results(dds_root,
                                   contrast = c("condition", "NaCl_24", "Cold_24"))

summary(res_rt_salt24_vs_cold24)
saveRDS(res_rt_salt24_vs_cold24, file.path(root_out, "res_cold24_vs_salt24.rds"))
