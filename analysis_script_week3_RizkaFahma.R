#1. Cek apakah BiocManager sudah ada, jika belum instal dari CRAN
if (!require("BiocManager", quietly = TRUE))
install.packages("BiocManager")
#2. Instal versi dasar Bioconductor
BiocManager::install(version = "3.18") # Sesuaikan versi dengan R Anda
> BiocManager::install(version = "3.22")
BiocManager::install(version = "3.22")
BiocManager::install("GEOquery")
BiocManager::install(“limma”)
if (!require("BiocManager", quietly = TRUE)) {
install.packages("BiocManager")
}
#GEOquery: mengambil data dari database GEO
#limma: analisis statistik ekspresi gen
BiocManager::install(c("GEOquery", "limma"), ask = FALSE, update =
FALSE)
#illuminaHumanv4.db: database anotasi khusus untuk chip Illumina
(GSE48108)
force = TRUE` to re-install: 'GEOquery' 'limma'
`force = TRUE` to re-install: 'GEOquery' 'limma'
install.packages(c("pheatmap", "ggplot2", "dplyr"))
#umap: grafik (plot UMAP)
if (!requireNamespace("umap", quietly = TRUE)) {
install.packages("umap")
}
if (!require("BiocManager", quietly = TRUE)) {
install.packages("BiocManager")
}
BiocManager::install(c("GEOquery", "limma"), ask = FALSE, update =
FALSE)
if (!require("BiocManager", quietly = TRUE))
install.packages("BiocManager")
if (!require("BiocManager", quietly = TRUE))
install.packages("BiocManager")
BiocManager::install(version = "3.18")
BiocManager::install(version = "3.22")
BiocManager::install(c("GEOquery", "limma"), ask = FALSE, update =
FALSE)
#illuminaHumanv4.db: database anotasi khusus untuk chip Illumina
(GSE48108)
BiocManager::install(c("GEOquery", "limma"), ask = FALSE, update =
FALSE)
BiocManager::install("illuminaHumanv4.db", ask = FALSE, update =
FALSE)
install.packages(c("pheatmap", "ggplot2", "dplyr"))
if (!requireNamespace("umap", quietly = TRUE)) {
install.packages("umap")
}
library(GEOquery)
library(limma)
library(pheatmap)
library(ggplot2)
library(dplyr)
library(illuminaHumanv4.db)
library(AnnotationDbi)
library(umap)
gset <- getGEO("GSE48018", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]
View(gset)
ex <- exprs(gset)
View(ex)
qx <- as.numeric(quantile(ex, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm =
TRUE))
LogTransform <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
group_info <- pData(gset)[["treatment:ch1"]]
groups <- make.names(group_info)
gset$group <- factor(groups)
nama_grup <- levels(gset$group)
print(nama_grup)
design <- model.matrix(~0 + gset$group)
colnames(design) <- levels(gset$group)
View(design)
grup_vaksin <- "trivalent.influenza.vaccination"
grup_baseline <- "baseline"
contrast_formula <- paste(grup_vaksin, "-", grup_baseline)
print(paste("Kontras yang dianalisis:", contrast_formula))
fit <- lmFit(ex, design)
View(fit)
contrast_matrix <- makeContrasts(contrasts = contrast_formula, levels
= design)
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)
topTableResults <- topTable(
fit2,
adjust = "fdr",
sort.by = "B",
number = Inf,
p.value = 0.05
)
head(topTableResults)
View(topTableResults)
probe_ids <- rownames(topTableResults)
gene_annotation <- AnnotationDbi::select(
illuminaHumanv4.db,
keys = probe_ids,
columns = c("SYMBOL", "GENENAME"),
keytype = "PROBEID"
gene_annotation <- AnnotationDbi::select(
illuminaHumanv4.db,
keys = probe_ids,
columns = c("SYMBOL", "GENENAME"),
keytype = "PROBEID"
gene_annotation <- AnnotationDbi::select(
illuminaHumanv4.db,
keys = probe_ids,
columns = c("SYMBOL", "GENENAME"),
keytype = "PROBEID"
)
topTableResults$PROBEID <- rownames(topTableResults)
View(topTableResults)
topTableResults <- merge(
topTableResults,
gene_annotation,
by = "PROBEID",
all.x = TRUE
)
View(topTableResults)
head(topTableResults[, c("PROBEID", "SYMBOL", "GENENAME")])
boxplot(
ex,
col = group_colors,
las = 2,
outline = FALSE,
main = "Boxplot Distribusi Nilai Ekspresi per Sampel",
ylab = "Expression Value (log2)"
)
group_colors <- as.numeric(gset$group)
boxplot(
ex,
col = group_colors,
las = 2,
outline = FALSE,
main = "Boxplot Distribusi Nilai Ekspresi per Sampel",
ylab = "Expression Value (log2)"
)
legend(
"topright",
legend = levels(gset$group),
fill = unique(group_colors),
cex = 0.8
)
expr_long <- data.frame(
Expression = as.vector(ex),
Group = rep(gset$group, each = nrow(ex))
)
ggplot(expr_long, aes(x = Expression, color = Group)) +
geom_density(linewidth = 1) +
theme_minimal() +
labs(
title = "Distribusi Nilai Ekspresi Gen (Vaksin Flu)",
x = "Expression Value (log2)",
y = "Density"
)
umap_result <- umap(umap_input)
umap_input <- t(ex)
#Jalankan UMAP
umap_result <- umap(umap_input)
#Simpan hasil ke data frame
umap_df <- data.frame(
UMAP1 = umap_result$layout[, 1],
UMAP2 = umap_result$layout[, 2],
Group = gset$group
)
#Plot UMAP
ggplot(umap_df, aes(x = UMAP1, y = UMAP2, color = Group)) +
geom_point(size = 3, alpha = 0.8) +
theme_minimal() +
labs(
title = "UMAP Plot: Baseline vs Vaccinated",
x = "UMAP 1",
y = "UMAP 2"
)
volcano_data <- data.frame(
logFC = topTableResults$logFC,
adj.P.Val = topTableResults$adj.P.Val,
Gene = topTableResults$SYMBOL
)
volcano_data$status <- "NO"
volcano_data$status[volcano_data$logFC > 0.1 & volcano_data$adj.P.Val
< 0.05] <- "UP"
volcano_data$status[volcano_data$logFC < -0.1 & volcano_data$adj.P.Val
< 0.05] <- "DOWN"
ggplot(volcano_data, aes(x = logFC, y = -log10(adj.P.Val), color =
status)) +
geom_point(alpha = 0.6) +
scale_color_manual(values = c("DOWN" = "blue", "NO" = "grey", "UP" =
"red")) +
geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed") +
geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
theme_minimal() +
ggtitle("Volcano Plot DEG Vaksin Flu")
topTableResults <- topTableResults[
order(topTableResults$adj.P.Val),
]
top50 <- head(topTableResults, 50)
mat_heatmap <- ex[top50$PROBEID, ]
#Gunakan Gene Symbol (fallback ke Probe ID)
gene_label <- ifelse(
is.na(top50$SYMBOL) | top50$SYMBOL == "",
top50$PROBEID, # jika SYMBOL kosong → probe ID
top50$SYMBOL # jika ada → gene symbol
)
rownames(mat_heatmap) <- gene_label
mat_heatmap <- mat_heatmap[
rowSums(is.na(mat_heatmap)) == 0,
]
#Hapus gen dengan varians nol
gene_variance <- apply(mat_heatmap, 1, var)
mat_heatmap <- mat_heatmap[gene_variance > 0, ]
#Anotasi kolom (kelompok sampel)
annotation_col <- data.frame(
Group = gset$group
)
rownames(annotation_col) <- colnames(mat_heatmap)
pheatmap(
mat_heatmap,
scale = "row", # Z-score per gen
annotation_col = annotation_col,
show_colnames = FALSE, # nama sampel dimatikan
show_rownames = TRUE,
fontsize_row = 7,
clustering_distance_rows = "euclidean",
clustering_distance_cols = "euclidean",
clustering_method = "complete",
main = "Top 50 Differentially Expressed Genes"
)
# write.csv(): menyimpan hasil analisis ke file CSV
write.csv(topTableResults, "Hasil_GSE48018_DEG.csv")
message("Analisis selesai. File hasil telah disimpan.")
data <- read.csv("GSE48018_DEG_Result.csv")
> data <- read.csv("GSE48018_DEG_Result")
data <- read.csv("GSE48018_DEG_Result")
data <- read.csv("C:/Users/Name/Downloads/GSE48018_DEG_Result")
data <- read.csv(Downloads/GSE48018_DEG_Result")
data <- read.csv("Downloads/GSE48018_DEG_Result")
data <- read.csv("Hasil_GSE48018_DEG")
data <- read.csv("Hasil_GSE48018_DEG.csv")
data <- read.csv("Hasil_GSE48018_DEG.csv")
head(data)
deg <- data[data$padj < 0.05 & abs(data$log2FoldChange) > 1, ]
gene_list <- deg$GeneID
head(data)
gene_list <- deg$GENENAME
gene_list <- deg$gene_id
gene_list <- deg$symbol
gene_list <- genename
gene_list <- symbol
Hasil_GSE48018_DEG <- read.csv("~/Hasil_GSE48018_DEG.csv")
View(Hasil_GSE48018_DEG)
head(data)
colnames(data)
genes <- data$GeneID[data$padj < 0.05]
library(clusterProfiler)
install.packages("BiocManager")
BiocManager::install("clusterProfiler")
library(clusterProfiler)
library(org.Osativa.eg.db)
library(clusterProfiler)
library(enrichplot)
genes <- data$GeneID[data$padj < 0.05]
library(org.Hs.eg.db)
ego <- enrichGO(
gene = genes,
OrgDb = org.Hs.eg.db,
ont = "BP"
)
genes <- data$GENENAME[data$padj < 0.05]
library(org.Hs.eg.db)
ego <- enrichGO(
gene = genes,
OrgDb = org.Hs.eg.db,
ont = "BP"
)
genes <- data$PROBEID[data$padj < 0.05]
library(org.Hs.eg.db)
ego <- enrichGO(
gene = genes,
OrgDb = org.Hs.eg.db,
ont = "BP"
)
head(genes)
head(data)
colnames(data)
genes <- data$SYMBOL[data$adj.P.Val < 0.05]
head(genes)
length(genes)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
gene.df <- bitr(
genes,
fromType = "SYMBOL",
toType = "ENTREZID",
OrgDb = org.Hs.eg.db
)
gene_entrez <- gene.df$ENTREZID
head(gene_entrez)
ego <- enrichGO(
gene = gene_entrez,
OrgDb = org.Hs.eg.db,
keyType = "ENTREZID",
ont = "BP"
)
View(ego)
dotplot(ego)
ekegg <- enrichKEGG(
gene = gene_entrez,
organism = "hsa"
)
dotplot(ekegg)
history()
savehistory("analysis_script.R")
