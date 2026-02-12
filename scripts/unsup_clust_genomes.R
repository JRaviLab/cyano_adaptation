# Not sure what number script yet, still finalizing and will update later

# Purpose: Does unsupervised clustering of the genomes show separation of light ecotypes?
# Based on github issue: https://github.com/JRaviLab/cyano_adaptation/issues/2 

# Use the PanTA pangenome files from 
# https://ondemand-rmacc.rc.colorado.edu/pun/sys/dashboard/files/fs//pl/active/jravilab/BRaVE/manuscript/data/PanTA_All_NoAlignments

library(data.table)
library(pheatmap)
library(vegan) # For calculating jacard
library(ape)
library(ggplot2)
library(uwot)
library(dbscan)

pa_matrix <- fread("/pl/active/jravilab/BRaVE/manuscript/data/PanTA_All_NoAlignments/gene_presence_absence.Rtab")

# Extract gene names
gene_ids <- pa_matrix[[1]]

# Extract numeric matrix (genes × genomes)
mat_gene_genome <- as.matrix(pa_matrix[, -1, with=FALSE])
rownames(mat_gene_genome) <- gene_ids

# Transpose → genomes × genes
mat_genome_gene <- t(mat_gene_genome)

# Convert to binary presence/absence
mat_bin <- (mat_genome_gene > 0) * 1
dim(mat_bin)   # genomes × genes

min_present <- 3                 # present in at least 3 genomes
max_frac    <- 0.98              # present in ≤ 98% of genomes
gene_counts <- colSums(mat_bin)
keep_genes <- which(
  gene_counts >= min_present &
  gene_counts <= nrow(mat_bin) * max_frac
)
mat_filt <- mat_bin[, keep_genes]
dim(mat_filt)

# Compute Jaccard distance 
dist_jaccard <- vegdist(mat_filt, method = "jaccard", binary = TRUE)

# Ordination for visualization
pcoa_res <- pcoa(dist_jaccard)
pcoa_df <- data.frame(
  Genome = rownames(mat_filt),
  PC1 = pcoa_res$vectors[,1],
  PC2 = pcoa_res$vectors[,2]
)

ggplot(pcoa_df, aes(PC1, PC2)) +
  geom_point(size=2) +
  theme_classic() +
  ggtitle("PCoA of PanTA gene-content (Jaccard)")

set.seed(1)
umap_res <- umap(mat_filt, n_neighbors = 15, min_dist = 0.1)
umap_df <- data.frame(
  Genome = rownames(mat_filt),
  UMAP1 = umap_res[,1],
  UMAP2 = umap_res[,2]
)
ggplot(umap_df, aes(UMAP1, UMAP2)) +
  geom_point(size=2) +
  theme_classic() +
  ggtitle("UMAP of PanTA gene-content")

hc <- hclust(dist_jaccard, method = "ward.D2")
plot(hc, labels = FALSE)
k <- 6    # choose by dendrogram or silhouette
clusters_hc <- cutree(hc, k = k)
table(clusters_hc)

hdb <- hdbscan(umap_res, minPts = 8)
clusters_hdb <- hdb$cluster   # 0 = noise
table(clusters_hdb)
# Add to UMAP plot
umap_df$cluster <- factor(clusters_hdb)
ggplot(umap_df, aes(UMAP1, UMAP2, color = cluster)) +
  geom_point(size=2) +
  theme_classic() +
  ggtitle("UMAP + HDBSCAN clusters")

# Take top 200 most variable genes
gene_var <- apply(mat_filt, 2, var)
top_genes <- names(sort(gene_var, decreasing=TRUE))[1:200]
annotation_row <- data.frame(Cluster = factor(clusters_hc))
rownames(annotation_row) <- rownames(mat_filt)
pheatmap(
  mat_filt[, top_genes],
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  show_colnames = FALSE,
  annotation_row = annotation_row
)

cluster_labels <- clusters_hc
genes <- colnames(mat_filt)
enrich <- lapply(unique(cluster_labels), function(cl){
  sapply(genes, function(g){
    a <- sum(mat_filt[cluster_labels == cl, g] == 1)
    b <- sum(mat_filt[cluster_labels == cl, g] == 0)
    c <- sum(mat_filt[cluster_labels != cl, g] == 1)
    d <- sum(mat_filt[cluster_labels != cl, g] == 0)
    fisher.test(matrix(c(a,b,c,d), nrow=2))$p.value
  })
})

# Adjust p-values
enrich_adj <- lapply(enrich, p.adjust, method="BH")
