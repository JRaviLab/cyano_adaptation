# **Machine learning to predict cyanobacterial ecotype (light) and depth of isolation**

## Summary

This project uses public data from the cyanobacterial genus Prochlorococcus to
build classical machine learning models that use Prochlorococcus gene content to
predict the isolate-level light adaptation ecotype (high-light, HL; low-light,
LL) or the depth of isolation in meters. The scripts in this directory process
data from NCBI's GenBank and metadata from NCBI and the DOE Joint Genome
Institute. The processed data are used for machine learning, statistical
summary, and plot generation in R.

# **Scripts**

## 01-prep_genomes.R

Uses metadata from NCBI and [JGI
ProPortal](https://img.jgi.doe.gov/cgi-bin/proportal/main.cgi) plus BUSCO genome
completeness results to identify a set of isolates with whole genome sequencing
data with appropriate quality to construct ML models [data last accessed: Sep
2025]. In this project, we train on higher quality genomes (\>75% BUSCO
complete) and test on lower quality, incomplete/partial genomes (\>25% BUSCO,
\<=75%) to assess whether predictors are generalizable, and can robustly predict
on sub-par genomes.

This script produces subsets of training and testing genomes and writes the GFF
paths for genomes to be used in pangenome construction by PanTA in the next
step.

## 02-run_panta.sbatch

Runs pangenome generation on a SLURM-based HPC cluster using the GFFs of select
genomes identified in script 1. This generation uses a PanTA environment built
using Conda/Mamba per the instructions in the PanTA GitHub
repository (<https://github.com/amromics/panta>).

PanTA is run using default parameters except that paralogs are not split (-s).

## 03-filter_rare_genes.R

An R script that takes metadata, subsetted train and test accession IDs, and the
PanTA pangenome to produce an ML-ready gene count matrix, and in the training
set, identify rare genes. This is done by binarizing the count matrix to
presence (1) vs. absence (0), splitting ecotypes (HL vs. LL), and, per ecotype,
calculating the frequency of gene occurrence per ecotype. If a gene cluster is
found in fewer than 5% of both HL and LL genomes, this is marked as a rare gene.
These rare genes are then removed from the counts matrix, yielding a "reduced"
matrix of much smaller dimensionality, as \<\~10% of genes remain in the
pangenome after this removal.

## 04-run_light_models.R

An R script that explores unsupervised clustering patterns of the dataset using
UMAP, the `tidyverse`/`tidymodels` framework, and supervised machine learning
using both random forest (`ranger`) and logistic regression (`glmnet`) to
perform binary classification of isolate ecotype (HL vs. LL) using the pangenome
as the feature space.

Models are called using a function that sets the model type (RF vs. LR), feature
space (full, reduced, PCA), and iterates through random seeds to run each model
10 times and aggregates the performance to capture run-to-run variation. PCA is
implemented through the tidymodels recipe `step_pca()` function.

The R package `vip` is used to assess feature importance scores for each model
run. Top features, UMAP plots, and Matthews correlation coefficient (MCC)
scoring of the confusion matrix, and random seeds are saved for each run. At the
end of the 10 model iterations, aggregation finds the mean MCC and standard
deviation, the top features identified across all model runs, and, for logistic
regression models, the directionality of the importance score per top feature.

The script also generates MCC performance plots across model types, and a
pairwise heatmap of average nucleotide identity (ANI) extracted from all pairs
using `FastANI`.

## 05-run_depth_models.R

Similar to the ecotype model in 4, this script provides a function to run the
same model types (RF vs. LR; full, reduced, PCA) except using depth of isolation
metadata and training regression models to predict the depth rather than a
binary ecotype.
