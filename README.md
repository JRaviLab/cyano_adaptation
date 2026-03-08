# Genotype-phenotype modeling of light ecotypes in _Prochlorococcus_ reveals genomic signatures of ecotypic divergence
Evan Brenner, Charmie Vang, Connah Johnson, Janani Ravi. _bioRxiv_ 2025. doi: [10.1101/2025.10.13.678797](https://doi.org/10.1101/2025.10.13.678797)

## Abstract
Prochlorococcus is a cyanobacterial genus that exhibits photosynthetic capacity and remarkable genetic diversity. We analyze how Prochlorococcus genomics relate to high vs. low light environment adaptations, applying traditional comparative genomics and machine learning (ML) approaches to connect genotypes to phenotypes. We downloaded nearly 1,000 Prochlorococcus genomes from NCBI with information on their light adaptation ecotype (high-light/low-light) and depth of isolation using metadata through JGI. Average nucleotide identity analysis and traditional pangenome generation tools struggle to capture the cyanobacterial core genome, but despite its scant conservation, we clearly observe a sharp separation of the taxon by its light utilization preferences — that is, its light ecotypes. A range of classical ML models trained to predict ecotype achieve exceptional binary classification accuracy even when predicting on partial genomes (Matthews Correlation Coefficient = 0.81 – 0.98), while regression models trained to predict the depth of isolation performed poorly, with relatively high root mean square error values (40.8 – 45.3m). For ecotype prediction, top features for the best-performing models included photosynthesis-associated genes and pathways, as well as some novel markers of unknown function. Our research findings recapitulate the extreme genetic versatility in Prochlorococcus and find that variable genetic markers allow excellent classification accuracy, and therefore, ecotype prediction, even for incomplete metagenomic assemblies, emphasizing the specialization and separation among these cyanobacterial ecotypes.

## **Machine learning to predict cyanobacterial ecotype (light) and depth of isolation**

### Summary

This project uses public data from the cyanobacterial genus Prochlorococcus to
build classical machine learning models that use Prochlorococcus gene content to
predict the isolate-level light adaptation ecotype (high-light, HL; low-light,
LL) or the depth of isolation in meters. The scripts in this directory process
data from NCBI's GenBank and metadata from NCBI and the DOE Joint Genome
Institute. The processed data are used for machine learning, statistical
summary, and plot generation in R.

### Scripts

#### 01-prep_genomes.R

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

#### 02-run_panta.sbatch

Runs pangenome generation on a SLURM-based HPC cluster using the GFFs of select
genomes identified in script 1. This generation uses a PanTA environment built
using Conda/Mamba per the instructions in the PanTA GitHub
repository (<https://github.com/amromics/panta>).

PanTA is run using default parameters except that paralogs are not split (-s).

#### 03-filter_rare_genes.R

An R script that takes metadata, subsetted train and test accession IDs, and the
PanTA pangenome to produce an ML-ready gene count matrix, and in the training
set, identify rare genes. This is done by binarizing the count matrix to
presence (1) vs. absence (0), splitting ecotypes (HL vs. LL), and, per ecotype,
calculating the frequency of gene occurrence per ecotype. If a gene cluster is
found in fewer than 5% of both HL and LL genomes, this is marked as a rare gene.
These rare genes are then removed from the counts matrix, yielding a "reduced"
matrix of much smaller dimensionality, as \<\~10% of genes remain in the
pangenome after this removal.

#### 04-run_light_models.R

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

#### 05-run_depth_models.R

Similar to the ecotype model in 4, this script provides a function to run the
same model types (RF vs. LR; full, reduced, PCA) except using depth of isolation
metadata and training regression models to predict the depth rather than a
binary ecotype.

***

## License

`Cyano_adaptation` is made freely available under the terms of Simplified BSD license.
Copyright 2026 Battelle Memorial Institute and CU Anschutz (JRaviLab)
Redistribution and use in source and binary forms, with or without modification, are permitted provided that the following conditions are met:
1. Redistributions of source code must retain the above copyright notice, this list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice, this list of conditions and the following disclaimer in the documentation and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

This material was prepared as an account of work sponsored by an agency of the United States Government.  Neither the United States Government nor the United States Department of Energy, nor Battelle, nor any of their employees, nor any jurisdiction or organization that has cooperated in the development of these materials, makes any warranty, express or implied, or assumes any legal liability or responsibility for the accuracy, completeness, or usefulness or any information, apparatus, product, software, or process disclosed, or represents that its use would not infringe privately owned rights.
Reference herein to any specific commercial product, process, or service by trade name, trademark, manufacturer, or otherwise does not necessarily constitute or imply its endorsement, recommendation, or favoring by the United States Government or any agency thereof, or Battelle Memorial Institute. The views and opinions of authors expressed herein do not necessarily state or reflect those of the United States Government or any agency thereof.

<div align="center">

PACIFIC NORTHWEST NATIONAL LABORATORY  
operated by  
BATTELLE  
for the  
UNITED STATES DEPARTMENT OF ENERGY  
under Contract DE-AC05-76RL01830  

</div>


## Funding

This project was partially supported by the University of Colorado Anschutz (CUA), the Northwest Biopreparedness Research Virtual Environment project (NW-BRaVE), and CUA under subcontract to PNNL as part of NW-BRaVE. This project also used resources on the project award (Enhancing biopreparedness through a model system to understand the molecular mechanisms that lead to pathogenesis and disease transmission) from the Environmental Molecular Sciences Laboratory, a DOE Office of Science User Facility sponsored by the Biological and Environmental Research program under Contract No. DE-AC05-76RL01830, and the University of Colorado Boulder's high-performance computing resource, Alpine. Alpine is jointly funded by the University of Colorado Boulder, the University of Colorado Anschutz, Colorado State University, and the National Science Foundation (award 2201538). Support from CUA came from start-up funds from the University of Colorado Anschutz, awarded to JR. Support for NW-BRaVE came from the Department of Energy, Office of Science, Biological and Environmental Research program FWP 81832. Pacific Northwest National Laboratory is a multi-program national laboratory operated by Battelle for the DOE under Contract DE-AC05-76RL01830.
