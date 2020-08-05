
Once the migration parameter was optimized for each demographic model, we simulated genotypes for a larger genome (200Mb) for all downstream analyses (e.g. GWAS and polygenic risk calculations) using _msprime_ and carried out principal components using common and rare variants. The steps are as follows:

1. Simulate genotypes for a larger genome (200Mb) under each demographic model.

2. Convert to PLINK format and split into training, testing, and sibling sets.

3. Carry out PCA on genotypes for common and rare variants in the training set.

The scripts for these analyses can be found in /simulating_genotypes/grid and /simulating_genotypes/ukb directories. An example pipeline is shown below for the `recent' structure demographic model. 

`bash popstructure/simulating_genotypes/grid/t100/generate_genos_gridt100_wrapper.sh`

