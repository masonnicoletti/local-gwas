## Phases

### Phase 0: Setup
- [x] Install Miniforge, create the conda environment from `envs/gwas.yml`
- [x] Verify `plink2`, `bcftools`, `nextflow` all run
- [x] Initialize git repo and project directories

### Phase 1: Look at the data
- [x] Download chr22 from 1000 Genomes Phase 3
- [x] Inspect the VCF (header, records, genotype encoding)
- [x] Convert to PLINK binary format; understand `.bed/.bim/.fam`

### Phase 2: Variant and sample QC
- [x] Variant filters: call rate, minor allele frequency, Hardy-Weinberg
- [x] Sample filters: missingness, heterozygosity, relatedness
- [x] Record how many variants/samples each filter removes, and why

### Phase 3: Population structure
- [x] LD pruning
- [x] PCA
- [x] Plot PC1 vs PC2 colored by population

### Phase 4: Simulate the phenotype
- [x] Write a Python script: choose causal SNPs, effect sizes, noise
- [x] Save the true causal SNPs separately as the answer key

### Phase 5: Association testing
- [x] Run `plink2 --glm` with and without PC covariates
- [x] Manhattan plot, QQ plot, genomic inflation factor (λ)
- [x] Check whether the planted signals are recovered

### Phase 6: Break it on purpose
- [x] Build a phenotype confounded with ancestry
- [x] Run association without PCs; observe λ inflation and false positives
- [x] Add PCs back; observe the correction

### Phase 7: Port to Nextflow
Convert the working manual steps into a pipeline, one process at a time, checking
each against the manual results.
- [x] 7a. Nextflow basics: processes, channels, `workflow` block (toy example first)
- [x] 7b. Port conversion + QC as processes
- [x] 7c. Port LD pruning + PCA
- [x] 7d. Port association + plotting
- [x] 7e. Parameterize in `nextflow.config` (input paths, thresholds, covariate on/off)
- [x] 7f. Verify the pipeline reproduces the manual results; try `-resume`

### Phase 8 (optional): Extensions
- LD clumping and gene annotation of top hits
- Mixed-model association (REGENIE)
- Heritability (LDSC), polygenic scores
- Real data: public summary statistics (GWAS Catalog, Pan-UK Biobank)