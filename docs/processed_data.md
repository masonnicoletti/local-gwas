# Processed data (`data/processed/`)

Intermediate files from the manual analysis of the example dataset. Every file is derived from the raw chr22 VCF in `data/raw/`, which is never modified. This folder is not tracked by git; all files can be regenerated with the commands below and the seeded simulation scripts in `scripts/`.

**Input:** `ALL.chr22.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz` (1000 Genomes Phase 3, GRCh37)
**Generated:** 2026-11-20 to 2026-11-23
**Tools:** PLINK v2.0.0-b.1.4, Python 3.12, bcftools 1.25

The Nextflow pipeline writes the same genotype filesets, kinship lists, and pruning lists to `results/pipeline/`. They are byte-identical to the files here (see `scripts/validate_pipeline.sh`).

## Stage summary

| Stage | Fileset | Samples | Variants |
|---|---|---|---|
| 1. PLINK 2 conversion | `chr22_snps` | 2,504 | 1,055,454 |
| 2. PLINK 1 conversion | `chr22_snps_bed` | 2,504 | 1,055,454 |
| 3. Variant QC | `chr22_varqc` | 2,504 | 170,949 |
| 4. Kinship filtering | `chr22_unrelated` (ID lists) | 2,422 kept, 82 removed | n/a |
| 5. Sample QC | `chr22_sampleqc` | 2,422 | 170,949 |
| 6. LD pruning | `chr22_pruned` (variant lists) | n/a | 14,744 kept |

## 1. PLINK 2 conversion (`chr22_snps`)

Created with:
```bash
plink2 --vcf $VCF --snps-only just-acgt --min-alleles 2 --max-alleles 2 \
  --set-all-var-ids '@:#:$r:$a' --make-pgen --out data/processed/chr22_snps
```
Of 1,103,547 variants in the VCF, 48,093 were excluded (multiallelic sites, indels, structural variants, and non-ACGT alleles). Variant IDs follow the format `chr:pos:ref:alt`.

| Title | File name | Description | Size |
|---|---|---|---|
| Genotypes | `chr22_snps.pgen` | PLINK 2 binary genotype matrix (samples × variants) | 76 MB |
| Variant info | `chr22_snps.pvar` | Text table of variants: chromosome, position, ID, REF, ALT, INFO | 156 MB |
| Sample info | `chr22_snps.psam` | Text table of 2,504 sample IDs | 27 KB |
| Conversion log | `chr22_snps.log` | PLINK's record of the run | 1.3 KB |

## 2. PLINK 1 conversion (`chr22_snps_bed`)

Created with:
```bash
plink2 --pfile data/processed/chr22_snps --make-bed --out data/processed/chr22_snps_bed
```
Same data as above in the older `.bed/.bim/.fam` format, kept for comparison and for tools that require it. The `.bed` file is about 8 times larger than the `.pgen` because PLINK 1 stores every genotype at a fixed 2 bits, while PLINK 2 stores rare variants sparsely.

| Title | File name | Description | Size |
|---|---|---|---|
| Genotypes | `chr22_snps_bed.bed` | PLINK 1 binary genotypes, fixed 2 bits per genotype (SNP-major) | 631 MB |
| Variant info | `chr22_snps_bed.bim` | Text table of variants: chromosome, ID, genetic distance, position, allele 1, allele 2 | 35 MB |
| Sample info | `chr22_snps_bed.fam` | Text table of samples: family ID, individual ID, parental IDs, sex, phenotype | 47 KB |
| Conversion log | `chr22_snps_bed.log` | PLINK's record of the format conversion | 822 B |

## 3. Variant QC (`chr22_varqc`)

Created with:
```bash
plink2 --pfile data/processed/chr22_snps --geno 0.02 --maf 0.01 \
  --make-pgen --out data/processed/chr22_varqc
```

| Step | Filter | Removed | Remaining |
|---|---|---|---|
| Start | biallelic SNPs (`chr22_snps`) | n/a | 1,055,454 |
| Missingness | `--geno 0.02` | 0 | 1,055,454 |
| Minor allele frequency | `--maf 0.01` | 884,505 | 170,949 |

| Title | File name | Description | Size |
|---|---|---|---|
| Genotypes | `chr22_varqc.pgen` | PLINK 2 genotypes after variant QC | 58 MB |
| Variant info | `chr22_varqc.pvar` | Variant table for the retained variants | 28 MB |
| Sample info | `chr22_varqc.psam` | Same 2,504 samples as before | 27 KB |
| QC log | `chr22_varqc.log` | PLINK's record of the filter run | 1.1 KB |
| European sample list | `eur_ids.txt` | IDs of the European (EUR) samples from the panel file, used for the HWE comparison | 4.0 KB |

**QC decisions**
- **Missingness:** `--geno 0.02` removed nothing. The data are imputed and complete, so this filter is a safeguard here.
- **MAF ≥ 1%:** rare variants have almost no power and unstable estimates, and a variant with one carrier is driven by one person. 83.8% of variants were rare.
- **HWE not applied to the pooled sample.** 24.5% of retained variants fail at p < 1e-6 in the pooled data versus 0.9% in the European-only subset (samples in `eur_ids.txt`).

## 4. Kinship filtering (`chr22_unrelated`)

Created with:
```bash
plink2 --pfile data/processed/chr22_varqc \
  --king-cutoff 0.0884 \
  --out data/processed/chr22_unrelated
```

| Title | File name | Description | Size |
|---|---|---|---|
| Kept samples | `chr22_unrelated.king.cutoff.in.id` | Samples kept after removing relatives at kinship ≥ 0.0884 | 19 KB |
| Removed samples | `chr22_unrelated.king.cutoff.out.id` | Samples removed for relatedness | 661 B |
| Kinship log | `chr22_unrelated.log` | PLINK's record of the `--king-cutoff` run | 1.1 KB |

**Kinship filtering:** 112 related pairs at kinship ≥ 0.0884. Removing one member of each pair dropped 82 samples and kept 2,422.

## 5. Sample-QC dataset (`chr22_sampleqc`)

Created with:
```bash
plink2 --pfile data/processed/chr22_varqc \
  --keep data/processed/chr22_unrelated.king.cutoff.in.id \
  --make-pgen --out data/processed/chr22_sampleqc
```
This is the analysis-ready dataset used for pruning, PCA, and association testing.

| Title | File name | Description | Size |
|---|---|---|---|
| Genotypes | `chr22_sampleqc.pgen` | PLINK 2 genotypes after variant and sample QC | 56 MB |
| Variant info | `chr22_sampleqc.pvar` | Variant table (unchanged from `chr22_varqc`, 170,949 variants) | 28 MB |
| Sample info | `chr22_sampleqc.psam` | Sample table for the 2,422 retained samples | 27 KB |
| QC log | `chr22_sampleqc.log` | PLINK's record of the run | 1013 B |

## 6. LD pruning (`chr22_pruned`)

Created with:
```bash
plink2 --pfile data/processed/chr22_sampleqc \
  --indep-pairwise 1000 50 0.2 \
  --out data/processed/chr22_pruned
```

| Title | File name | Description | Size |
|---|---|---|---|
| Kept variants | `chr22_pruned.prune.in` | IDs of the 14,744 variants retained after LD pruning | 231 KB |
| Removed variants | `chr22_pruned.prune.out` | IDs of the 156,205 variants removed for high LD | 2.4 MB |
| Pruning log | `chr22_pruned.log` | PLINK's record of the pruning run | 908 B |

**Why prune:** nearby variants are correlated (linkage disequilibrium), so a block of correlated variants would cause LD structure to dominate PCA instead of ancestry. Pruning keeps one representative per correlated cluster.

**Result:** 14,744 variants kept (8.6%) from 170,949. Pruning writes variant lists only; it does not create a new genotype dataset. PCA applies the kept list with `--extract`.

## 7. Simulated phenotype

Created with `scripts/pick_causal.py` and `scripts/simulate_phenotype.py` (seed 2026). Ten causal variants were drawn at random from the 5,667 pruned variants with MAF ≥ 0.05, then combined into a trait in which they explain 30% of the variance.

| Title | File name | Description | Size |
|---|---|---|---|
| Causal variant IDs | `causal_ids.txt` | The 10 selected variant IDs | 160 B |
| Causal genotypes | `causal_genotypes.raw` | Additive genotypes (0/1/2) of the 10 causal variants | 93 KB |
| Export log | `causal_genotypes.log` | PLINK's record of the run | 854 B |
| Phenotype | `pheno.txt` | Simulated traits | 66 KB |
| Answer key | `causal_key.csv` | Saved causal variants | 829 B |

**Limitations:** The simulated trait is not a real phenotype. A real trait would spread its heritability over thousands of variants genome-wide, each with a tiny effect, and would need far more samples. All effects here are concentrated on one chromosome.

## 8. Confounded phenotype

Created with `scripts/simulate_confounded.py` and `scripts/make_pop_covar.py`. The trait has **no genetic effects**: 20% of its variance comes from a random environmental shift assigned to each of the 26 populations, and the rest is noise. Any significant association is therefore a false positive caused by population structure.

| Title | File name | Description | Size |
|---|---|---|---|
| Confounded phenotype | `pheno_confounded.txt` | Simulated trait with population-level environment, no genetic effects (`#IID`, `trait_conf`) | 66 KB |
| Confounder key | `confounder_key.csv` | The environmental shift assigned to each of the 26 populations, with its super-population | 743 B |
| Population covariates | `covar_pop.txt` | One 0/1 indicator column per population (25 columns; one dropped as the reference), used as a diagnostic covariate | 138 KB |

**Note:** the population covariates are only meaningful here because the confounder was simulated from population labels. In real data the confounder is unknown.

## 9. bcftools outputs (`bcftools/`)

Files written by the scripts in `bcftools-scripts/` 
- Subsets
- Stats reports
- Sample lists
