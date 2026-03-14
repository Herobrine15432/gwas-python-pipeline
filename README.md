
# GWAS Analysis Pipeline (PLINK + Python)

A modular **Genome-Wide Association Study (GWAS)** pipeline built with **Python and PLINK**, designed for automated workflows and reproducible genetic association analyses.

This repository contains the **GWAS analysis engine only** (no Telegram bot).  
The code performs a full GWAS pipeline starting from a **PLINK binary dataset** and generates quality-controlled results, statistical summaries, and visualization plots.

---

# Features

The pipeline performs the following steps automatically:

1. Input validation
2. Sample and variant quality control (QC)
3. LD pruning
4. Population structure analysis (PCA)
5. Genome-wide association testing
6. Multiple testing correction (FDR)
7. Generation of plots and result tables

Generated visual outputs include:

- **Manhattan plot**
- **QQ plot**
- **PCA scatter plot**

Example outputs:

## Manhattan Plot
Shows genome-wide association signals across chromosomes.

![Manhattan plot](docs/manhattan.png)

## QQ Plot
Compares expected vs observed p-values to detect inflation.

![QQ plot](docs/qq_plot.png)

## PCA Plot
Visualizes population structure among samples.

![PCA plot](docs/pca_plot.png)

---

# Requirements

Software:

- Python ≥ 3.11
- PLINK ≥ 1.9
- Conda / Miniconda / Anaconda

Python libraries installed through the environment:

- numpy
- pandas
- matplotlib

---

# Installation

Clone the repository:

git clone https://github.com/herobrine15432/gwas-python-pipeline.git
cd gwas-python-pipeline

Create the conda environment:

conda env create -f env/environment.yml

Activate the environment:

conda activate bot

Verify PLINK:

plink --version

---

# How to Use

Run the GWAS analysis:

python -m gwas_session_service SESSION_ID dataset.bed dataset.bim dataset.fam --workspace ./workspace --plink plink

Example:

python -m gwas_session_service example_run example_dataset/example.bed example_dataset/example.bim example_dataset/example.fam --workspace ./workspace --plink plink

The pipeline will automatically:

1. Validate the input dataset
2. Run GWAS quality control filters
3. Compute population structure (PCA)
4. Perform association testing
5. Generate plots and output tables

---

# Input Data

The pipeline requires a **PLINK binary dataset**:

dataset.bed 
dataset.bim
dataset.fam

## .bed

Binary genotype matrix.

## .bim

Variant table with 6 columns:

CHR SNP CM BP A1 A2

Example:

1 rs12345 0 123456 A G
1 rs67890 0 223344 C T

## .fam

Sample table with 6 columns:

FID IID PID MID SEX PHENOTYPE

Example:

FAM1 IND1 0 0 1 2
FAM1 IND2 0 0 2 1

---

# Phenotype Encoding

The phenotype must be in **column 6 of the `.fam` file**.

Binary phenotype:

1 = control
2 = case

Runs **logistic regression**.

Quantitative phenotype:

Continuous numeric values run **linear regression**.

Missing values:

0
-9
NA

---

# Quality Control Parameters

MAF ≥ 0.01
HWE ≥ 1e-6
--geno 0.01
--mind 0.01
--indep-pairwise 200 50 0.25
--rel-cutoff 0.125
heterozygosity filter mean ± 3 SD

---

# PCA

The pipeline computes:

10 principal components

Used as covariates to control **population stratification**.

---

# Association Testing

Binary phenotype:

plink --logistic hide-covar

Quantitative phenotype:

plink --linear hide-covar

Covariates:

PC1–PC10

Additional option:

--allow-no-sex

---

# Multiple Testing Correction

Benjamini-Hochberg FDR.

Significant variants:

FDR < 0.05

Manhattan plot genome-wide threshold:

p = 5×10⁻⁸

---

# Output Files

association_results.tsv – full association results
significant_variants.tsv – FDR filtered variants
analysis_summary.json – run summary
manhattan_plot.png – Manhattan plot
qq_plot.png – QQ plot
pca_plot.png – PCA plot
logs/ – PLINK logs

Example summary:

Model: binary
Input samples/variants: 1000 / 521779
Post-QC samples/variants: 998 / 487014
Tested variants: 487013
Significant variants (FDR < 0.05): 10

---

# Example Dataset

This repository includes a **small example dataset** to test the pipeline.

example_dataset/

example.bed
example.bim
example.fam

Run the example:

python -m gwas_session_service example_run example_dataset/example.bed example_dataset/example.bim example_dataset/example.fam --workspace ./workspace --plink plink

---

# Repository Structure

gwas-python-pipeline/

gwas_session_service/
env/environment.yml
example_dataset/
workspace/

---

# License

MIT License
