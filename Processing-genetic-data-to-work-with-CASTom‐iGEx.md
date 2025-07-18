## Obtaining PriLer models
Reference PriLer models can be downloaded from 
https://figshare.com/articles/dataset/Trained_PriLer_models_on_European_ancestry_individuals/22347574/2. 

Models consist of four parts: 
- Annotation for all SNPs used for training of the models - files `Genotype_VariantsInfo...`, located in
`genotype_info` directory in either CMC or GTEx subdirectories
- Information on gene-SNP distances - files `ENSEMBL_gene_SNP...` in a tissue-specific model directory
- The main model information with training statistics - file `resPrior_regEval_allchr.txt` in a 
tissue-specific model directory
- SNP-gene weights - file `resPrior_regCoeffSnps_allchr.RData` in a tissue-specific model directory

For this guide, we assume that the full figshare directory was downloaded. We will refer to the location of the
downloaded directory as `path_to_figshare` in the following steps.

## Harmonizing variant sets between reference models and new data
For custom genotype data to work with PriLer reference models, it must be processed accordingly.
First, variants must be filtered to leave only SNPs present in the reference model. Second, the definition of
reference (REF) and alternative (ALT) alleles must be the same as in the reference model. Depending on the initial
processing of the data, this might not be the case (e.g. when alleles are major/minor-coded). Finally (recommended),
the frequency of the alternative alleles must not deviate strongly from the data used to train the model, as it can 
negatively affect the performance.

These steps are achieved using common genetics software, as well as two custom scripts provided with CASTom-iGEx in
`Software/model_prediction/`.

The first step is to convert new genotype data to a format suitable for the subsequent steps. As starting formats 
can be very different, the specifics depend heavily on the format of your data. However, for most of the common formats, 
this step can be done using PLINK 2.0 (https://www.cog-genomics.org/plink/2.0/). 

We will use an example dataset in BGEN format (`exampleDataset.bed` + `exampleDataset.bim` + `exampleDataset.fam`) 
not split by chromosomes.

We start with summarizing the information about the variants in the example dataset, including alternative allele
frequencies:

```bash
for c in {1..22}; do 
  plink2 \
    --bfile "${path_to_data}/exampleDataset" \
    --chr "${c}" \
    --freq cols=+pos \
    --out "${path_to_data}/exampleDataset_chr${c}"
done
```

This command produces `.afreq` files per each chromosome. We then match the information about the variants 
between the new data and the reference model using a custom script provided with `CASTom-iGEx`:

```bash
${path_to_castom}/Software/model_prediction/matchGenotypeModel.R \
  --varInfoFile "${path_to_figshare}/GTEx/genotype_info/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_" \
  --aFreqFile "${path_to_data}/exampleDataset_" \
  --cohortName example \
  --altFrqColumn EXP_FREQ_A1_GTEx \
  --altFrqDiff 0.15 \
  --outInfoFold "${path_to_data}"
```

Internally, the matching is done via comparing the position and the reference/alternative alleles for each SNPs to
the variant annotation from the reference model. If the alleles do not match, the script will automatically try to 
flip reference and alternative alleles to match the model. If the alleles still do not match, the SNP is discarded.

For this example, we use a model trained on GTEx. Here, `--varInfoFile` is the path to the reference variant
annotation files, including the prefix (until `chr...`). Similarly, `--aFreqFile` points to the prefix of the .afreq 
files created by PLINK in the previous step. To compare frequencies of alternative alleles between the model and the 
new data, we specify the name of the column with this info in the variant annotation files with `--altFrqColumn` 
(for models trained on CMC data we would use "ALT_freq" instead of "EXP_FREQ_A1_GTEx") and maximum allowed absolute 
difference in frequency with `--altFrqDiff` (0.15 is the default). You can omit `--altFrqColumn` parameter to skip the
check (e.g. when working with custom PriLer models), but it is recommended to do it when this information is
available.

The script produces harmonized variant information files `Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_chr...`
and a file with the overall match statistics `example_match_stats.txt`, which contains variant filtering details
for each chromosome and in total. Importantly, if the total percentage of variants shared with the reference is below 
60%, the script will provide a warning that the chosen model might perform poorly with the new data.

<details>
<summary><b>Explanation of the matching stats file format:</b></summary>

| Column | Description |
| ------------- | ------------- |
| *chr* | Chromosome  |
| *snps_model* | N SNPs in the reference model |
| *snps_cohort* | N SNPs in the dataset |
| *common_snps* | N SNPs shared between the reference and the dataset |
| *ref_alt_rev* | N SNPs that had to be flipped (reference/alternative allele) to match the model |
| *alt_frq_fail* | N matched SNPs that didn't pass alternative allele frequency check |
| *snps_final* | N matched SNPs that passed frequency check |
| *model_perc* | % SNPs in the reference that were matched and passed the frequency check |
</details>

## Converting genetic data to PriLer-compatible dosage format

Harmonized variant information files are next used to filter the genetic data accordingly using PLINK:

```bash
for c in {1..22}; do 
  plink2 \
    --bfile "${path_to_data}/exampleDataset" \
    --extract <(cut -f 3 "${path_to_data}/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_chr${c}.txt") \
    --ref-allele force "${path_to_data}/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_chr${c}.txt" 6 3 \
    --export Av \
    --out "${path_to_data}/exampleDataset_filtered_ref_alt_chr${c}"
done
```

We use the `Av` (`.traw`) format to convert SNP dosages to a single value that represents alternative allele dosage. In 
addition we also filter the dataset to include only the SNPs present in the reference model files and flip reference and
alternative alleles where appropriate.
Since the `Av` conversion with PLINK by default produces dosages of reference alleles, we force PLINK to treat alternative 
alleles as the "reference" allele for this specific step. Note that it doesn't affect the definition of reference and 
alternative alleles, which are defined in the reference model as relative to the reference hg19 genome.

PriLer uses a specific genetic dosage format, so one more simple formatting step is required to convert the processed 
`.traw` files to this format. This is achieved using a second custom script:

```bash
${path_to_castom}/Software/model_prediction/formatGenotypeDosage.R \
  --trawFile "${path_to_data}/exampleDataset_filtered_ref_alt_" \
  --sampleFile "${path_to_data}/exampleDataset.fam" \
  --sampleNameColumn 2 \
  --dosageThresh 0.1 \
  --outDosageFold "${path_to_data}"
```

Depending on the dataset, the individual Ids might have different naming scheme. The `--sampleNameColumn` allows to pick
which column to use as individual Ids (column names) in the processed genotype files. Typically, "1" corresponds to `FID`
and "2" corresponds to `IID`. `IID` is the standard choice, but to be safe, the default setting of this parameter is to
concatenate `FID` and `IID`. Check the starting sample annotation file and the header of the processed genotype files -
in the next steps the sample metadata file (see below) must have the same individual Ids as the columns in the processed files.
Dosage values below a certain value can be rounded to 0 with `--dosageThresh` parameter (0.1 is the default value).
This script produces files `exampleDataset_filtered_ref_alt_dosage_chr...` files, which are ready to use as input to PriLer.

## Running PriLer

Finally, we can use the processed data to predict gene expression with a reference model:

```bash
${path_to_castom}/Software/model_prediction/PriLer_predictGeneExp_smallerVariantSet_run.R \
  --genoDat_file "${path_to_data}/exampleDataset_filtered_ref_alt_" \
  --outTrain_fold "${path_to_figshare}/GTEx/tissues/${tissue}/" \
  --genoInfo_file "${path_to_data}/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_" \
  --genoInfo_model_file "${path_to_figshare}/GTEx/genotype_info/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_" \
  --InfoFold "${path_to_figshare}/GTEx/tissues/${tissue}/" \
  --covDat_file "${path_to_data}/example_sample_cov.txt" \
  --outFold "${path_to_results}/"
```

Here, `--outTrain_fold` is a directory which contains model files `resPrior_regEval_allchr.txt` and
`resPrior_regCoeffSnps_allchr.RData` for a specific tissue. The `--InfoFold` is a directory with gene-SNP distance
information files `ENSEMBL_gene_SNP...`, which is the same directory as the previous one in the figshare directory.
Path to the reference variant annotation information files is specified with `--genoInfo_model_file`, while path to the
harmonized variant annotation files, obtained during this workflow, is specified with `--genoInfo_file`. 

Finally, `--covDat_file` is a tab-separated text file with sample metadata. It must include columns `Individual_ID`
and `genoSample_ID`. The first one specifies sample names in the phenotype annotation file (see next CASTom steps),
while the second one specifies sample names in the genetic data. The sample names can be the same for both. The rest of
the columns contain covariates to control for. A column "Dx" (diagnosis, 0 = control, 1 = case) is an optional
column with a special meaning - it is used downstream to build the reference set when computing T-scores.

The script produces a file `predictedExpression.txt.gz` which can be immediately used in the next steps of CASTom-iGEx
workflow.