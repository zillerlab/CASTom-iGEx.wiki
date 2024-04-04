## Obtaining PriLer models
Reference PriLer models can be obtained from 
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
can be very different, the specifics depend heavily on the format of your data. Importantly, the output must be in
gzipped oxford format (`.gen.gz` + `.sample`, see https://www.cog-genomics.org/plink/2.0/input#oxford), split by 
chromosomes. 

This step can typically be done using PLINK 2.0 (https://www.cog-genomics.org/plink/2.0/). For example data in BGEN
format (`exampleDataset.bed` + `exampleDataset.bim` + `exampleDataset.fam`) not split by chromosomes, the command will
look like this:

```bash
for c in {1..22}; do 
  plink2 \
    --bfile "${path_to_data}/exampleDataset" \
    --chr "${c}" \
    --freq cols=+pos \
    --recode oxford bgz ref-first \
    --out "${path_to_data}/exampleDataset_chr${c}"
done
```

This command in addition calculates allele frequencies, which are then matched together with the reference variant
annotation information to find the intersection of the variants and correct REF/ALT pairs using a custom script:

```bash
${path_to_castom}/Software/model_prediction/matchGenotypeModel.R \
  --varInfoFile "${path_to_figshare}/GTEx/genotype_info/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_" \
  --aFreqFile "${path_to_data}/exampleDataset_" \
  --cohortName example \
  --altFrqColumn EXP_FREQ_A1_GTEx \
  --altFrqDiff 0.15 \
  --outInfoFold "${path_to_data}"
```

For this example, we use a model trained on GTEx. Here, `--varInfoFile` is the path to the reference variant
annotation files, including the prefix (until `chr...`). Similarly, `--aFreqFile` points to the prefix of the .afreq 
files created by PLINK in the previous step. To compare frequencies of alternative alleles between the model and the 
new data, we specify the name of the column with this info in the variant annotation files with `--altFrqColumn` 
(for models trained on CMC data we would use "ALT_freq" instead of "EXP_FREQ_A1_GTEx") and maximum allowed absolute 
difference in frequency with `--altFrqDiff` (0.15 is the default). You can omit `--altFrqColumn` parameter to skip the
check (e.g. when working with custom trained PriLer models), but it is recommended to do it when this information is
available.

The script produces harmonized variant information files `Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_chr...`
and a file with the overall match statistics `example_match_stats.txt`, which contains variant filtering details
for each chromosome and in total. Importantly, if the total percentage of variants shared with the reference is below 
60%, the script will provide a warning that the chosen model might perform poorly with the new data.

## Converting genetic data to PriLer-compatible dosage format

Harmonized variant information files are next used to filter the genetic data accordingly using PLINK:

```bash
for c in {1..22}; do 
  plink2 \
    --gen "${path_to_data}/exampleDataset_chr${c}.gen.gz" ref-first \
    --sample "${path_to_data}/exampleDataset_chr${c}.sample" \
    --extract <(cut -f 3 "${path_to_data}/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_chr${c}.txt") \
    --ref-allele force "${path_to_data}/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_chr${c}.txt" 5 3 \
    --recode oxford bgz ref-first \
    --out "${path_to_data}/exampleDataset_filtered_ref_alt_chr${c}"
done
```

Since PriLer uses a specific genetic dosage format, one more step is required to convert the processed `.gen` files
to this format. This is achieved using a second custom script:

```bash
${path_to_castom}/Software/model_prediction/formatGenotypeDosage.R \
  --genFile "${path_to_data}/exampleDataset_filtered_ref_alt_" \
  --dosageThresh 0.1 \
  --outDosageFold "${path_to_data}"
```

Dosage values below a certain value can be rounded to 0 with `--dosageThresh` parameter (0.1 is the default value).
This script produces files `exampleDataset_filtered_ref_alt_dosage_chr...`, which are ready to use as input to PriLer.

## Running PriLer

Finally, we can use the processed data to predict gene expression with a reference model:

```bash
${path_to_castom}/Software/model_prediction/PriLer_predictGeneExp_smallerVariantSet_run.R \
  --genoDat_file "${path_to_data}/exampleDataset_filtered_ref_alt_dosage_" \
  --outTrain_fold "${path_to_figshare}/GTEx/tissues/${tissue}/" \
  --genoInfo_file "${path_to_data}/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_example_" \
  --genoInfo_model_file "${path_to_figshare}/GTEx/genotype_info/Genotype_VariantsInfo_matched_PGCgwas-CADgwas_" \
  --InfoFold "${path_to_figshare}/GTEx/tissues/${tissue}/" \
  --covDat_file "${path_to_data}/example_sample_cov.txt" \
  --outFold "${path_to_results}"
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