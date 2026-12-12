
# Raw data access


## Public access

Through the [_smokingMouse_](https://bioconductor.org/packages/release/data/experiment/html/smokingMouse.html) Bioconductor data package, we offer free open access to all generated and analyzed  [`RangedSummarizedExperiment`](https://www.bioconductor.org/packages/devel/bioc/vignettes/SummarizedExperiment/inst/doc/SummarizedExperiment.html) (RSE) objects containing:

* The raw expression counts and lognorm counts of genes, exons, and exon-exon junctions, and the transcripts per million (TMP) and log-TPM of transcripts, across the 208 mouse samples from pup and adult brain, and adult blood. 
* Sample-level metadata (what's contained in [Maternal_Smoking_pheno.txt](Maternal_Smoking_pheno.txt)) and quality control metrics.
* Information of gene expression features. 

The results of the DEA for smoking exposure in human postmortem prenatal and adult prefrontal cortices from [Semick et al., 2020](https://www.nature.com/articles/s41380-018-0223-1) are also accessible.

See more details of the provided datasets and how to access them in the [_smokingMouse_ ](http://research.libd.org/smokingMouse/) web page.

### Raw FASTQ files

The raw bulk RNA-seq FASTQ files for all 208 samples are available from the NCBI Sequence Read Archive (SRA) under BioProject [PRJNA1175674](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1175674) (SRA study [SRP539973](https://www.ncbi.nlm.nih.gov/sra?term=SRP539973)). All samples were sequenced paired-end on an Illumina NovaSeq 6000. The SRA [Run Selector](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=PRJNA1175674) lists the run accession (`SRR`) for each sample.

The SRA sample names match the `SAMPLE_ID` column of [Maternal_Smoking_pheno.txt](Maternal_Smoking_pheno.txt), except for the 24 blood samples, which are named `Sample_<ID>_blood` in SRA instead of `<ID>-blood` (for example, `Sample_FC1P1_blood` in SRA is `FC1P1-blood` here).



## Internal access

The raw data from this project lives at different external directories.

The script `code/01_SPEAQeasy/01_make_manifest.R` creates soft links (stored in `raw-data/fastq`) to the original raw data.

Originally, the paths to the original data were determined by reading in: `/dcl01/lieber/ajaffe/lab/Nicotine/nicotine_mouse_rnaseq/blood/preprocessed_data_RNAsp/samples.manifest` and `/dcl01/lieber/ajaffe/lab/Nicotine/nicotine_mouse_rnaseq/brain/preprocessed_data_RNAsp/samples.manifest`, which ultimately refered to FASTQ files under `/dcl01/lieber/ajaffe/lab/Nicotine/nicotine_mouse_rnaseq/FASTQ/`. After data was transferred from dcl01 to dcs05, `code/01_SPEAQeasy/01_make_manifest.R` was re-run, referring to new paths under `/dcs05/lieber/marmaypag/nicotineGonzalez2023_LIBD001`.

SPEAQeasy was run after the first execution of `code/01_SPEAQeasy/01_make_manifest.R` and referenced files under dcl01 (which should not make a difference).
