# Germline Variant Calling Pipeline

A GATK Best Practices pipeline for finding DNA variants in human germline samples.

---

## What this does (plain English)

```
Raw reads (FASTQ)
      │
      ▼ FastQC — "Is the data quality good enough?"
      │
      ▼ BWA-MEM — "Where in the genome does each read come from?"
      │
  Sorted BAM
      │
      ▼ Picard MarkDuplicates — "Remove PCR copies so we don't double-count evidence"
      │
  Deduplicated BAM
      │
      ▼ GATK BaseRecalibrator — "Learn the sequencer's systematic error patterns"
      ▼ GATK ApplyBQSR        — "Fix the quality scores using that model"
      │
  Recalibrated BAM
      │
      ▼ GATK HaplotypeCaller — "Find every position that differs from the reference"
      │
      ▼ GATK GenotypeGVCFs — "Finalize the variant calls"
      │
      VCF  ← your final answer: a table of mutations
      │
      ▼ MultiQC — "Summarise all QC into one report"
```

---

## Prerequisites

| What you need | Why |
|---|---|
| [Miniconda](https://docs.conda.io/en/latest/miniconda.html) | Manages tool versions in isolated environments |
| ~6 GB free disk space | Conda env (~3.2 GB) + reference + reads + results |
| ~4 CPU cores, 8 GB RAM | Recommended for the test run |

---

## Quick Start

### 1. Create the conda environment

```bash
# Apple Silicon Mac (M1/M2/M3) — use osx-64 builds via Rosetta
CONDA_SUBDIR=osx-64 conda env create -f conda_env.yaml

# Intel Mac / Linux
conda env create -f conda_env.yaml
```

Takes 5–15 minutes. Installs FastQC, BWA, Samtools, Picard, GATK4, Snakemake, MultiQC.

### 2. Activate the environment

```bash
conda activate variant-calling

# Apple Silicon only — lock env to Intel builds
conda config --env --set subdir osx-64
```

Your prompt will show `(variant-calling)` — all tools are now live.

### 3. Download BQSR known-sites files

BQSR requires two reference VCF files from the GATK resource bundle.
These need a Google account — install [Google Cloud SDK](https://cloud.google.com/sdk/docs/install) first, then:

```bash
# Authenticate
gcloud auth login

# Download
gsutil cp gs://genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.dbsnp138.vcf.gz \
    data/reference/dbsnp_146.hg38.vcf.gz

gsutil cp gs://genomics-public-data/resources/broad/hg38/v0/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \
    data/reference/

# Index them
gatk IndexFeatureFile -I data/reference/dbsnp_146.hg38.vcf.gz
gatk IndexFeatureFile -I data/reference/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
```

### 4. Download test data (~50 MB)

```bash
python download_test_data.py
```

Downloads:
- `data/reference/chr20_GRCh38.fa` — chromosome 20 of GRCh38 reference genome
- `data/fastq/NA12878_chr20_R1.fastq.gz` — real reads from NA12878 (chr20:1–5 Mb slice)
- `data/fastq/NA12878_chr20_R2.fastq.gz` — paired reads

Also builds BWA, samtools, and GATK indexes automatically.

### 5. Run the pipeline

```bash
# Preview what will run (nothing executes)
snakemake --cores 4 --dry-run

# Run for real
snakemake --cores 4
```

Fully automated. Takes ~10–20 minutes for the test dataset.

---

## Output files

```
results/
├── fastqc/
│   ├── NA12878_R1_fastqc.html     ← open in browser to inspect read quality
│   └── NA12878_R2_fastqc.html
├── dedup/
│   ├── NA12878.dedup.bam          ← PCR duplicates flagged
│   └── NA12878.dup_metrics.txt    ← % duplicate reads (should be <20%)
├── bqsr/
│   └── NA12878.recal.bam          ← quality scores corrected
└── vcf/
    ├── NA12878.g.vcf.gz           ← intermediate gVCF (all sites)
    └── NA12878.vcf.gz             ← FINAL VCF (variant sites only)

results/multiqc/multiqc_report.html  ← single QC dashboard
logs/                                ← full logs from every tool
```

### Reading the VCF

```bash
# Count variants
python -c "
import gzip
with gzip.open('results/vcf/NA12878.vcf.gz', 'rt') as f:
    variants = [l for l in f if not l.startswith('#')]
print(len(variants), 'variants found')
"
```

Each line in the VCF is one variant. Key columns:

| Column | Meaning |
|---|---|
| CHROM | Chromosome |
| POS | Position on the chromosome |
| REF | Reference allele (what the genome "should" be) |
| ALT | Alternate allele (what this sample actually has) |
| QUAL | Confidence score — higher is more reliable |
| FILTER | PASS = high confidence |
| FORMAT/NA12878 | Genotype: 0/1 = heterozygous, 1/1 = homozygous variant |

---

## Project structure

```
genomic-variant-analysis/
├── Snakefile              ← pipeline (8 rules: fastqc, bwa, dedup, bqsr x2, haplotypecaller, genotype, multiqc)
├── config.yaml            ← tool paths, sample names, file locations
├── conda_env.yaml         ← tool versions — recipe to rebuild the environment
├── download_test_data.py  ← fetches chr20 reference + NA12878 reads, builds indexes
└── README.md              ← this file
```

---

## Adding your own samples

Edit `config.yaml` under `samples:`:

```yaml
samples:
  MY_SAMPLE:
    read1: "data/fastq/my_sample_R1.fastq.gz"
    read2: "data/fastq/my_sample_R2.fastq.gz"
    read_group:
      ID: "MY_SAMPLE.run1"
      SM: "MY_SAMPLE"
      LB: "lib1"
      PL: "ILLUMINA"
      PU: "unit1"
```

Re-run `snakemake --cores 4` — only new samples are processed, existing results are untouched.

---

## Common errors

| Error | Likely cause | Fix |
|---|---|---|
| `command not found: bwa` | Conda env not active | `conda activate variant-calling` |
| `FileNotFoundError` on FASTQ | Data not downloaded | `python download_test_data.py` |
| Java heap space error | Not enough RAM | Set `java_opts: "-Xmx16g"` in config.yaml |
| Pipeline failed halfway | Any error | Fix the cause, re-run `snakemake --cores 4` — resumes from where it stopped |
| Force rerun everything | — | `snakemake --cores 4 --forceall` |

---

## Glossary

- **FASTQ** — raw sequencer output: millions of short DNA reads + quality scores
- **BAM** — Binary Alignment Map: reads mapped to the reference genome
- **VCF** — Variant Call Format: table of positions that differ from the reference
- **gVCF** — genomic VCF: includes non-variant sites (used for joint genotyping)
- **BQSR** — Base Quality Score Recalibration: corrects systematic sequencer errors
- **Read group (@RG)** — metadata tag in BAM linking reads to a sample/lane
- **PCR duplicate** — identical reads from the same original DNA fragment (noise)
- **GRCh38** — the current human reference genome assembly
