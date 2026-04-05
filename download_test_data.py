#!/usr/bin/env python3
"""
download_test_data.py
─────────────────────
Downloads a small test dataset (~50 MB total) for the germline variant
calling pipeline.

Strategy
────────
Instead of downloading a full FASTQ run (800 MB+), we:
  1. Download the chr20 GRCh38 reference FASTA from NCBI (~65 MB compressed)
  2. Stream just a 1 MB slice of the NA12878 BAM from the 1000 Genomes
     Project HTTP server (no full download needed — uses HTTP range requests)
  3. Convert that BAM slice to paired FASTQ with samtools

Final files
───────────
  data/reference/chr20_GRCh38.fa          (~200 MB uncompressed)
  data/fastq/NA12878_chr20_R1.fastq.gz    (~10 MB)
  data/fastq/NA12878_chr20_R2.fastq.gz    (~10 MB)
"""

import argparse
import os
import subprocess
import sys
from pathlib import Path

try:
    import requests
    from tqdm import tqdm
except ImportError:
    sys.exit(
        "Missing dependencies.\n"
        "Activate the conda environment first:  conda activate variant-calling"
    )

# ── URLs ──────────────────────────────────────────────────────

# GRCh38 chr20 reference from NCBI
REFERENCE_URL = (
    "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/"
    "GCA_000001405.15_GRCh38/GCA_000001405.15_GRCh38_assembly_structure/"
    "Primary_Assembly/assembled_chromosomes/FASTA/chr20.fna.gz"
)

# NA12878 low-coverage WGS BAM from 1000 Genomes (HTTPS, supports range requests)
# We stream only the chr20:1,000,000-5,000,000 region — ~30 MB of the full file
BAM_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/data/"
    "NA12878/alignment/NA12878.mapped.ILLUMINA.bwa.CEU.low_coverage.20121211.bam"
)
BAM_INDEX_URL = BAM_URL + ".bai"

# Region to extract — small enough to finish quickly, large enough to have variants
REGION = "20:1000000-5000000"

KNOWN_SITES_NOTE = """
─────────────────────────────────────────────────────────────────
 BQSR Known-Sites Files  (required to run the full pipeline)
─────────────────────────────────────────────────────────────────
 Download from the Broad Institute Google Cloud bucket:

   gsutil cp gs://genomics-public-data/resources/broad/hg38/v0/\\
     Homo_sapiens_assembly38.dbsnp138.vcf.gz \\
     data/reference/dbsnp_146.hg38.vcf.gz

   gsutil cp gs://genomics-public-data/resources/broad/hg38/v0/\\
     Mills_and_1000G_gold_standard.indels.hg38.vcf.gz \\
     data/reference/

   gatk IndexFeatureFile -I data/reference/dbsnp_146.hg38.vcf.gz
   gatk IndexFeatureFile -I data/reference/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz

 Install gsutil:  https://cloud.google.com/sdk/docs/install
─────────────────────────────────────────────────────────────────
"""


# ── Helpers ───────────────────────────────────────────────────

def _cmd_exists(name: str) -> bool:
    return subprocess.run(["which", name], capture_output=True).returncode == 0


def _require(tool: str) -> None:
    if not _cmd_exists(tool):
        sys.exit(
            f"\n✗ '{tool}' not found on PATH.\n"
            "  Make sure the conda env is active:  conda activate variant-calling"
        )


def http_download(url: str, dest: Path, desc: str) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists():
        print(f"  ✓ Already exists, skipping: {dest}")
        return
    print(f"\n→ {desc}")
    r = requests.get(url, stream=True, timeout=60)
    r.raise_for_status()
    total = int(r.headers.get("content-length", 0))
    with open(dest, "wb") as fh, tqdm(
        desc=desc, total=total, unit="B", unit_scale=True, unit_divisor=1024
    ) as bar:
        for chunk in r.iter_content(chunk_size=65536):
            fh.write(chunk)
            bar.update(len(chunk))
    print(f"  Saved: {dest}")


def create_dirs() -> None:
    dirs = [
        "data/reference", "data/fastq",
        "results/fastqc", "results/aligned", "results/dedup",
        "results/bqsr", "results/vcf", "results/multiqc",
        "logs/fastqc", "logs/bwa", "logs/picard",
        "logs/bqsr", "logs/haplotypecaller", "logs/genotypegvcfs",
    ]
    for d in dirs:
        Path(d).mkdir(parents=True, exist_ok=True)
    print("  ✓ Directory structure ready")


# ── Steps ─────────────────────────────────────────────────────

def download_reference() -> None:
    gz = Path("data/reference/chr20_GRCh38.fa.gz")
    fa = Path("data/reference/chr20_GRCh38.fa")
    if fa.exists():
        print(f"  ✓ Reference already present: {fa}")
        return
    http_download(REFERENCE_URL, gz, "GRCh38 chr20 reference (~65 MB)")
    print("\n→ Decompressing reference...")
    subprocess.run(["gunzip", "-k", str(gz)], check=True)
    print(f"  Decompressed: {fa}")


def download_bam_index() -> None:
    """Download just the BAM index file (~800 KB) so samtools can stream the BAM."""
    bai = Path("data/reference/NA12878.bam.bai")
    http_download(BAM_INDEX_URL, bai, "NA12878 BAM index (~800 KB)")


def extract_fastq_from_bam() -> None:
    """
    Stream a small region from the remote BAM using samtools view,
    then convert to paired FASTQ. No full BAM download needed.
    ~30 MB of data transferred total.
    """
    r1 = Path("data/fastq/NA12878_chr20_R1.fastq.gz")
    r2 = Path("data/fastq/NA12878_chr20_R2.fastq.gz")

    if r1.exists() and r2.exists():
        print(f"  ✓ FASTQ files already present")
        return

    _require("samtools")

    print(f"\n→ Streaming region {REGION} from 1000 Genomes BAM (~30 MB transfer)...")
    print("  This uses HTTP range requests — no full file download needed.")

    # Temp unsorted BAM for the region
    tmp_bam = Path("data/fastq/tmp_region.bam")

    # samtools view streams just the region from the remote URL
    view_cmd = [
        "samtools", "view", "-b",
        "-o", str(tmp_bam),
        BAM_URL,
        REGION,
    ]
    print(f"  Running: {' '.join(view_cmd)}")
    result = subprocess.run(view_cmd, capture_output=True, text=True)
    if result.returncode != 0:
        print(f"  stderr: {result.stderr}")
        sys.exit("✗ samtools view failed — check your internet connection.")

    # Sort by name (required for paired FASTQ export)
    tmp_sorted = Path("data/fastq/tmp_sorted.bam")
    subprocess.run(
        ["samtools", "sort", "-n", "-o", str(tmp_sorted), str(tmp_bam)],
        check=True
    )

    # Export to paired gzipped FASTQ
    subprocess.run(
        [
            "samtools", "fastq",
            "-1", str(r1),
            "-2", str(r2),
            "-0", "/dev/null",   # discard unpaired/other
            "-s", "/dev/null",
            str(tmp_sorted),
        ],
        check=True
    )

    # Clean up temp files
    tmp_bam.unlink(missing_ok=True)
    tmp_sorted.unlink(missing_ok=True)

    r1_size = r1.stat().st_size / 1e6
    r2_size = r2.stat().st_size / 1e6
    print(f"  ✓ R1: {r1}  ({r1_size:.1f} MB)")
    print(f"  ✓ R2: {r2}  ({r2_size:.1f} MB)")


def index_reference() -> None:
    fa = Path("data/reference/chr20_GRCh38.fa")
    if not fa.exists():
        sys.exit("✗ Reference FASTA not found. Run download first.")

    _require("bwa")
    _require("samtools")
    _require("gatk")

    if not Path("data/reference/chr20_GRCh38.fa.bwt").exists():
        print("\n→ BWA indexing reference (~3 min)...")
        subprocess.run(["bwa", "index", str(fa)], check=True)
        print("  ✓ BWA index complete")
    else:
        print("  ✓ BWA index already exists")

    if not Path("data/reference/chr20_GRCh38.fa.fai").exists():
        print("\n→ samtools faidx...")
        subprocess.run(["samtools", "faidx", str(fa)], check=True)
        print("  ✓ samtools fai index complete")
    else:
        print("  ✓ samtools fai index already exists")

    if not Path("data/reference/chr20_GRCh38.dict").exists():
        print("\n→ GATK sequence dictionary...")
        subprocess.run(
            ["gatk", "CreateSequenceDictionary", "-R", str(fa)],
            check=True
        )
        print("  ✓ GATK dictionary complete")
    else:
        print("  ✓ GATK dictionary already exists")


# ── Main ──────────────────────────────────────────────────────

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download small test dataset for the variant calling pipeline"
    )
    parser.add_argument("--no-index", action="store_true",
                        help="Skip indexing the reference after download")
    args = parser.parse_args()

    print("=" * 60)
    print("  Germline Variant Calling — Test Data Downloader")
    print("  Dataset: NA12878 chr20:1-5Mb  (~50 MB total)")
    print("=" * 60)

    print("\n[1/4] Creating directories...")
    create_dirs()

    print("\n[2/4] Downloading reference genome (chr20 GRCh38)...")
    download_reference()

    print("\n[3/4] Extracting NA12878 reads for chr20:1-5Mb...")
    extract_fastq_from_bam()

    if not args.no_index:
        print("\n[4/4] Indexing reference...")
        index_reference()
    else:
        print("\n[4/4] Skipping indexing (--no-index)")

    print("\n" + "=" * 60)
    print("  Done! Total data: ~50 MB")
    print("=" * 60)
    print(KNOWN_SITES_NOTE)
    print("Next steps:")
    print("  1. Download BQSR known-sites files (see above)")
    print("  2. snakemake --cores 4 --dry-run")
    print("  3. snakemake --cores 4")
    print()


if __name__ == "__main__":
    main()
