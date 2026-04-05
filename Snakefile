# ═══════════════════════════════════════════════════════════════
# Germline Variant Calling Pipeline  —  Snakefile
# Follows GATK Best Practices (GRCh38)
#
# Steps
# ──────
#  1. FastQC                — raw read quality control
#  2. BWA-MEM               — alignment to GRCh38
#  3. Picard MarkDuplicates  — flag PCR duplicates
#  4. GATK BaseRecalibrator  — build BQSR correction model
#  5. GATK ApplyBQSR         — apply corrected quality scores
#  6. GATK HaplotypeCaller   — per-sample gVCF
#  7. GATK GenotypeGVCFs     — genotype gVCF → final VCF
#  8. MultiQC                — aggregate QC report
#
# Before running, download BQSR known-sites files:
#   See README.md → "Enabling BQSR"
# ═══════════════════════════════════════════════════════════════

import os

configfile: "config.yaml"

SAMPLES   = list(config["samples"].keys())
REF       = config["reference"]["fasta"]
DIRS      = config["dirs"]
TOOLS     = config["tools"]
PARAMS    = config["params"]

def rg_string(sample):
    rg = config["samples"][sample]["read_group"]
    return (
        f"@RG\\tID:{rg['ID']}\\tSM:{rg['SM']}"
        f"\\tLB:{rg['LB']}\\tPL:{rg['PL']}\\tPU:{rg['PU']}"
    )


# ═══════════════════════════════════════════════════════════════
# Rule: all  — final outputs that drive the whole pipeline
# ═══════════════════════════════════════════════════════════════
rule all:
    input:
        expand(
            "results/fastqc/{sample}_R{read}_fastqc.html",
            sample=SAMPLES, read=[1, 2]
        ),
        expand("results/vcf/{sample}.vcf.gz", sample=SAMPLES),
        "results/multiqc/multiqc_report.html"


# ═══════════════════════════════════════════════════════════════
# STEP 1 — FastQC
# Checks raw read quality before we spend time aligning bad data.
# ═══════════════════════════════════════════════════════════════
rule fastqc:
    input:
        r1 = lambda wc: config["samples"][wc.sample]["read1"],
        r2 = lambda wc: config["samples"][wc.sample]["read2"],
    output:
        html_r1 = "results/fastqc/{sample}_R1_fastqc.html",
        html_r2 = "results/fastqc/{sample}_R2_fastqc.html",
        zip_r1  = "results/fastqc/{sample}_R1_fastqc.zip",
        zip_r2  = "results/fastqc/{sample}_R2_fastqc.zip",
    params:
        outdir = "results/fastqc",
        fastqc = TOOLS["fastqc"],
    log:
        "logs/fastqc/{sample}.log"
    threads: 2
    shell:
        """
        mkdir -p {params.outdir}
        {params.fastqc} --threads {threads} \
            --outdir {params.outdir} \
            {input.r1} {input.r2} \
            > {log} 2>&1

        r1_stem=$(basename {input.r1} .fastq.gz)
        r2_stem=$(basename {input.r2} .fastq.gz)

        mv {params.outdir}/${{r1_stem}}_fastqc.html {output.html_r1} 2>/dev/null || true
        mv {params.outdir}/${{r1_stem}}_fastqc.zip  {output.zip_r1}  2>/dev/null || true
        mv {params.outdir}/${{r2_stem}}_fastqc.html {output.html_r2} 2>/dev/null || true
        mv {params.outdir}/${{r2_stem}}_fastqc.zip  {output.zip_r2}  2>/dev/null || true
        """


# ═══════════════════════════════════════════════════════════════
# STEP 2 — BWA-MEM
# Maps each short read to its position on the reference genome.
# Pipes directly into samtools sort to avoid a huge SAM temp file.
# ═══════════════════════════════════════════════════════════════
rule bwa_mem:
    input:
        r1  = lambda wc: config["samples"][wc.sample]["read1"],
        r2  = lambda wc: config["samples"][wc.sample]["read2"],
        ref = REF,
    output:
        bam = temp("results/aligned/{sample}.sorted.bam"),
        bai = temp("results/aligned/{sample}.sorted.bam.bai"),
    params:
        bwa      = TOOLS["bwa"],
        samtools = TOOLS["samtools"],
        rg       = lambda wc: rg_string(wc.sample),
        extra    = PARAMS["bwa_extra"],
    log:
        "logs/bwa/{sample}.log"
    threads: PARAMS["threads"]
    shell:
        """
        mkdir -p results/aligned
        {params.bwa} mem \
            -t {threads} \
            {params.extra} \
            -R '{params.rg}' \
            {input.ref} \
            {input.r1} {input.r2} \
            2> {log} \
          | {params.samtools} sort \
                -@ {threads} \
                -o {output.bam} \
                - \
            >> {log} 2>&1
        {params.samtools} index {output.bam} >> {log} 2>&1
        """


# ═══════════════════════════════════════════════════════════════
# STEP 3 — Picard MarkDuplicates
# Flags PCR duplicate reads so GATK doesn't count them as extra
# evidence. Does NOT delete them — just marks them.
# ═══════════════════════════════════════════════════════════════
rule mark_duplicates:
    input:
        bam = "results/aligned/{sample}.sorted.bam",
    output:
        bam     = "results/dedup/{sample}.dedup.bam",
        bai     = "results/dedup/{sample}.dedup.bam.bai",
        metrics = "results/dedup/{sample}.dup_metrics.txt",
    params:
        picard   = TOOLS["picard"],
        samtools = TOOLS["samtools"],
    log:
        "logs/picard/{sample}.log"
    shell:
        """
        mkdir -p results/dedup
        {params.picard} MarkDuplicates \
            INPUT={input.bam} \
            OUTPUT={output.bam} \
            METRICS_FILE={output.metrics} \
            VALIDATION_STRINGENCY=SILENT \
            CREATE_INDEX=true \
            > {log} 2>&1
        {params.samtools} index {output.bam} >> {log} 2>&1 || true
        [ -f {output.bam}.bai ] && mv {output.bam}.bai {output.bai} || true
        """


# ═══════════════════════════════════════════════════════════════
# STEP 4 — GATK BaseRecalibrator
# Learns systematic sequencer error patterns by comparing your
# data against known variant sites (dbSNP, Mills).
# Outputs a recalibration table — not a BAM yet.
# ═══════════════════════════════════════════════════════════════
rule base_recalibrator:
    input:
        bam   = "results/dedup/{sample}.dedup.bam",
        ref   = REF,
        dbsnp = config["known_sites"]["dbsnp"],
        mills = config["known_sites"]["mills"],
    output:
        recal_table = "results/bqsr/{sample}.recal.table",
    params:
        gatk = TOOLS["gatk"],
    log:
        "logs/bqsr/{sample}.BaseRecalibrator.log"
    shell:
        """
        mkdir -p results/bqsr
        {params.gatk} BaseRecalibrator \
            -I {input.bam} \
            -R {input.ref} \
            --known-sites {input.dbsnp} \
            --known-sites {input.mills} \
            -O {output.recal_table} \
            > {log} 2>&1
        """


# ═══════════════════════════════════════════════════════════════
# STEP 5 — GATK ApplyBQSR
# Applies the recalibration table from step 4 to rewrite the
# quality scores in the BAM — the final "cleaned" BAM.
# ═══════════════════════════════════════════════════════════════
rule apply_bqsr:
    input:
        bam         = "results/dedup/{sample}.dedup.bam",
        recal_table = "results/bqsr/{sample}.recal.table",
        ref         = REF,
    output:
        bam = "results/bqsr/{sample}.recal.bam",
        bai = "results/bqsr/{sample}.recal.bam.bai",
    params:
        gatk     = TOOLS["gatk"],
        samtools = TOOLS["samtools"],
    log:
        "logs/bqsr/{sample}.ApplyBQSR.log"
    shell:
        """
        {params.gatk} ApplyBQSR \
            -R {input.ref} \
            -I {input.bam} \
            --bqsr-recal-file {input.recal_table} \
            -O {output.bam} \
            > {log} 2>&1
        {params.samtools} index {output.bam} -o {output.bai} >> {log} 2>&1
        """


# ═══════════════════════════════════════════════════════════════
# STEP 6 — GATK HaplotypeCaller
# Calls variants using local de-novo assembly on the recalibrated
# BAM. GVCF mode emits all sites for joint genotyping later.
# ═══════════════════════════════════════════════════════════════
rule haplotype_caller:
    input:
        bam = "results/bqsr/{sample}.recal.bam",
        ref = REF,
    output:
        gvcf = "results/vcf/{sample}.g.vcf.gz",
        tbi  = "results/vcf/{sample}.g.vcf.gz.tbi",
    params:
        gatk      = TOOLS["gatk"],
        erc       = PARAMS["haplotype_caller"]["emit_ref_confidence"],
        java_opts = PARAMS["haplotype_caller"]["java_opts"],
    log:
        "logs/haplotypecaller/{sample}.log"
    shell:
        """
        mkdir -p results/vcf
        {params.gatk} --java-options '{params.java_opts}' HaplotypeCaller \
            -R {input.ref} \
            -I {input.bam} \
            -O {output.gvcf} \
            -ERC {params.erc} \
            > {log} 2>&1
        """


# ═══════════════════════════════════════════════════════════════
# STEP 7 — GATK GenotypeGVCFs
# Converts the all-sites gVCF into a final VCF listing only
# positions where this sample differs from the reference.
# ═══════════════════════════════════════════════════════════════
rule genotype_gvcfs:
    input:
        gvcf = "results/vcf/{sample}.g.vcf.gz",
        ref  = REF,
    output:
        vcf = "results/vcf/{sample}.vcf.gz",
        tbi = "results/vcf/{sample}.vcf.gz.tbi",
    params:
        gatk = TOOLS["gatk"],
    log:
        "logs/genotypegvcfs/{sample}.log"
    shell:
        """
        {params.gatk} GenotypeGVCFs \
            -R {input.ref} \
            -V {input.gvcf} \
            -O {output.vcf} \
            > {log} 2>&1
        """


# ═══════════════════════════════════════════════════════════════
# STEP 8 — MultiQC
# Aggregates all QC reports into one dashboard HTML page.
# ═══════════════════════════════════════════════════════════════
rule multiqc:
    input:
        fastqc_zips = expand(
            "results/fastqc/{sample}_R{read}_fastqc.zip",
            sample=SAMPLES, read=[1, 2]
        ),
        dup_metrics = expand(
            "results/dedup/{sample}.dup_metrics.txt",
            sample=SAMPLES
        ),
    output:
        report = "results/multiqc/multiqc_report.html",
    log:
        "logs/multiqc.log"
    shell:
        """
        mkdir -p results/multiqc
        multiqc results/ logs/ \
            --outdir results/multiqc \
            --force \
            > {log} 2>&1
        """
