#!/usr/bin/env nextflow
// Day 1 — minimal reproducible pipeline: FastQC + BWA-MEM + Samtools
// CIGASS / AFRETEC Bootcamp. Run from the project root (where data/day1 lives).
nextflow.enable.dsl = 2

params.input     = 'data/day1/samples.csv'
params.reference = 'data/day1/reference/Pf3D7_demo.fasta'
params.outdir    = 'results'

process FASTQC {
    tag "$sample"
    publishDir "${params.outdir}/fastqc", mode: 'copy'
    input:
        tuple val(sample), path(r1), path(r2)
    output:
        path "*_fastqc.zip"
    script:
    """
    fastqc ${r1} ${r2} -q
    """
}

process BWA_INDEX {
    input:
        path ref
    output:
        tuple path(ref), path("${ref}.*")
    script:
    """
    bwa index ${ref}
    """
}

process BWA_MEM {
    tag "$sample"
    publishDir "${params.outdir}/bam", mode: 'copy'
    cpus 2
    input:
        tuple val(sample), path(r1), path(r2)
        tuple path(ref), path(idx)
    output:
        tuple val(sample), path("${sample}.sorted.bam"), path("${sample}.sorted.bam.bai")
    script:
    """
    bwa mem -k 19 -t ${task.cpus} \
        -R '@RG\\tID:${sample}\\tSM:${sample}\\tPL:ILLUMINA\\tLB:lib1' \
        ${ref} ${r1} ${r2} | samtools sort -@ ${task.cpus} -o ${sample}.sorted.bam
    samtools index ${sample}.sorted.bam
    """
}

process FLAGSTAT {
    tag "$sample"
    publishDir "${params.outdir}/stats", mode: 'copy'
    input:
        tuple val(sample), path(bam), path(bai)
    output:
        path "${sample}.flagstat.txt"
    script:
    """
    samtools flagstat ${bam} > ${sample}.flagstat.txt
    """
}

workflow {
    reads = Channel.fromPath(params.input)
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, file(row.fastq_1), file(row.fastq_2)) }

    FASTQC(reads)

    idx  = BWA_INDEX(Channel.value(file(params.reference))).first()
    bams = BWA_MEM(reads, idx)
    FLAGSTAT(bams)
}
