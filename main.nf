#!/usr/bin/env nextflow

/*
 * DeepSomatic Somatic Variant Calling Pipeline
 *
 * GPU-accelerated somatic variant calling using NVIDIA Parabricks DeepSomatic.
 * Input: Paired tumor-normal BAMs (preprocessed with BQSR applied)
 * Output: VCF files with somatic variant calls
 */

nextflow.enable.dsl = 2

// ---------------------------------------------------------------------------
// PARAMS
// ---------------------------------------------------------------------------

if (!params.containsKey('outdir'))              params.outdir = 'results'
if (!params.containsKey('ref_fasta'))           params.ref_fasta = null
if (!params.containsKey('ref_fai'))             params.ref_fai = null
if (!params.containsKey('deepsomatic_runs'))    params.deepsomatic_runs = null

// DeepSomatic-specific options
if (!params.containsKey('num_streams_per_gpu')) params.num_streams_per_gpu = 1
if (!params.containsKey('num_gpus'))            params.num_gpus = 1           // GPUs per task; >1 adds --run-partition
if (!params.containsKey('run_partition'))       params.run_partition = false  // opt-in: split the genome across GPU groups
if (!params.containsKey('gpu_num_per_partition')) params.gpu_num_per_partition = null  // only with run_partition; null = tool default (2)
if (!params.containsKey('interval_file'))       params.interval_file = null   // optional BED to restrict calling

// Empty list stands in for "no file" so the optional path input stages nothing
def NO_FILE = []

// ---------------------------------------------------------------------------
// PROCESSES
// ---------------------------------------------------------------------------

process DEEPSOMATIC {
    tag "${sampleName}"
    label 'process_high'
    container "nvcr.io/nvidia/clara/clara-parabricks:4.6.0-1"
    // Published files carry the caller name (<sample>.deepsomatic.vcf.gz) so downstream
    // tools such as consensus-calling can tell callers apart by filename. saveAs only
    // changes the published copy; it is not part of the task cache key.
    publishDir "${params.outdir}/${sampleName}", mode: 'copy',
        saveAs: { fn -> fn.replace("${sampleName}.", "${sampleName}.deepsomatic.") }
    errorStrategy 'retry'
    maxRetries 2

    input:
    tuple val(sampleName), path(tumor_bam), path(tumor_bai), path(normal_bam), path(normal_bai)
    path ref_fasta
    path ref_fai
    path interval_file

    output:
    tuple val(sampleName), path("${sampleName}.vcf.gz"), emit: vcf
    path "${sampleName}.vcf.gz.tbi", optional: true, emit: tbi
    path "${sampleName}.log", emit: log

    shell:
    '''
    set -euxo pipefail

    # ---- Diagnostics: printed to stderr so they show in the Cirro task log even if pbrun fails ----
    echo "[debug $(date -u +%FT%TZ)] task start on $(hostname): $(nproc) CPUs, $(awk '/MemTotal/{printf "%.0f", $2/1048576}' /proc/meminfo) GB RAM seen" >&2
    echo "[debug] container memory limit: $(cat /sys/fs/cgroup/memory.max 2>/dev/null || cat /sys/fs/cgroup/memory/memory.limit_in_bytes 2>/dev/null || echo unknown)" >&2
    echo "[debug] requested by Nextflow: !{task.cpus} CPUs, !{task.memory}, !{task.accelerator ? task.accelerator.request : 0} GPU(s); num_gpus=!{params.num_gpus} streams_per_gpu=!{params.num_streams_per_gpu} run_partition=!{params.run_partition}" >&2
    if command -v nvidia-smi >/dev/null 2>&1; then
        echo "[debug] GPUs visible: $(nvidia-smi --query-gpu=name --format=csv,noheader | wc -l)" >&2
        nvidia-smi --query-gpu=index,name,memory.total,driver_version --format=csv,noheader >&2 || true
    else
        echo "[debug] nvidia-smi not available" >&2
    fi
    echo "[debug] free disk in work dir:" >&2; df -h . >&2 || true
    echo "[debug] pbrun version:" >&2; pbrun --version >&2 || true
    ls -lL *.bam *.bai *.fasta* >&2 || true

    # Optionally restrict calling to the regions in a BED file (genome-wide when unset)
    interval_arg=""
    if [ -n "!{interval_file}" ]; then
        interval_arg="--interval-file !{interval_file}"
    fi

    # pbrun rejects --run-partition with .gz output ("--run-partition cannot work with .gz output"),
    # so partitioned runs write a plain .vcf that is compressed afterwards. Other runs write .vcf.gz directly.
    out_vcf="!{sampleName}.vcf.gz"
    if [ "!{params.run_partition}" = "true" ]; then
        out_vcf="!{sampleName}.vcf"
    fi

    echo "[debug $(date -u +%FT%TZ)] inputs ready, starting pbrun deepsomatic (output ${out_vcf})" >&2

    # Run DeepSomatic
    pbrun deepsomatic \
        --in-tumor-bam !{tumor_bam} \
        --in-normal-bam !{normal_bam} \
        --ref !{ref_fasta} \
        --out-variants ${out_vcf} \
        --num-gpus !{params.num_gpus} \
        !{params.run_partition.toString() == 'true' ? '--run-partition' : ''} \
        !{params.run_partition.toString() == 'true' && params.gpu_num_per_partition ? '--gpu-num-per-partition ' + params.gpu_num_per_partition : ''} \
        --num-streams-per-gpu !{params.num_streams_per_gpu} \
        ${interval_arg} \
        > !{sampleName}.log 2>&1 || {
            rc=$?
            # The sample log is not copied out of a failed task, so show the end of it in the task's stderr
            echo "pbrun deepsomatic failed with exit code ${rc}; last 80 lines of its log:" >&2
            echo "[debug $(date -u +%FT%TZ)] failed after ${SECONDS}s since task start" >&2
            echo "[debug] free disk now:" >&2; df -h . >&2 || true
            echo "[debug] memory now (GB):" >&2; free -g >&2 || true
            nvidia-smi --query-gpu=index,memory.used,memory.total --format=csv,noheader >&2 || true
            tail -n 80 !{sampleName}.log >&2 || true
            exit ${rc}
        }

    # Partitioned runs wrote a plain .vcf: compress it to the .vcf.gz the rest of the pipeline expects.
    if [ "${out_vcf}" = "!{sampleName}.vcf" ]; then
        test -s !{sampleName}.vcf
        if command -v bgzip >/dev/null 2>&1; then
            bgzip -f !{sampleName}.vcf
        else
            echo "[warn] bgzip not found; using gzip (the VCF will not be tabix-indexable)" >&2
            gzip -f !{sampleName}.vcf
        fi
    fi

    # Verify output. pbrun may not write a .tbi, so index it if we can, but don't fail the
    # task over a missing index (the VCF itself can take hours to produce).
    test -s !{sampleName}.vcf.gz
    if [ ! -s !{sampleName}.vcf.gz.tbi ] && command -v tabix >/dev/null 2>&1; then
        tabix -p vcf !{sampleName}.vcf.gz || true
    fi
    '''
}

// ---------------------------------------------------------------------------
// WORKFLOW
// ---------------------------------------------------------------------------

workflow {

    if (!params.deepsomatic_runs) {
        error "params.deepsomatic_runs is empty -- provide tumor/normal BAM pairs"
    }
    if (!params.ref_fasta || !params.ref_fai) {
        error "Missing required reference params: ref_fasta, ref_fai"
    }

    def n_gpus = params.num_gpus as int
    def per_part = (params.gpu_num_per_partition ?: 2) as int
    if (n_gpus < 1) error "num_gpus must be >= 1"
    // --run-partition (opt-in) needs at least 2 GPUs and num_gpus a multiple of gpu_num_per_partition (tool default 2)
    if (params.run_partition.toString() == 'true') {
        if (n_gpus < 2) error "run_partition needs num_gpus >= 2"
        if (n_gpus % per_part != 0) error "num_gpus (${n_gpus}) must be a multiple of gpu_num_per_partition (${per_part})"
    }

    ref_fasta = file(params.ref_fasta, checkIfExists: true)
    ref_fai = file(params.ref_fai, checkIfExists: true)

    runs_ch = Channel
        .fromList(params.deepsomatic_runs)
        .map { run ->
            tuple(
                run.sample_name,
                file(run.tumor_bam, checkIfExists: true),
                file(run.tumor_bam_index, checkIfExists: true),
                file(run.normal_bam, checkIfExists: true),
                file(run.normal_bam_index, checkIfExists: true)
            )
        }

    interval_file = params.interval_file ? file(params.interval_file, checkIfExists: true) : NO_FILE

    DEEPSOMATIC(
        runs_ch,
        ref_fasta,
        ref_fai,
        interval_file
    )

    // Collect VCFs
    vcf_files = DEEPSOMATIC.out.vcf
        .map { sampleName, vcf -> vcf }
        .collect()

}
