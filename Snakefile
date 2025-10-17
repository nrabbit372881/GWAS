#input configs
configfile: "configs/config.json"

# ============================================================================
# Define the rule to get the sample information based on the sample ID
def sample_found_by_id(wildcards):
    for sample in config["samples"]:
        if sample["id"] == wildcards.id:
            return sample
    raise ValueError(f"Sample {wildcards.id} not found.")

# Reference genome identifier
# Define the reference genome index and fasta file paths
# These paths should match the ones defined in your config file

def get_ref_fasta(wildcards):
    return config["ref_genome_fasta"]["NS14"]


rule all:
    input:
        expand("outputs/variants/{sample}_variants_ref_is_NS14.vcf.gz.tbi", sample=config["select_sample_id"]),
        "results/mapping_summary.tsv",
        "outputs/variants/genotyped/marked_IndelsAndSNP/final_indel_ref_is_NS14_clean.vcf.gz",
        "outputs/variants/genotyped/marked_IndelsAndSNP/final_snp_ref_is_NS14_clean.vcf.gz"
        

# ============================================================================
# fastp (QC) / We can do this rule when we have others samples. 我沒有做這個
#rule fastp:
#    input:
#        fq1 = lambda wc: sample_found_by_id(wc)["fq1"],
#        fq2 = lambda wc: sample_found_by_id(wc)["fq2"]
#    output:
#        "outputs/fastp/{id}_fastp.json",
#        "outputs/fastp/{id}_fastp.html",
#        "outputs/fastp/{id}_clean.fq.gz"
#    threads: 4
#    benchmark:
#        "benchmarks/fastp/{id}.txt"
#    log:
#        "logs/fastp/{id}.log"
#    shell:
#        """
#        mkdir -p $(dirname {output})
#        docker run \
#           -v $(pwd):/local:rw \
#           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
#           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
#           -w /local \
#           -u $(id -u)\
#           --rm \
#           fastp:0.20.0 \
#           fastp \
#           -i '/local/{input.fq1}' \
#           -I '/local/{input.fq2}' \
#           -o '/local/{output[2]}' \
#           -O '/local/{output[3]}' \
#           -j '/local/{output[0]}' \
#           -h '/local/{output[1]}' \
#           -a auto \
#           --adapter_sequence_r2 auto \
#           --detect_adapter_for_pe \
#           -f 5 \
#           -F 5 \
#           --cut_front \
#           --cut_tail \
#           --n_base_limit 5 \
#           --cut_window_size 4 \
#           --cut_mean_quality 20 \
#           --length_required 75 \
#           --qualified_quality_phred 15 \
#           > {log} 2>&1
#        """

# ============================================================================
# bwa index
INDEX_EXTS = ["bwt", "ann", "amb", "pac", "sa"]
rule bwa_index:
    input:
        ref_fasta = get_ref_fasta
    output:
        expand("genome_index/{{refid}}/{{refid}}.{ext}", ext=INDEX_EXTS)
    threads: 4
    log:
        "logs/bwa_index/{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output})
        docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           bwa:r1188 \
           bwa index -p genome_index/{wildcards.refid}/{wildcards.refid} /local/{input.ref_fasta} > {log} 2>&1
        """


# ============================================================================
# bwa mem (version 0.7.17-r1188)

rule bwa_mem:
    input:
        ref_index = ancient("genome_index/{refid}"),
        fq1 = lambda wc: sample_found_by_id(wc)["fq1"],
        fq2 = lambda wc: sample_found_by_id(wc)["fq2"]
    output:
        "outputs/alignments/ref_is_{refid}/sam/{id}_map_by_{refid}.sam"
    threads: 12
    benchmark:
        "benchmarks/bwa_mem/{id}_map_by_{refid}.txt"
    log:
        "logs/bwa_mem/{id}_map_by_{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output})
        docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           bwa:r1188 \
           bash -c "bwa mem -M -t {threads} '/local/{input.ref_index}/{wildcards.refid}' '/local/{input.fq1}' '/local/{input.fq2}' > '/local/{output}' 2> {log}"
        """

# change .sam to .bam
rule sam_to_bam:
    input:
        "outputs/alignments/ref_is_{refid}/sam/{id}_map_by_{refid}.sam"
    output:
        "outputs/alignments/ref_is_{refid}/bam/{id}_map_by_{refid}.bam"
    threads: 4
    benchmark:
        "benchmarks/sam_to_bam/{id}_map_by_{refid}.txt"
    log:
        "logs/sam_to_bam/{id}_map_by_{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output})
        docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           bwa:r1188 \
           bash -c "samtools view -@ 4 -uS '/local/{input}' | samtools sort -@ 4 -o '/local/{output}'" \
           2> {log}
        """

# ============================================================================
# get bam stats(read count, mapping rate, etc.)
rule bam_stats:
    input:
        bam = "outputs/alignments/ref_is_{refid}/bam/{id}_map_by_{refid}.bam",
        ref = get_ref_fasta
    output:
        "outputs/alignments/ref_is_{refid}/bam/stats/{id}_map_by_{refid}.stats.txt"
    threads: 4
    benchmark:
        "benchmarks/bam_stats/{id}_map_by_{refid}.txt"
    log:
        "logs/bam_stats/{id}_map_by_{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk CollectAlignmentSummaryMetrics \
           -R {input.ref} \
           -I {input.bam} \
           -O {output} > {log} 2>&1
        """


# another way to get bam stats

#rule flagstat:
#    input:
#        bam = "outputs/alignments/ref_is_{refid}/bam/{id}_map_by_{refid}.bam"
#    output:
#        "outputs/alignments/ref_is_{refid}/bam/stats/samtools/{id}_map_by_{refid}.flagstat.txt"
#    log:
#        "logs/flagstat/{id}_by_{refid}.log"
#    threads: 2
#    benchmark:
#        "benchmarks/flagstat/{id}_by_{refid}.txt"
#    shell:
#        """
#        mkdir -p $(dirname {output})
#        docker run \
#           -v $(pwd):/local:rw \
#           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
#           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
#           -w /local \
#           -u $(id -u)\
#           --rm \
#           bwa:r1188 \
#        samtools flagstat {input.bam} > {output} 2> {log}
#        """


# ============================================================================
# merge bam files (mapped reads) from different samples
#check reference name is NS14 or not.
# If you use other reference genome, you need to change the reference name in the input file
rule extract_mapping_stats:
    input:
        stats="outputs/alignments/ref_is_NS14/bam/stats/{id}_map_by_NS14.stats.txt"
    output:
        tsv="results/tmp_mapping_stats/{id}.tsv"
    threads: 4
    benchmark:
        "benchmarks/extract_mapping_stats/{id}.txt"
    log:
        "logs/extract_mapping_stats/{id}.log"
    script:
        "scripts/merge_bam_stat.py"

rule merge_mapping_stats:
    input:
        expand("results/tmp_mapping_stats/{id}.tsv", id=config["select_sample_id"])
    output:
        "results/mapping_summary.tsv"
    threads: 1
    benchmark:
        "benchmarks/merge_mapping_stats.txt"
    log:
        "logs/merge_mapping_stats.log"
    shell:
        "head -n 1 {input[0]} > {output} && tail -n +2 -q {input} >> {output}"

# ============================================================================
# remove duplicated reads by picard
rule picard_mark_duplicates:
    input:
        bam = "outputs/alignments/ref_is_{refid}/bam/{id}_map_by_{refid}.bam"
    output:
        out1 = "outputs/alignments/ref_is_{refid}/bam_markdup/{id}_map_by_{refid}_markdup.bam",
        out2 = "outputs/alignments/ref_is_{refid}/bam_markdup/{id}_map_by_{refid}_markdup.metrics.txt"
    threads: 8
    resources:
        mem_mb = 20000
    benchmark:
        "benchmarks/picard_mark_duplicates/{id}_map_by_{refid}.txt"
    log:
        "logs/picard_mark_duplicates/{id}_map_by_{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           MarkDuplicates \
           -I {input.bam} \
           -O {output.out1} \
           -M {output.out2} \
           --REMOVE_DUPLICATES true \
           --CREATE_INDEX true \
           > {log} 2>&1
        """

# ============================================================================

# This rule creates a sequence dictionary for the reference genome, which is required for GATK
rule Create_Sequence_Dictionary:
    input:
        ref = get_ref_fasta
    output:
        dict = "genome_index/{refid}/{refid}.dict"
    threads: 4
    benchmark:
        "benchmarks/CreateSequenceDictionary/{refid}.txt"
    log:
        "logs/CreateSequenceDictionary/{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output.dict})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk CreateSequenceDictionary \
           -R {input.ref} \
           -O {output.dict} \
           > {log} 2>&1
        """

# This rule is used to add read groups to the BAM file, which is required for GATK processing.
# The read groups are identified by the sample ID and reference genome ID.
rule Add_Or_Replace_ReadGroups:
    input:
        bam = "outputs/alignments/ref_is_{refid}/bam_markdup/{id}_map_by_{refid}_markdup.bam"
    output:
        out1 = "outputs/alignments/ref_is_{refid}/bam_markdup/{id}_map_by_{refid}_markdup_rg.bam"

    threads: 8
    resources:
        mem_mb = 20000
    benchmark:
        "benchmarks/AddOrReplaceReadGroups/{id}_map_by_{refid}.txt"
    log:
        "logs/AddOrReplaceReadGroups/{id}_map_by_{refid}.log"
    shell:
        """
        mkdir -p $(dirname {output.out1})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           AddOrReplaceReadGroups \
           -I {input.bam} \
           -O {output.out1} \
           -RGID {wildcards.id} \
           -RGLB {wildcards.id} \
           -RGPL Illumina \
           -RGPU {wildcards.id} \
           -RGSM {wildcards.id} \
           -CREATE_INDEX true \
           -SORT_ORDER coordinate \
           > {log} 2>&1
        """

# This rule uses GATK's HaplotypeCaller to call variants from the BAM file
# The output is a VCF file containing the called variants.
rule haplotypecaller:
    input:
        bam = "outputs/alignments/ref_is_NS14/bam_markdup/{id}_map_by_{refid}_markdup_rg.bam",
        ref = "genome_index/NS14/NS14.fasta"
    output:
        vcf = "outputs/variants/{id}_variants_ref_is_{refid}.vcf.gz",
        tbi = "outputs/variants/{id}_variants_ref_is_{refid}.vcf.gz.tbi"
    threads: 8
    resources:
        mem_mb = 20000
    benchmark:
        "benchmarks/haplotypecaller/{id}_ref_is_{refid}.txt"
    log:
        "logs/haplotypecaller/{id}_ref_is_{refid}.log"
    shell:
        # -L parameter does not add, because we do not have 'chrbedfile' to call variants. So we will call variants in the whole genome.
        # I add '--create-output-variant-index true' is used to create a .tbi index file for the output VCF.
        """
        mkdir -p $(dirname {output.vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -v /home/woodydrylab/YCLlab_raw_data/Short-term/20250628_桑樹_population_genetics:/local/rawdata:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" HaplotypeCaller \
           --verbosity DEBUG \
           --sample-name {wildcards.id} \
           -R {input.ref} \
           -I {input.bam} \
           --emit-ref-confidence GVCF \
           -O {output.vcf} \
           --create-output-variant-index true \
            > {log} 2>&1
        """

# ============================================================================
# you need to check reference name is NS14 or not.
# If you use other reference genome, you need to change the reference name in the input file
# This rule combines GVCF files from multiple samples into a single GVCF file.
rule combineGVCFs: 
    input:
        gvcfs = expand("outputs/variants/{id}_variants_ref_is_NS14.vcf.gz", id=config["select_sample_id"]),
        ref = "genome_index/NS14/NS14.fasta"
    output:
        out1 = "outputs/variants/combined/combined_variants_ref_is_NS14.g.vcf.gz",
        out2 = "outputs/variants/combined/combined_variants_ref_is_NS14.g.vcf.gz.tbi"
    threads: 8
    params:
        vlist = lambda wc, input: " ".join(f"-V {gvcfs}" for gvcfs in input.gvcfs)
    resources:
        mem_mb = 20000
    benchmark:
        "benchmarks/CombineGVCFs.txt"
    log:
        "logs/CombineGVCFs.log"
    shell:
        """
        mkdir -p $(dirname {output.out1})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           CombineGVCFs \
              -R {input.ref} \
              {params.vlist} \
              -O {output.out1} \
              --create-output-variant-index true \
           > {log} 2>&1
        """

# ============================================================================
rule genotypeGVCFs:
    input:
        gvcf = "outputs/variants/combined/combined_variants_ref_is_NS14.g.vcf.gz",
        ref = "genome_index/NS14/NS14.fasta"
    output:
        vcf = "outputs/variants/genotyped/genotyped_variants_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/genotyped_variants_ref_is_NS14.vcf.gz.tbi"
    threads: 8
    resources:
        mem_mb = 20000
    benchmark:
        "benchmarks/genotypeGVCFs.txt"
    log:
        "logs/genotypeGVCFs.log"
    shell:
        """
        mkdir -p $(dirname {output.vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           GenotypeGVCFs \
              -R {input.ref} \
              -V {input.gvcf} \
              -O {output.vcf} \
              --create-output-variant-index true \
           > {log} 2>&1
        """

# ============================================================================
# These rules separate SNPs and Indels from the combined VCF file using GATK's SelectVariants tool.

rule select_snps:
    input:
        vcf = "outputs/variants/genotyped/genotyped_variants_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/genotyped_variants_ref_is_NS14.vcf.gz.tbi",
        ref = "genome_index/NS14/NS14.fasta"
    output:
        vcf = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_snps_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_snps_ref_is_NS14.vcf.gz.tbi"
    threads: 4
    resources:
        mem_mb = 16000
    benchmark:
        "benchmarks/select_snps.txt"
    log:
        "logs/select_snps.log"
    shell:
        """
        mkdir -p $(dirname {output.vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           SelectVariants \
              -R {input.ref} \
              -V {input.vcf} \
              --select-type-to-include SNP \
              -O {output.vcf} \
              --create-output-variant-index true \
           > {log} 2>&1
        """

rule select_indels:
    input:
        vcf = "outputs/variants/genotyped/genotyped_variants_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/genotyped_variants_ref_is_NS14.vcf.gz.tbi",
        ref = "genome_index/NS14/NS14.fasta"
    output:
        vcf = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_indels_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_indels_ref_is_NS14.vcf.gz.tbi"
    threads: 4
    resources:
        mem_mb = 16000
    benchmark:
        "benchmarks/select_indels.txt"
    log:
        "logs/select_indels.log"
    shell:
        """
        mkdir -p $(dirname {output.vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           SelectVariants \
              -R {input.ref} \
              -V {input.vcf} \
              --select-type-to-include INDEL \
              -O {output.vcf} \
              --create-output-variant-index true \
           > {log} 2>&1
        """
# ============================================================================
# These rules apply variant filtration to SNPs and Indels separately using GATK's VariantFiltration tool.

rule variant_filtration_snp:
    input:
        vcf = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_snps_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_snps_ref_is_NS14.vcf.gz.tbi",
        ref = "genome_index/NS14/NS14.fasta"
    output:
        vcf = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_snps_filtered_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_snps_filtered_ref_is_NS14.vcf.gz.tbi"
    threads: 4
    resources:
        mem_mb = 16000
    benchmark:
        "benchmarks/variant_filtration_snp.txt"
    log:
        "logs/variant_filtration_snp.log"
    shell:
        """
        mkdir -p $(dirname {output.vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           VariantFiltration \
              -R {input.ref} \
              -V {input.vcf} \
              --filter-name "QD2"           --filter-expression 'QD < 2.0' \
              --filter-name "FS60"          --filter-expression 'FS > 60.0' \
                --filter-name "MQ40"          --filter-expression 'MQ < 40.0' \
                --filter-name "MQRankSum-12.5" --filter-expression 'MQRankSum < -12.5' \
                --filter-name "ReadPosRankSum-8.0" --filter-expression 'ReadPosRankSum < -8.0' \
              -O {output.vcf} \
              --create-output-variant-index true \
           > {log} 2>&1
        """

rule variant_filtration_indel:
    input:
        vcf = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_indels_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/select_IndelsAndSNP/genotyped_indels_ref_is_NS14.vcf.gz.tbi",
        ref = "genome_index/NS14/NS14.fasta"
    output:
        vcf = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_indels_filtered_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_indels_filtered_ref_is_NS14.vcf.gz.tbi"
    threads: 4
    resources:
        mem_mb = 16000
    benchmark:
        "benchmarks/variant_filtration_indel.txt"
    log:
        "logs/variant_filtration_indel.log"
    shell:
        """
        mkdir -p $(dirname {output.vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           broadinstitute/gatk:4.2.2.0 \
           gatk --java-options "-Xmx{resources.mem_mb}m -XX:ParallelGCThreads={threads}" \
           VariantFiltration \
              -R {input.ref} \
              -V {input.vcf} \
              --filter-name "QD2"           --filter-expression 'QD < 2.0' \
              --filter-name "FS200"         --filter-expression 'FS > 200.0' \
              --filter-name "ReadPosRankSum-20.0" --filter-expression 'ReadPosRankSum < -20.0' \
              -O {output.vcf} \
              --create-output-variant-index true \
           > {log} 2>&1
        """

# ============================================================================
# Update the final output of the workflow to include the filtered VCF files for SNPs and Indels
rule clean_snp:
    input:
        vcf = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_snps_filtered_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_snps_filtered_ref_is_NS14.vcf.gz.tbi"
    output:
        clean_vcf = "outputs/variants/genotyped/marked_IndelsAndSNP/final_snp_ref_is_NS14_clean.vcf.gz",
        clean_tbi = "outputs/variants/genotyped/marked_IndelsAndSNP/final_snp_ref_is_NS14_clean.vcf.gz.tbi"
    threads: 4
    benchmark:
        "benchmarks/clean_snp.txt"
    log:
        "logs/clean_snp.log"
    shell:
        """
        mkdir -p $(dirname {output.clean_vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           staphb/bcftools:1.22 \
           bash -lc '(
           bcftools view -f PASS {input.vcf} -Oz -o {output.clean_vcf} \
           && bcftools index -t {output.clean_vcf} 
           ) > {log} 2>&1'
        """

rule clean_indel:
    input:
        vcf = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_indels_filtered_ref_is_NS14.vcf.gz",
        tbi = "outputs/variants/genotyped/marked_IndelsAndSNP/genotyped_indels_filtered_ref_is_NS14.vcf.gz.tbi"
    output:
        clean_vcf = "outputs/variants/genotyped/marked_IndelsAndSNP/final_indel_ref_is_NS14_clean.vcf.gz",
        clean_tbi = "outputs/variants/genotyped/marked_IndelsAndSNP/final_indel_ref_is_NS14_clean.vcf.gz.tbi"
    threads: 4
    benchmark:
        "benchmarks/clean_indel.txt"
    log:
        "logs/clean_indel.log"
    shell:
        """
        mkdir -p $(dirname {output.clean_vcf})
         docker run \
           -v $(pwd):/local:rw \
           -v /home/woodydrylab/HDD/GenomicsData:/local/GenomicsData:ro \
           -w /local \
           -u $(id -u)\
           --rm \
           staphb/bcftools:1.22 \
           bash -lc '(
           bcftools view -f PASS {input.vcf} -Oz -o {output.clean_vcf} \
           && bcftools index -t {output.clean_vcf} 
           ) > {log} 2>&1'
        """

# ============================================================================
# annovar: do by yourself
# You can use the final VCF files for SNPs and Indels for annotation with ANNOVAR.
# The command below is an example of how to run ANNOVAR for annotation.
# You need to adjust the paths and parameters according to your setup and requirements.
# Example command:
