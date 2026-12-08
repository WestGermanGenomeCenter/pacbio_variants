import pandas as pd
configfile: "config.yaml"
samples_df = pd.read_csv("samplesheet.csv")

# Define the samples
samples = samples_df['sample'].tolist()
filenames_without_extension = [file.rstrip('.bam') for file in samples]
#print("filenames without extension:")
#print(filenames_without_extension)
def get_folder_name(samplename_with_bam): # only one sample name for each run allowed#
        only_folder_name=samplename_with_bam.split(".bam")[0]
        return (only_folder_name)

output_dir=config["output_dir"]

include:"prep.smk"
include:"phasers.smk"
include:"methylation.smk"
include:"annotation.smk"
include:"more_annotation.smk"
include:"overlap.smk"
include:"tertiary_tools.smk"
include:"te.smk"
include:"more_tools.smk"

# this is the same as the get_output_files except minus the multiqc report
def get_mqc_files():
    all=list()

    if config["use_deepvariant"]:
        all.extend(expand("{output_dir}/variants/deepvariant_{sample}/{sample}_variants.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if not config["use_deepvariant"]:
        all.extend(expand("{output_dir}/variants/bcftools_{sample}/{sample}_bcft_snps.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_kraken2"]:
        all.extend(expand("{output_dir}/kraken2/{sample}_kraken2.report", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_mitosaw"]:
        all.extend(expand("{output_dir}/variants/mitorsaw_{sample}/{sample}_mitochondiral_variants.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
    
    if config["use_sv_annotation"]:
        all.extend(expand("{output_dir}/annotated_variants/annotsv_sniffles_{sample}/{sample}_phased_SV.annotated.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/annotated_variants/annotsv_sawfish_{sample}/{sample}_genotyped.sv.annotated.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),

# P1519_pb_variants_test_new/annotated_variants/sansa_svs_cnvs_sawfish_all_smrtcells_1519_bc2068/all_smrtcells_1519_bc2068_sawfish_annotated.csv.gz
    if config["use_overlaps"]:
        all.extend(expand("{output_dir}/overlaped_variants/svs_{sample}/{sample}_sniffles_vs_sawfish/summary.json", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/overlaped_variants/snps_{sample}/overlap/summary.txt", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_paraviewer"]:
        all.extend(expand("{output_dir}/visualizations/paraviewer_{sample}/{sample}_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_snp_annotation"]:
        all.extend(expand("{output_dir}/annotated_variants/snpsift_nanocaller_{sample}/{sample}_snpsift_nanocaller_annotated.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/annotated_variants/vep_nanocaller_{sample}/{sample}_vep_nanocaller_annotated.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_cpg_tools"]:
        all.extend(expand("{output_dir}/variants/cpg_tools_{sample}/{sample}.combined.bed.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_svtopo"]:
        all.extend(expand("{output_dir}/visualizations/svtopo_{sample}/{sample}_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["rank_variants"]:
        all.extend(expand("{output_dir}/ranked_variants/{sample}/{sample}_variants_ranked_top_n.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/ranked_variants/{sample}/{sample}_svs_ranked_top_n.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),



    # option to disable all but the core workflow:
    if config["use_secondary_options"]:
        all.extend(expand("{output_dir}/variants/nanocaller_{sample}/{sample}_nanocaller.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/variants/sawfish_phased_{sample}/{sample}_genotyped.sv.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/variants/longphase_{sample}/{sample}_phased.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),
    
    if config["use_owl"]:
        all.extend(expand("{output_dir}/variants/owl_{sample}/{sample}.owl-scores.txt", sample=filenames_without_extension, output_dir=config["output_dir"])),



    # mandatory output for each run minus multiqc
    all.extend(expand("{output_dir}/variants/trgt_{sample}/{sample}.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/variants/paraphase_{sample}/{sample}_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])), 
    all.extend(expand("{output_dir}/variants/whatshap_{sample}/{sample}_phased.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/variants/sniffles_{sample}/{sample}_svs.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/qc/{sample}_fastqc.html", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/variants/hificnv_{sample}/{sample}_hificnv_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])),    
    all.extend(expand("{output_dir}/bams/{sample}_aligned.bam", sample=filenames_without_extension, output_dir=config["output_dir"])),    
    all.extend(expand("{output_dir}/mosdepth/{sample}.mosdepth.summary.txt", sample=filenames_without_extension, output_dir=config["output_dir"])),   
    return all

# P1519_pb_variants_test_new/annotated_variants/sansa_svs_cnvs_sawfish_all_smrtcells_1519_bc2068/all_smrtcells_1519_bc2068_sawfish_annotated.csv.gz
def get_output_files():
    all=list()
    if config["use_deepvariant"]:
        all.extend(expand("{output_dir}/variants/deepvariant_{sample}/{sample}_variants.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if not config["use_deepvariant"]:
        all.extend(expand("{output_dir}/variants/bcftools_{sample}/{sample}_bcft_snps.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_kraken2"]:
        all.extend(expand("{output_dir}/kraken2/{sample}_kraken2.report", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_mitosaw"]:
        all.extend(expand("{output_dir}/variants/mitorsaw_{sample}/{sample}_mitochondiral_variants.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
    if config["use_sv_annotation"]:
      #  all.extend(expand("{output_dir}/annotated_variants/sansa_svs_cnvs_sawfish_{sample}/{sample}_sawfish_annotated.tsv.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/annotated_variants/annotsv_sniffles_{sample}/{sample}_phased_SV.annotated.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/annotated_variants/annotsv_sawfish_{sample}/{sample}_genotyped.sv.annotated.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),





    if config["use_overlaps"]:
        all.extend(expand("{output_dir}/overlaped_variants/svs_{sample}/{sample}_sniffles_vs_sawfish/summary.json", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/overlaped_variants/snps_{sample}/overlap/summary.txt", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_paraviewer"]:
        all.extend(expand("{output_dir}/visualizations/paraviewer_{sample}/{sample}_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_snp_annotation"]:
        all.extend(expand("{output_dir}/annotated_variants/snpsift_nanocaller_{sample}/{sample}_snpsift_nanocaller_annotated.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/annotated_variants/vep_nanocaller_{sample}/{sample}_vep_nanocaller_annotated.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_cpg_tools"]:
        all.extend(expand("{output_dir}/variants/cpg_tools_{sample}/{sample}.combined.bed.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),


    if config["use_svtopo"]:
        all.extend(expand("{output_dir}/visualizations/svtopo_{sample}/{sample}_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])),

    if config["use_secondary_options"]:
        all.extend(expand("{output_dir}/variants/nanocaller_{sample}/{sample}_nanocaller.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/variants/sawfish_phased_{sample}/{sample}_genotyped.sv.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/variants/longphase_{sample}/{sample}_phased.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),
        all.extend(expand("{output_dir}/overlaped_variants/{sample}/{sample}_variant_overlap.pdf", sample=filenames_without_extension, output_dir=config["output_dir"])),
      #  all.extend(expand("{output_dir}/annotated_variants/steller_{sample}/{sample}_steller_te.high_confidence.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
      #  all.extend(expand("{output_dir}/annotated_variants/steller_{sample}/{sample}_steller_te.annotated.tsv", sample=filenames_without_extension, output_dir=config["output_dir"])),

    all.extend(expand("{output_dir}/variants/trgt_{sample}/{sample}.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/variants/paraphase_{sample}/{sample}_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])), 
    all.extend(expand("{output_dir}/variants/whatshap_{sample}/{sample}_phased.vcf.gz", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/variants/sniffles_{sample}/{sample}_svs.vcf", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/qc/{sample}_fastqc.html", sample=filenames_without_extension, output_dir=config["output_dir"])),
    all.extend(expand("{output_dir}/variants/hificnv_{sample}/{sample}_hificnv_done.flag", sample=filenames_without_extension, output_dir=config["output_dir"])),    
    all.extend(expand("{output_dir}/bams/{sample}_aligned.bam", sample=filenames_without_extension, output_dir=config["output_dir"])),    
    all.extend(expand("{output_dir}/mosdepth/{sample}.mosdepth.summary.txt", sample=filenames_without_extension, output_dir=config["output_dir"])),   
    all.extend(expand("{output_dir}/multiqc_report.html", output_dir=config["output_dir"])) # this line is the only difference to multiqc input, for now

    return all


rule all:
    input:
        get_output_files()

rule multiqc:
    input:
        get_mqc_files()
    output:
        mqc_report="{output_dir}/multiqc_report.html"
    conda:
        "../envs/multiqc.yaml"
    resources:
        threads=lambda wildcards, attempt: attempt * 2,
        time_hrs=lambda wildcards, attempt: attempt * 1,
        mem_gb=lambda wildcards, attempt: 4 + (attempt * 12)
    message:
        "Creating MultiQC Report..."
    params:
        dir="./{output_dir}"
    log:
        "{output_dir}/logs/Multiqc.log"
    shell:
        """
        multiqc {params.dir} --filename {output} --no-data-dir --fullnames >{log} 2>&1
        """


if not config["use_deepvariant_hpc"]:

    rule deepvariant_singularity:
        input:
            bam = "{output_dir}/bams/{sample}_aligned.bam"
        output:
            vcf  = "{output_dir}/variants/deepvariant_{sample}/{sample}_variants.vcf.gz",
            gvcf = "{output_dir}/variants/deepvariant_{sample}/{sample}_variants.gvcf.gz"
        conda:
            "../envs/deepvariant.yaml"   # only needs to provide apptainer
        log:
            "{output_dir}/logs/deepvariant_{sample}.log"
        params:
            intermediate_dir = "{output_dir}/bams/{sample}_deepvariant_workdir",
            sif = config["sif_image_deepvariant"],
            ref = config["reference"],
            checkpoint_dir = config["deepvariant_checkpoint_dir"]
        resources:
            threads = lambda wildcards, attempt: attempt * 26,
            time_hrs = lambda wildcards, attempt: attempt * 4,
            mem_gb = lambda wildcards, attempt: 36 + (attempt * 12)
        message:
            "Calling short variants for {input.bam} using DeepVariant..."
        shell:
            """
            apptainer exec {params.sif} /opt/deepvariant/bin/run_deepvariant \
                --model_type=PACBIO \
                --ref={params.ref} \
                --reads={input.bam} \
                --vcf_stats_report=true \
                --output_vcf={output.vcf} \
                --output_gvcf={output.gvcf} \
                --num_shards {resources.threads} \
                --intermediate_results_dir {params.intermediate_dir} >{log} 2>&1
            rm -rf {params.intermediate_dir} >>{log} 2>&1
            """

# make this the same as             apptainer run {params.sif_dir} /opt/deepvariant/bin/run_deepvariant --model_type=PACBIO --ref={params.ref} --reads={input.bam} --vcf_stats_report=true --output_vcf={output.vcf} --output_gvcf={output.gvcf} --num_shards {resources.threads} --intermediate_results_dir {params.intermediate_dir} >{log} 2>&1


if config["use_deepvariant_hpc"]:

    rule deepvariant_hpc:
        input:
            bam="{output_dir}/bams/{sample}_aligned.bam"
        output:
            vcf="{output_dir}/variants/deepvariant_{sample}/{sample}_variants.vcf.gz",
            gvcf="{output_dir}/variants/deepvariant_{sample}/{sample}_variants.gvcf.gz",
        conda:
            "../envs/deepvariant.yaml"
        log:
            "{output_dir}/logs/deepvariant_{sample}.log"
        params:
            intermediate_dir="{output_dir}/bams/{sample}_deepvariant_workdir",
            ref=config["reference"],
            checkpoint_dir=config["deepvariant_checkpoint_dir"],
        resources:
            threads=lambda wildcards, attempt: attempt * 16,
            time_hrs=lambda wildcards, attempt: attempt * 4,
            mem_gb=lambda wildcards, attempt: 36 + (attempt * 12)

        message:
            "Calling short variants for {input.bam} using DeepVariant (HPC)..."
        shell:
            """
            module load deepvariant/1.9.0 >{log} 2>&1
            deepvariant --model_type=PACBIO --ref={params.ref} --reads={input.bam} --vcf_stats_report=true --output_vcf={output.vcf} --output_gvcf={output.gvcf} --num_shards {resources.threads} --intermediate_results_dir {params.intermediate_dir} >{log} 2>&1
            rm -rf {params.intermediate_dir} >{log} 2>&1
            """


rule nanocaller: # output snps are already haplotaged
    input:
        reference=config["reference"], # must be fasta
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        vcf_nano="{output_dir}/variants/nanocaller_{sample}/{sample}_nanocaller.vcf.gz"
    params:
        path_out="{output_dir}/variants/nanocaller_{sample}/",
        prefix="{sample}_nanocaller",
    conda:
        "../envs/nanocaller.yaml"
    log:
        "{output_dir}/logs/nanocaller_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: 22 + (attempt * 4),
        time_hrs=lambda wildcards, attempt: attempt * 3,
        mem_gb=lambda wildcards, attempt: 48 + (attempt * 12)
    message:
        "Calling snps for {input.bam} using NanoCaller..."
    shell:
        """
        NanoCaller --bam {input.bam} --ref {input.reference} --cpu {resources.threads} --mode all --preset ccs --output {params.path_out} --prefix {params.prefix} --phase >{log} 2>&1
        tabix -f {output} 2>{log}
        """    


rule bcftools_snp:
    input:
        reference=config["reference"], # must be fasta
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        vcf_bcf="{output_dir}/variants/bcftools_{sample}/{sample}_bcft_snps_unfiltered.vcf.gz",
        gz_file="{output_dir}/variants/bcftools_{sample}/{sample}_bcft_snps.vcf.gz"
    params:
        min_qual_filter=config["bcftools_min_q_filter"],
        in_between_file="{output_dir}/variants/bcftools_{sample}/{sample}_bcft_mpileup.bcf",

    conda:
        "../envs/bcftools.yaml"
    log:
        "{output_dir}/logs/bcftools_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 12,
        time_hrs=lambda wildcards, attempt: attempt * 12,
        mem_gb=lambda wildcards, attempt: 48 + (attempt * 12)
    message:
        "Calling SNPs for {input.bam} using bcftools..."
    shell:
        """
        bcftools mpileup -O b -f {input.reference} {input.bam} --threads {resources.threads} -o {params.in_between_file} -Q {params.min_qual_filter} -q {params.min_qual_filter} >{log} 2>&1
        bcftools call -mv --threads {resources.threads} -Oz -o {output.vcf_bcf} {params.in_between_file} >{log} 2>&1
        bcftools view {output.vcf_bcf} -i 'QUAL>={params.min_qual_filter}' --threads {resources.threads} -Oz -o {output.gz_file} --write-index >{log} 2>&1
        tabix -f {output.gz_file} 2>{log}
        """    


rule mitorsaw: # mitochondrial variants, only hg38 compatible
    input:
        reference=config["reference"], # must be fasta
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        mit_vcf="{output_dir}/variants/mitorsaw_{sample}/{sample}_mitochondiral_variants.vcf.gz"
    conda:
        "../envs/mitorsaw.yaml"
    params:
        stats_json="{output_dir}/variants/mitorsaw_{sample}/{sample}_hap_stats.json",
        out_dir="{output_dir}/variants/mitorsaw_{sample}"
    log:
        "{output_dir}/logs/mitorsaw_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 2,
        time_hrs=lambda wildcards, attempt: attempt * 3,
        mem_gb=lambda wildcards, attempt: 12 + (attempt * 12)
    message:
        "Mitochondrial variant detection for {input.bam} using mitorsaw..."
    shell:
        """
        mitorsaw haplotype --reference {input.reference} --bam {input.bam} --output-vcf {output.mit_vcf} --output-hap-stats {params.stats_json} --output-debug {params.out_dir} >{log} 2>&1
        """    




rule sawfish: # svs and cnv, instead of pbsv + more does only minimal phasing information 
    input:
        reference=config["reference"], # must be fasta
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        phased_cnv_and_svs="{output_dir}/variants/sawfish_phased_{sample}/{sample}_genotyped.sv.vcf.gz" 
        #         phased_cnv_and_svs="{output_dir}/variants/sawfish_phased_{sample}/{sample}_genotyped.sv.vcf.gz", 

    params:
        output_dir="{output_dir}/variants/sawfish_{sample}",
        call_output="{output_dir}/variants/sawfish_phased_{sample}",
        file_to_rename="{output_dir}/variants/sawfish_phased_{sample}/genotyped.sv.vcf.gz" 
    conda:
        "../envs/sawfish.yaml"
    log:
        "{output_dir}/logs/sawfish_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 10,
        time_hrs=lambda wildcards, attempt: attempt * 2,
        mem_gb=lambda wildcards, attempt: 32 + (attempt * 32)
    message:
        "Calling SVs and CNVs for {input.bam} using sawfish..."
    shell:
        """
        sawfish discover --threads {resources.threads} --bam {input.bam} --ref {input.reference} --clobber --output-dir {params.output_dir} >{log} 2>&1
        sawfish joint-call --threads {resources.threads} --sample {params.output_dir} --output-dir {params.call_output} >{log} 2>&1
        rm -rf {params.output_dir} >{log} 2>&1 # no need to store in-between files
        mv {params.file_to_rename} {output} >{log} 2>&1
        tabix -f {output.phased_cnv_and_svs} 2>{log}
        """    

rule paraphase:
    input:
        reference=config["reference"], # must be fasta
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        done_flag= "{output_dir}/variants/paraphase_{sample}/{sample}_done.flag"
    params:
        prefix="{sample}_",
        dir="{output_dir}/variants/paraphase_{sample}/",
        dir_simple="{output_dir}/variants/paraphase_{sample}",
    conda:
        "../envs/paraphase.yaml"
    log:
        "{output_dir}/logs/paraphase_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 12,
        time_hrs=lambda wildcards, attempt: attempt * 2,
        mem_gb=lambda wildcards, attempt: 48 + (attempt * 12)
    message:
        "Paralog annotation of {input.bam} ..."
    shell:
        """
        paraphase -b {input.bam} -r {input.reference} -t {resources.threads} -p {params.prefix} -o {params.dir} >{log} 2>&1
        touch {output.done_flag}
        """    


rule trgt:
    input:
        reference=config["reference"],
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        vcf="{output_dir}/variants/trgt_{sample}/{sample}.vcf.gz"
        #done_flag= "{output_dir}/variants/trgt_{sample}/{sample}_done.flag"
    params:
        repeats_bed=config["repeats_file"],
        prefix="{output_dir}/variants/trgt_{sample}/{sample}"
    conda:
        "../envs/trgt.yaml"
    log:
        "{output_dir}/logs/trgt_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 12,
        time_hrs=lambda wildcards, attempt: attempt * 2,
        mem_gb=lambda wildcards, attempt: 24 + (attempt * 12)
    message:
        "Tandem repeats genotyping {input.bam} ..."
    shell:
        """
        trgt genotype --genome {input.reference} --reads {input.bam} --repeats {params.repeats_bed} --threads {resources.threads} --output-prefix {params.prefix} >{log} 2>&1
        """    

rule sniffles:
    input:
        reference=config["reference"], # must be fasta
        bam="{output_dir}/bams/{sample}_aligned.bam"
    output:
        vcf="{output_dir}/variants/sniffles_{sample}/{sample}_svs.vcf",
        gziped_file="{output_dir}/variants/sniffles_{sample}/{sample}_svs.vcf.gz"

    params:
        plot_out="{output_dir}/sniffles_{sample}/{sample}_sniffles_plots/",
        snf="{output_dir}/variants/sniffles_{sample}/{sample}_sniffles.snf",
    conda:
        "../envs/sniffles.yaml"
    log:
        "{output_dir}/logs/sniffles_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 12,
        time_hrs=lambda wildcards, attempt: attempt * 2,
        mem_gb=lambda wildcards, attempt: 48 + (attempt * 12)
    message:
        "Calling structural variants for {input.bam} using Sniffles..."
    shell:
        """
        sniffles --input {input.bam} --vcf {output.vcf} --reference {input.reference} --snf {params.snf} --allow-overwrite --threads {resources.threads} >{log} 2>&1
        # python3 -m sniffles2_plot -i {output.vcf} -o {params.plot_out} >{log} 2>&1
        bgzip -c {output.vcf} > {output.gziped_file} 2>{log}
        tabix -f {output.gziped_file}  2>{log}
        """


rule hificnv:
    input:
        bam="{output_dir}/bams/{sample}_aligned.bam",
        reference=config["reference"], # must be fasta

    output:
        flag_done="{output_dir}/variants/hificnv_{sample}/{sample}_hificnv_done.flag"
    params:
        prefix="{output_dir}/variants/hificnv_{sample}/{sample}",
        dir="{output_dir}/variants/hificnv_{sample}/"
        
    conda:
        "../envs/hificnv.yaml"
    log:
        "{output_dir}/logs/hificnv_{sample}.log"
    resources:
        threads=lambda wildcards, attempt: attempt * 10,
        time_hrs=lambda wildcards, attempt: attempt * 3,
        mem_gb=lambda wildcards, attempt: 12 + (attempt * 12)

    message:
        "Detecting CNVs in  {input.bam}..."
    shell:
        """
        rm -rf {params.dir} >{log} 2>&1
        mkdir -p {params.dir} >{log} 2>&1
        hificnv --bam {input.bam} --ref {input.reference} --threads {resources.threads} --output-prefix {params.prefix} >{log} 2>&1
        touch {output} 
        """



# todo:


# - owl for pacbio microsatellites: https://github.com/PacificBiosciences/owl?tab=readme-ov-file but only once its installable via conda
# - svtopo for sv visualisation: https://github.com/PacificBiosciences/SVTopo 
# - https://github.com/PacificBiosciences/kivvi
# - sv or snp comparison with https://github.com/PacificBiosciences/aardvark?tab=readme-ov-file 
# - sawshark to annotate sawfish svs: https://github.com/PacificBiosciences/sawshark not on conda yet
# - trgt annotation: https://github.com/PacificBiosciences/humanatee/blob/main/docs/trgt_tutorial.md#example-command not on conda yet
# - svpack for sv annotation: https://github.com/PacificBiosciences/svpack 