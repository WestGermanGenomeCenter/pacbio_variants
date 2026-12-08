import os
from snakemake.exceptions import WorkflowError

if config.get("use_owl") and not os.path.exists(config.get("owl_markers", "")):
    raise WorkflowError("config 'owl_markers' is missing or not downloaded.\n"
                        "Run: bash data/get_extra_annotation_data.sh")


rule owl:
    """Microsatellite instability (MSI) profiling and scoring with Owl."""
    input:
        # Owl needs a phased (haplotagged) BAM, otherwise MSI is falsely elevated
        bam = "{output_dir}/variants/longphase_{sample}/{sample}_aligned_haplotaged.bam"
              if config["use_secondary_options"] else
              "{output_dir}/variants/whatshap_{sample}/{sample}_haplotaged.bam",
        markers = config.get("owl_markers", [])
    output:
        profile = "{output_dir}/variants/owl_{sample}/{sample}.owl-profile.txt",
        scores = "{output_dir}/variants/owl_{sample}/{sample}.owl-scores.txt",
        motifs = "{output_dir}/variants/owl_{sample}/{sample}.owl-motif-counts.txt"
    ...  # params, conda, log, resources, message, shell unchanged

