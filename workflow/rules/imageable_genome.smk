# Tracers and their target genes from The Imageable Genome (Nat Commun 2023), downloaded in download.smk


rule imageable_genome_table:
    input:
        "data/raw/imageable_genome.xlsx",
    output:
        "data/intermediate/imageable_genome/1_tracers.csv",
    log:
        "logs/imageable_genome/table.log",
    shell:
        "tikb imageable-genome {input} {output} >{log} 2>&1"


rule imageable_genome_proteins:
    input:
        "data/intermediate/imageable_genome/1_tracers.csv",
    output:
        "data/intermediate/imageable_genome/2_proteins.csv",
    log:
        "logs/imageable_genome/proteins.log",
    shell:
        "tikb target-proteins {input} {output} >{log} 2>&1"


rule imageable_genome_duplicates:
    input:
        "data/intermediate/imageable_genome/2_proteins.csv",
    output:
        "data/processed/imageable_genome_tracers.csv",
    log:
        "logs/imageable_genome/duplicates.log",
    shell:
        "tikb merge-duplicates {input} {output} >{log} 2>&1"
