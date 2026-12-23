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
        "python scripts/map_target_UniProtKB_ID_and_species.py {input} {output} -m fill-missing >{log} 2>&1"
