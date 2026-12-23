# Tracers and their target genes from The Imageable Genome (Nat Commun 2023), downloaded in download.smk


rule imageable_genome_table:
    input:
        "data/raw/imageable_genome.xlsx",
    output:
        "data/intermediate/imageable_genome.csv",
    log:
        "logs/imageable_genome/to_curation_scheme.log",
    shell:
        "python scripts/imagable_genome_data_to_curation_scheme.py {input} {output} >{log} 2>&1"


rule imageable_genome_map_uniprot:
    input:
        "data/intermediate/imageable_genome.csv",
    output:
        "data/intermediate/imageable_genome_mapped_uniprot.csv",
    log:
        "logs/imageable_genome/map_uniprot.log",
    shell:
        "python scripts/map_target_UniProtKB_ID_and_species.py {input} {output} -m fill-missing >{log} 2>&1"


rule imageable_genome_get_radionuclides:
    input:
        "data/intermediate/imageable_genome_mapped_uniprot.csv",
    output:
        "data/intermediate/imageable_genome_mapped_radionuclides.csv",
    log:
        "logs/imageable_genome/get_radionuclides.log",
    shell:
        "python scripts/get_radionuclides_from_synonyms.py {input} {output} -m fill-missing >{log} 2>&1"


rule imageable_genome_normalize_tracer_names:
    input:
        "data/intermediate/imageable_genome_mapped_radionuclides.csv",
    output:
        "data/intermediate/imageable_genome_normalized.csv",
    log:
        "logs/imageable_genome/normalize_tracer_names.log",
    shell:
        "python scripts/normalize_tracer_names.py {input} {output} >{log} 2>&1"


rule imageable_genome_sort_rows:
    input:
        "data/intermediate/imageable_genome_normalized.csv",
    output:
        "data/intermediate/imageable_genome_sorted.csv",
    log:
        "logs/imageable_genome/sort_rows.log",
    shell:
        "python scripts/sort_rows_by_tracer_entry.py {input} {output} >{log} 2>&1"
