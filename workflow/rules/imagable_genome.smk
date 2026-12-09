rule ig_download_supplementary_data:
    output:
        "data/intermediate/Imagable_Genome/Supplementary_Data_2.csv",
    log:
        "logs/imagable_genome/download.log",
    shell:
        "python scripts/download_imagable_genome_supplementary_data.py >{log} 2>&1"


rule ig_csv_to_curation_scheme:
    input:
        "data/intermediate/Imagable_Genome/Supplementary_Data_2.csv",
    output:
        "data/intermediate/imageable_genome.csv",
    log:
        "logs/imagable_genome/to_curation_scheme.log",
    shell:
        "python scripts/imagable_genome_data_to_curation_scheme.py >{log} 2>&1"


rule ig_map_uniprot:
    input:
        "data/intermediate/imageable_genome.csv",
    output:
        "data/intermediate/imageable_genome_mapped_uniprot.csv",
    log:
        "logs/imagable_genome/map_uniprot.log",
    shell:
        "python scripts/map_target_UniProtKB_ID_and_species.py {input} {output} -m fill-missing >{log} 2>&1"


rule ig_get_radionuclides:
    input:
        "data/intermediate/imageable_genome_mapped_uniprot.csv",
    output:
        "data/intermediate/imageable_genome_mapped_radionuclides.csv",
    log:
        "logs/imagable_genome/get_radionuclides.log",
    shell:
        "python scripts/get_radionuclides_from_synonyms.py {input} {output} -m fill-missing >{log} 2>&1"


rule ig_normalize_tracer_names:
    input:
        "data/intermediate/imageable_genome_mapped_radionuclides.csv",
    output:
        "data/intermediate/imageable_genome_normalized.csv",
    log:
        "logs/imagable_genome/normalize_tracer_names.log",
    shell:
        "python scripts/normalize_tracer_names.py {input} {output} >{log} 2>&1"


rule ig_sort_rows:
    input:
        "data/intermediate/imageable_genome_normalized.csv",
    output:
        "data/intermediate/imageable_genome_sorted.csv",
    log:
        "logs/imagable_genome/sort_rows.log",
    shell:
        "python scripts/sort_rows_by_tracer_entry.py {input} {output} >{log} 2>&1"