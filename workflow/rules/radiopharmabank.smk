rule rpb_download_csvs:
    output:
        "data/intermediate/radiopharma_general_information_of_TRP.csv",
        "data/intermediate/radiopharma_reference_information_of_TRP.csv",
        "data/intermediate/radiopharma_general_information_of_target.csv",
        "data/intermediate/radiopharma_general_information_of_radionuclide.csv",
        "data/intermediate/radiopharma_general_information_of_ligand.csv",
        "data/intermediate/radiopharma_biological_activity_of_clinical_trail.csv",
    log:
        "logs/radiopharmabank/download_csvs.log",
    shell:
        "bash scripts/download_radiopharma.sh >{log} 2>&1"


rule rpb_from_downloaded_csvs:
    input:
        "data/intermediate/radiopharma_general_information_of_TRP.csv",
        "data/intermediate/radiopharma_reference_information_of_TRP.csv",
        "data/intermediate/radiopharma_general_information_of_target.csv",
        "data/intermediate/radiopharma_general_information_of_radionuclide.csv",
        "data/intermediate/radiopharma_general_information_of_ligand.csv",
        "data/intermediate/radiopharma_biological_activity_of_clinical_trail.csv",
    output:
        "data/intermediate/radiopharma_tracers_from_downloaded_csvs.csv",
    log:
        "logs/radiopharmabank/from_downloaded_csvs.log",
    shell:
        "python scripts/csv_from_downloaded_radiopharma_csvs.py >{log} 2>&1"


rule rpb_map_genes_species:
    input:
        "data/intermediate/radiopharma_tracers_from_downloaded_csvs.csv",
    output:
        "data/intermediate/radiopharma_tracers_mapped_genes_species.csv",
    log:
        "logs/radiopharmabank/map_genes_species.log",
    shell:
        "python scripts/map_target_genes_and_species.py {input} {output} -m fill-missing >{log} 2>&1"


rule rpb_normalize_tracer_names:
    input:
        "data/intermediate/radiopharma_tracers_mapped_genes_species.csv",
    output:
        "data/intermediate/radiopharma_tracers_normalized.csv",
    log:
        "logs/radiopharmabank/normalize_tracer_names.log",
    shell:
        "python scripts/normalize_tracer_names.py {input} {output} >{log} 2>&1"


rule rpb_sort_rows:
    input:
        "data/intermediate/radiopharma_tracers_normalized.csv",
    output:
        "data/intermediate/radiopharma_tracers_sorted.csv",
    log:
        "logs/radiopharmabank/sort_rows.log",
    shell:
        "python scripts/sort_rows_by_tracer_entry.py {input} {output} >{log} 2>&1"