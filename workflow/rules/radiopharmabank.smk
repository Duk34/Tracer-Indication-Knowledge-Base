# Tracers from RadiopharmaBank (http://www.radiopharmabank.com), downloaded in download.smk


rule radiopharmabank_table:
    input:
        expand(
            "data/raw/radiopharmabank/{table}.csv",
            table=config["sources"]["radiopharmabank"],
        ),
    output:
        "data/intermediate/radiopharmabank/1_tracers.csv",
    log:
        "logs/radiopharmabank/table.log",
    shell:
        "tikb radiopharmabank data/raw/radiopharmabank {output} >{log} 2>&1"


rule radiopharmabank_genes:
    input:
        "data/intermediate/radiopharmabank/1_tracers.csv",
    output:
        "data/intermediate/radiopharmabank/2_genes.csv",
    log:
        "logs/radiopharmabank/genes.log",
    shell:
        "python scripts/map_target_genes_and_species.py {input} {output} -m fill-missing >{log} 2>&1"
