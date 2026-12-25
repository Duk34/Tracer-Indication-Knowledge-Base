# Tracers from RadiopharmaBank (http://www.radiopharmabank.com), downloaded in download.smk


rule radiopharmabank_table:
    input:
        tables=expand(
            "data/raw/radiopharmabank/{table}.csv",
            table=config["sources"]["radiopharmabank"],
        ),
        # Wrong target IDs of the source, checked by hand.
        manual="config/manual/radiopharmabank_targets.csv",
    output:
        "data/intermediate/radiopharmabank/1_tracers.csv",
    log:
        "logs/radiopharmabank/table.log",
    shell:
        "tikb radiopharmabank data/raw/radiopharmabank {output} --manual {input.manual} >{log} 2>&1"


rule radiopharmabank_genes:
    input:
        "data/intermediate/radiopharmabank/1_tracers.csv",
    output:
        "data/intermediate/radiopharmabank/2_genes.csv",
    log:
        "logs/radiopharmabank/genes.log",
    shell:
        "tikb target-genes {input} {output} >{log} 2>&1"


rule radiopharmabank_duplicates:
    input:
        "data/intermediate/radiopharmabank/2_genes.csv",
    output:
        "data/processed/radiopharmabank_tracers.csv",
    log:
        "logs/radiopharmabank/duplicates.log",
    shell:
        "tikb merge-duplicates {input} {output} >{log} 2>&1"
