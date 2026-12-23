# Tracers from Nature tables 2 + 4, enriched with PubChem, MyGene.info and RadioPharm (https://radiopharm.idrblab.cn)


rule radiopharm_parse_tables:
    input:
        table_2="data/raw/nature_tables/table_2.html",
        table_4="data/raw/nature_tables/table_4.html",
    output:
        "data/intermediate/radiopharm/1_tracers.csv",
    script:
        "../scripts/parse_nature_tables.py"


rule radiopharm_pubchem_cid:
    input:
        table="data/intermediate/radiopharm/1_tracers.csv",
        # Checked by hand; a new decision reruns this rule and the ones after it.
        manual="config/manual/cid.csv",
    output:
        table="data/intermediate/radiopharm/2_cid.csv",
        matches="data/intermediate/radiopharm/2_cid_matches.csv",
    log:
        "logs/radiopharm/pubchem_cid.log",
    shell:
        "tikb pubchem-cid {input.table} {output.table} --matches {output.matches} --manual {input.manual} >{log} 2>&1"


rule radiopharm_pubchem_sid:
    input:
        "data/intermediate/radiopharm/2_cid.csv",
    output:
        table="data/intermediate/radiopharm/3_sid.csv",
        matches="data/intermediate/radiopharm/3_sid_matches.csv",
    log:
        "logs/radiopharm/pubchem_sid.log",
    shell:
        "tikb pubchem-sid {input} {output.table} --matches {output.matches} >{log} 2>&1"


rule radiopharm_pubchem_synonyms:
    input:
        "data/intermediate/radiopharm/3_sid.csv",
    output:
        "data/intermediate/radiopharm/4_synonyms.csv",
    log:
        "logs/radiopharm/pubchem_synonyms.log",
    shell:
        "tikb pubchem-synonyms {input} {output} >{log} 2>&1"


rule radiopharm_target_ids:
    input:
        "data/intermediate/radiopharm/4_synonyms.csv",
    output:
        "data/intermediate/radiopharm/5_target_ids.csv",
    log:
        "logs/radiopharm/target_ids.log",
    shell:
        "tikb target-ids {input} {output} >{log} 2>&1"


rule radiopharm_ids:
    input:
        table="data/intermediate/radiopharm/5_target_ids.csv",
        # Checked by hand; a new decision reruns this rule and the ones after it.
        manual="config/manual/radiopharm_ids.csv",
    output:
        table="data/intermediate/radiopharm/6_radiopharm_ids.csv",
        # Hits for tracers without ID; check them and write the decision into input.manual.
        candidates="data/intermediate/radiopharm/6_radiopharm_candidates.csv",
    log:
        "logs/radiopharm/radiopharm_ids.log",
    shell:
        "tikb radiopharm-ids {input.table} {output.table} --candidates {output.candidates} --manual {input.manual} >{log} 2>&1"


rule radiopharm_data:
    input:
        "data/intermediate/radiopharm/6_radiopharm_ids.csv",
    output:
        "data/intermediate/radiopharm/7_radiopharm_data.csv",
    log:
        "logs/radiopharm/radiopharm_data.log",
    shell:
        "tikb radiopharm-data {input} {output} >{log} 2>&1"


rule radiopharm_diseases:
    input:
        "data/intermediate/radiopharm/7_radiopharm_data.csv",
    output:
        "data/processed/radiopharm_tracers.csv",
    log:
        "logs/radiopharm/radiopharm_diseases.log",
    shell:
        "tikb radiopharm-diseases {input} {output} >{log} 2>&1"
