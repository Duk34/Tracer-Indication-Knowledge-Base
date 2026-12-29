# Knowledge graph: curated table -> corrections by hand (names, indications)
# -> CSVs for Neo4j -> graph in a local Neo4j (Docker)


# The input is data/processed/radiopharm_tracers.csv after curation with curagent
# (adds MONDO IDs and species). That step runs outside this workflow, so the file is in git.
rule kg_tracer_names:
    input:
        table="kg/graph/radiopharm_tracers.csv",
        # Checked by hand; a new decision reruns this rule and the ones after it.
        manual="config/manual/tracer_names.csv",
    output:
        "data/intermediate/kg/1_tracer_names.csv",
    log:
        "logs/kg/tracer_names.log",
    shell:
        "tikb tracer-names {input.table} {output} --manual {input.manual} >{log} 2>&1"


rule kg_wrong_indications:
    input:
        table=rules.kg_tracer_names.output,
        # Checked by hand; uses the tracer names from after kg_tracer_names.
        manual="config/manual/wrong_indications.csv",
    output:
        "data/intermediate/kg/2_wrong_indications.csv",
    log:
        "logs/kg/wrong_indications.log",
    shell:
        "tikb wrong-indications {input.table} {output} --manual {input.manual} >{log} 2>&1"


rule kg_export:
    input:
        rules.kg_wrong_indications.output,
    output:
        "data/kg/tracers.csv",
        "data/kg/targets.csv",
        "data/kg/indications.csv",
    log:
        "logs/kg/kg_export.log",
    shell:
        "tikb kg-export {input} data/kg >{log} 2>&1"


# Needs Docker, so it is not part of `all`. Run it with: snakemake --cores 1 kg_load
# The output lists how many nodes and relationships the graph has.
rule kg_load:
    input:
        rules.kg_export.output,
        "workflow/cypher/load.cypher",
    output:
        "data/kg/load_summary.txt",
    log:
        "logs/kg/kg_load.log",
    shell:
        "bash workflow/scripts/neo4j.sh start 2>{log} && "
        "bash workflow/scripts/neo4j.sh load data/kg >{output} 2>>{log}"
