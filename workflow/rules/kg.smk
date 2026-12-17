# Knowledge graph: pipeline table -> CSVs for Neo4j -> graph in a local Neo4j (Docker)


rule kg_export:
    input:
        "data/processed/radiopharm_tracers.csv",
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
