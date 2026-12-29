// Example queries for the knowledge graph.
// Run all: bash workflow/scripts/neo4j.sh queries
// Or paste one at a time into Neo4j Browser (http://localhost:7474).

// Q1. What is in the graph? Nodes per label.
MATCH (n)
RETURN labels(n)[0] AS label, count(*) AS nodes
ORDER BY label;

// Q2. Which diseases have the most tracers?
MATCH (d:Disease)<-[:STUDIED_IN]-(t:Tracer)
RETURN d.disease_id AS disease_id, d.name AS disease, count(t) AS tracers
ORDER BY tracers DESC, disease
LIMIT 10;

// Q3. Input for Aim 3 (interactome): which genes are imaged in each disease?
MATCH (d:Disease)<-[:STUDIED_IN]-(:Tracer)-[:TARGETS]->(:Readout)-[:MAPS_TO]->(g:Gene)
WITH d, g ORDER BY g.entrez_id
RETURN d.disease_id AS disease_id, d.name AS disease, collect(DISTINCT g.entrez_id) AS genes
ORDER BY size(genes) DESC, disease;

// Q4. Which targets are shared by several tracers?
MATCH (r:Readout)<-[:TARGETS]-(t:Tracer)
WITH r, t ORDER BY t.tracer_id
WITH r, collect(t.tracer_id) AS tracers
WHERE size(tracers) > 1
RETURN r.readout_id AS readout, size(tracers) AS count, tracers
ORDER BY count DESC, readout;

// Q5. Which indications are approved (evidence level 4)?
// Empty sources: only RadioPharm says so, there is no label or study to check it against.
MATCH (t:Tracer)-[s:STUDIED_IN {evidence_level: 4}]->(d:Disease)
RETURN t.tracer_id AS tracer, d.name AS disease, s.year AS year, s.sources AS sources
ORDER BY tracer, disease;

// Q6. Quality check: tracers without a disease.
MATCH (t:Tracer)
WHERE NOT (t)-[:STUDIED_IN]->()
RETURN t.tracer_id AS tracer_without_disease
ORDER BY tracer_without_disease;

// Q7. Quality check: readouts without a gene, and the tracers that target them.
MATCH (r:Readout)<-[:TARGETS]-(t:Tracer)
WHERE NOT (r)-[:MAPS_TO]->()
RETURN r.readout_id AS readout_without_gene, collect(t.tracer_id) AS tracers
ORDER BY readout_without_gene;


// --- Paths for the figures -------------------------------------------------
// These four return paths, which Neo4j Browser draws as a graph instead of a table.
// The queries above return values and stay tables.

// Q8. One target across the graph: PSMA (Q04609), its gene and all tracers that image it.
MATCH path = (:Gene)<-[:MAPS_TO]-(:Readout {readout_id: 'uniprot:Q04609'})<-[:TARGETS]-(:Tracer)-[:STUDIED_IN]->(:Disease)
RETURN path;

// Q9. One disease top to bottom: which tracers image Alzheimer's disease, through which targets and genes?
MATCH path = (:Disease {disease_id: 'MONDO:0004975'})<-[:STUDIED_IN]-(:Tracer)-[:TARGETS]->(:Readout)-[:MAPS_TO]->(:Gene)
RETURN path;

// Q10. Two diseases joined by their targets: Alzheimer's disease and Parkinson disease
// share five readouts (amyloid, tau, TSPO, alpha-synuclein, SV2A).
MATCH path = (:Disease {disease_id: 'MONDO:0004975'})<-[:STUDIED_IN]-(:Tracer)-[:TARGETS]->(:Readout)
             <-[:TARGETS]-(:Tracer)-[:STUDIED_IN]->(:Disease {disease_id: 'MONDO:0005180'})
RETURN path;

// Q11. Starting point for Aim 3: diseases that another tracer with the same target was studied in.
// Example [68Ga]Ga-FAPI-04 (FAP). Such a pair is a candidate, not evidence: the shared target
// says the tracer could image the disease, it does not say that anyone has shown it.
MATCH path = (:Tracer {tracer_id: '[68Ga]Ga-FAPI-04'})-[:TARGETS]->(:Readout)
             <-[:TARGETS]-(:Tracer)-[:STUDIED_IN]->(d:Disease)
WHERE NOT (:Tracer {tracer_id: '[68Ga]Ga-FAPI-04'})-[:STUDIED_IN]->(d)
RETURN path;
