// Build the knowledge graph from the three CSVs written by `tikb kg-export`.
// The graph is derived from the pipeline table: this file empties it and builds it again,
// so it always matches the current export, without leftovers from older runs.
//
//   (Tracer)-[:USES_MODALITY]->(Modality)
//   (Tracer)-[:TARGETS]->(Readout)-[:MAPS_TO]->(Gene)
//   (Tracer)-[:STUDIED_IN {evidence_level, year, sources}]->(Disease)

// --- 0. Start from an empty graph ---
MATCH (n) DETACH DELETE n;

// --- 1. One unique key per node label (also creates the lookup index) ---
CREATE CONSTRAINT tracer_id IF NOT EXISTS FOR (n:Tracer) REQUIRE n.tracer_id IS UNIQUE;
CREATE CONSTRAINT modality_name IF NOT EXISTS FOR (n:Modality) REQUIRE n.name IS UNIQUE;
CREATE CONSTRAINT readout_id IF NOT EXISTS FOR (n:Readout) REQUIRE n.readout_id IS UNIQUE;
CREATE CONSTRAINT gene_entrez IF NOT EXISTS FOR (n:Gene) REQUIRE n.entrez_id IS UNIQUE;
CREATE CONSTRAINT disease_id IF NOT EXISTS FOR (n:Disease) REQUIRE n.disease_id IS UNIQUE;

// --- 2. Tracer and modality (tracers.csv: one row per tracer) ---
// Empty CSV cells arrive as null, and SET with null leaves the property out.
LOAD CSV WITH HEADERS FROM 'file:///tracers.csv' AS row
MERGE (t:Tracer {tracer_id: row.tracer_id})
  SET t.radionuclide  = row.radionuclide,
      t.radiopharm_id = row.radiopharm_id,
      t.cid           = toInteger(row.cid),
      t.type          = row.type,
      t.source        = row.source
WITH t, row WHERE row.modality IS NOT NULL
MERGE (m:Modality {name: row.modality})
MERGE (t)-[:USES_MODALITY]->(m);

// --- 3. Targets (targets.csv: one row per tracer and UniProt ID) ---
// Readout = what the signal reports; for now always a protein. MAPS_TO only if the
// export could pair the protein with a gene.
LOAD CSV WITH HEADERS FROM 'file:///targets.csv' AS row
MATCH (t:Tracer {tracer_id: row.tracer_id})
MERGE (r:Readout {readout_id: row.readout_id})
  SET r.type = 'protein'
MERGE (t)-[:TARGETS]->(r)
WITH r, row WHERE row.entrez_id IS NOT NULL
MERGE (g:Gene {entrez_id: row.entrez_id})
MERGE (r)-[:MAPS_TO]->(g);

// --- 4. Diseases and evidence (indications.csv: one row per tracer and disease) ---
// disease_id is the MONDO ID, else the name in lower case. Evidence sits on the edge.
LOAD CSV WITH HEADERS FROM 'file:///indications.csv' AS row
MATCH (t:Tracer {tracer_id: row.tracer_id})
MERGE (d:Disease {disease_id: row.disease_id})
  ON CREATE SET d.name = row.name, d.mondo_id = row.mondo_id
MERGE (t)-[s:STUDIED_IN]->(d)
  SET s.evidence_level = toInteger(row.evidence_level),
      s.year           = toInteger(row.year),
      s.sources        = CASE WHEN row.sources IS NULL THEN [] ELSE split(row.sources, ';') END;

// --- 5. What was loaded: nodes per label, relationships per type ---
CALL {
  MATCH (n) RETURN labels(n)[0] AS what, count(*) AS count
  UNION ALL
  MATCH ()-[r]->() RETURN type(r) AS what, count(*) AS count
}
RETURN what, count ORDER BY what;
