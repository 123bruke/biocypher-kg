
CALL apoc.periodic.iterate(
    "LOAD CSV WITH HEADERS FROM 'file:///ensembl/gene/edges_gene_transcribes_to_transcript.csv' AS row FIELDTERMINATOR '|' RETURN row",
    "MATCH (source:gene {id: row.source_id})
    MATCH (target:transcript {id: row.target_id})
    CREATE (source)-[r:transcribes_to]->(target)
    SET r += apoc.map.removeKeys(row, ['source_id', 'target_id', 'label', 'source_type', 'target_type'])",
    {batchSize:1000}
)
YIELD batches, total
RETURN batches, total;
