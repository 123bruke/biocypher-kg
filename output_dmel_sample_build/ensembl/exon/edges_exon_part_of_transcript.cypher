
CALL apoc.periodic.iterate(
    "LOAD CSV WITH HEADERS FROM 'file:///ensembl/exon/edges_exon_part_of_transcript.csv' AS row FIELDTERMINATOR '|' RETURN row",
    "MATCH (source:exon {id: row.source_id})
    MATCH (target:transcript {id: row.target_id})
    CREATE (source)-[r:part_of]->(target)
    SET r += apoc.map.removeKeys(row, ['source_id', 'target_id', 'label', 'source_type', 'target_type'])",
    {batchSize:1000}
)
YIELD batches, total
RETURN batches, total;
