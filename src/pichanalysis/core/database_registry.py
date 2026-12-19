from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum


class DatabaseState(StrEnum):
    NOT_INSTALLED = "Not installed"
    DOWNLOADING = "Downloading"
    INCOMPLETE = "Incomplete"
    READY = "Ready"
    ERROR = "Error"
    UPDATING = "Updating"
    CANCELLED = "Cancelled"


@dataclass(frozen=True)
class DatabaseSpec:
    database_id: str
    display_name: str
    organism_name: str
    organism_code: str
    taxonomy_id: str
    components: tuple[str, ...]


KEGG_HSA = DatabaseSpec(
    database_id="kegg",
    display_name="KEGG Homo sapiens",
    organism_name="Homo sapiens",
    organism_code="hsa",
    taxonomy_id="9606",
    components=("core", "entries", "kgml", "images"),
)
REACTOME_HUMAN=DatabaseSpec("reactome","Reactome — Homo sapiens","Homo sapiens","R-HSA-","9606",("core","diagrams"))
MITOCARTA_HUMAN=DatabaseSpec("mitocarta","MitoCarta3.0 — Homo sapiens","Homo sapiens","human","9606",("core",))
STRING_HUMAN=DatabaseSpec("string","STRING — Homo sapiens","Homo sapiens","human","9606",("functional","physical","proteins","aliases"))
COMPLEX_PORTAL_HUMAN=DatabaseSpec("complex_portal","Complex Portal — Homo sapiens","Homo sapiens","human","9606",("curated_complexes",))
GENE_ONTOLOGY_HUMAN=DatabaseSpec("gene_ontology","Gene Ontology — Homo sapiens","Homo sapiens","human","9606",("ontology","annotations"))
MTDNA_EVIDENCE_HUMAN=DatabaseSpec("mtdna_evidence","mtDNA Evidence — Homo sapiens","Homo sapiens","human","9606",("derived",))
HPA_HUMAN=DatabaseSpec("hpa","Human Protein Atlas — Subcellular","Homo sapiens","human","9606",("subcellular_location",))
COMPARTMENTS=DatabaseSpec("compartments","COMPARTMENTS","Selectable","multi","multi",("integrated","knowledge","experiments","textmining","predictions"))
BIOGRID=DatabaseSpec("biogrid","BioGRID","Selectable","multi","multi",("physical","genetic"))

DATABASE_REGISTRY = {item.database_id:item for item in (KEGG_HSA,REACTOME_HUMAN,MITOCARTA_HUMAN,STRING_HUMAN,COMPLEX_PORTAL_HUMAN,MTDNA_EVIDENCE_HUMAN,GENE_ONTOLOGY_HUMAN,HPA_HUMAN,COMPARTMENTS,BIOGRID)}
