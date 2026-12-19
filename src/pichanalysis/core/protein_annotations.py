from __future__ import annotations

import json
import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable
from urllib.parse import quote

import pandas as pd

from .database_registry import DatabaseState
from .protein_explorer import BiologicalIdentity, SearchHit


@dataclass
class AnnotationResult:
    section: str
    state: str
    tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    provenance: list[dict[str, Any]] = field(default_factory=list)
    limitations: list[str] = field(default_factory=list)


def _frame(rows) -> pd.DataFrame:
    return rows.copy() if isinstance(rows, pd.DataFrame) else pd.DataFrame(rows or [])


def _ids(identity, name): return identity.identifiers.get(name, ())


def _manifest(source, database) -> dict:
    manifest = database.manifest() if hasattr(database, "manifest") else {}
    snapshot = database.active_snapshot() if hasattr(database, "active_snapshot") else None
    return {"source": source, "version": manifest.get("version") or manifest.get("release_version") or
            manifest.get("ontology_version") or manifest.get("string_version") or manifest.get("release_date") or "Unknown",
            "snapshot": manifest.get("snapshot_id") or (snapshot.name if snapshot else "Unknown"),
            "taxonomy_id": manifest.get("taxonomy_id") or manifest.get("tax_id") or "Unknown",
            "organism": manifest.get("organism") or manifest.get("organism_name") or "Unknown",
            "license": manifest.get("license") or manifest.get("data_license") or "Unknown",
            "source_urls": manifest.get("source_urls") or manifest.get("source") or {},
            "current_database": True}


class ProteinAnnotationService:
    """Independent, read-only single-entity queries against installed databases."""

    SECTIONS = ("Localization", "Biological Functions", "Pathways", "Domains", "Complexes",
                "Interactions", "mtDNA Evidence", "External Resources")

    def __init__(self, project, manager): self.project, self.manager = project, manager

    def query(self, section: str, identity: BiologicalIdentity) -> AnnotationResult:
        method = {"Localization": self.localization, "Biological Functions": self.functions,
            "Pathways": self.pathways, "Domains": self.domains, "Complexes": self.complexes,
            "Interactions": self.interactions, "mtDNA Evidence": self.mtdna,
            "External Resources": self.external_resources}.get(section)
        if not method: return AnnotationResult(section, "Information unavailable")
        try:
            result=method(identity)
            identifiers={key:list(values) for key,values in identity.identifiers.items()}
            for item in result.provenance:
                item.setdefault("queried_identifiers",identifiers);item.setdefault("original_identifiers",list(identity.identifiers.get("original_id",())))
                item.setdefault("mapping_relation","Exact persisted identifier; no cross-granularity transfer")
                item.setdefault("biological_granularity",identity.entity_type);item.setdefault("entity_taxonomy_id",identity.tax_id)
            return result
        except Exception as error:
            return AnnotationResult(section, f"Query error: {error}")

    def search_external(self, query: str, tax_id: str = "") -> list[SearchHit]:
        """Indexed exact lookup only; never scans or downloads an installed database."""
        candidates=[]
        def add(source, entity_type, column, value, organism_tax, state="Identity found in installed database"):
            if tax_id and organism_tax and str(tax_id)!=str(organism_tax):return
            item=BiologicalIdentity("|".join((str(organism_tax),entity_type,str(value).casefold(),source.casefold())),
                entity_type,state,str(organism_tax),"","","External entity",{column:(str(value),)},source)
            candidates.append(SearchHit(item,"Exact",column,str(value),False))
        mt=self.manager.mtdna_evidence
        if mt.is_ready():
            for row in mt.search_entities(query).to_dict("records"):
                value=row.get("gene_symbol") or row.get("ncbi_gene_id")
                if value:add("mtDNA Evidence", "gene", "gene_symbol" if row.get("gene_symbol") else "ncbi_gene_id",value,"9606")
        string=self.manager.string
        if string.is_ready():
            mapping=string.lookup_alias(query)
            for value in mapping.get("candidate_string_ids",[]):add("STRING local index","protein","string_protein_id",value,"9606",mapping.get("mapping_status","mapped"))
        for source,db,column,kind in (("Human Protein Atlas",self.manager.hpa,"ensembl_gene_id","gene"),("COMPARTMENTS",self.manager.compartments,"original_id","gene")):
            if db.state()==DatabaseState.READY and db.query(query):
                add(source,kind,column,query,db.manifest().get("taxonomy_id",""))
        bio=self.manager.biogrid
        if bio.state()==DatabaseState.READY and bio.query(query,taxonomy_id=tax_id or None):add("BioGRID local index","unresolved","original_id",query,tax_id)
        unique={hit.identity.key:hit for hit in candidates}
        return list(unique.values())

    @staticmethod
    def _compatible(identity, manifest):
        tax = str(manifest.get("taxonomy_id") or manifest.get("tax_id") or "")
        return not tax or not identity.tax_id or tax == identity.tax_id

    def _go(self, identity, aspects) -> AnnotationResult:
        db = self.manager.gene_ontology; manifest = db.manifest()
        if not db.is_ready(): return AnnotationResult("Gene Ontology", "Database not installed")
        if not self._compatible(identity, manifest): return AnnotationResult("Gene Ontology", "Database incompatible with entity organism")
        clauses, values = [], []
        lookups=[("db_object_id",_ids(identity,"uniprot_accession"))]
        if not _ids(identity,"uniprot_accession"):lookups.append(("gene_symbol",_ids(identity,"gene_symbol")))
        for column, ids in lookups:
            for value in ids: clauses.append(f"a.{column}=?"); values.append(value)
        if not clauses: return AnnotationResult("Gene Ontology", "Entity not mapped to a supported GO identifier")
        holders = ",".join("?" * len(aspects)); values.extend(aspects)
        sql = ("SELECT a.*,t.name AS term_name,t.namespace FROM annotations a LEFT JOIN terms t ON t.go_id=a.go_id "
               f"WHERE ({' OR '.join(clauses)}) AND a.aspect IN ({holders}) ORDER BY a.aspect,a.go_id")
        rows = db._query(sql, values)
        return AnnotationResult("Gene Ontology", "Query completed with no records" if rows.empty else "Available",
            {"GO annotations": rows}, [_manifest("Gene Ontology", db)],
            ["Negative qualifiers are preserved and are not presented as positive annotations."])

    def localization(self, identity):
        tables, provenance, states, limitations = {}, [], [], ["No annotation is not evidence of biological absence.",
            "Scores from different sources or COMPARTMENTS channels are not combined."]
        mito = self.manager.mitocarta; manifest = mito.manifest()
        if not mito.is_ready(): states.append("MitoCarta: database not installed")
        elif not self._compatible(identity, manifest): states.append("MitoCarta: incompatible organism")
        else:
            genes = pd.read_csv(mito.genes_path(), dtype=str, keep_default_na=False)
            mask = pd.Series(False, index=genes.index)
            for column, ids in (("gene_symbol", _ids(identity,"gene_symbol")),("ncbi_gene_id",_ids(identity,"ncbi_gene_id")),("uniprot_accession",_ids(identity,"uniprot_accession"))):
                if column in genes:
                    for value in ids: mask |= genes[column].str.split(";").apply(lambda parts: value in parts)
            rows = genes.loc[mask].copy()
            if not rows.empty:rows["annotation_granularity"]="gene"
            tables["MitoCarta"] = rows; provenance.append(_manifest("MitoCarta", mito))
            states.append("MitoCarta: no records" if rows.empty else "MitoCarta: available")
            sub = mito.subcompartment_membership_path()
            if sub and sub.is_file() and _ids(identity,"gene_symbol"):
                frame=pd.read_csv(sub,dtype=str,keep_default_na=False); tables["MitoCarta subcompartments"]=frame[frame.gene_symbol.isin(_ids(identity,"gene_symbol"))]
        for label, db, ids in (("Human Protein Atlas",self.manager.hpa,_ids(identity,"ensembl_gene_id")+_ids(identity,"ensembl_gene_ids")),
                               ("COMPARTMENTS",self.manager.compartments,_ids(identity,"ncbi_gene_id")+_ids(identity,"gene_symbol"))):
            if db.state()!=DatabaseState.READY: states.append(f"{label}: database not installed"); continue
            m=db.manifest(); provenance.append(_manifest(label,db))
            if not self._compatible(identity,m): states.append(f"{label}: incompatible organism"); continue
            records=[]
            for identifier in ids: records.extend(db.query(identifier))
            tables[label]=_frame(records).drop_duplicates() if records else pd.DataFrame()
            if not tables[label].empty:tables[label]["annotation_granularity"]="gene"
            states.append(f"{label}: no records" if not records else f"{label}: available")
        go=self._go(identity,("C",)); tables.update(go.tables); provenance.extend(go.provenance); states.append("GO CC: "+go.state)
        return AnnotationResult("Localization"," | ".join(states),tables,provenance,limitations)

    def functions(self, identity):
        result=self._go(identity,("P","F")); result.section="Biological Functions"; return result

    def pathways(self, identity):
        tables, provenance, states = {}, [], []
        # KEGG normalized tables are queried directly; no enrichment is run.
        snapshot=self.manager.active_snapshot(); manifest=self.manager.manifest()
        if not snapshot: states.append("KEGG: database not installed")
        elif not self._compatible(identity,manifest): states.append("KEGG: incompatible organism")
        else:
            genes=set(_ids(identity,"ncbi_gene_id")); accessions=set(_ids(identity,"uniprot_accession")); links=[]
            for filename, wanted in (("ncbi_geneid_to_kegg.tsv",genes),("uniprot_to_kegg.tsv",accessions)):
                path=snapshot/"tables"/filename
                if path.is_file() and wanted:
                    frame=pd.read_csv(path,sep="\t",dtype=str,keep_default_na=False); links.append(frame[frame.iloc[:,0].isin(wanted)])
            mapped=pd.concat(links,ignore_index=True) if links else pd.DataFrame()
            membership=pd.read_csv(snapshot/"tables/gene_to_pathway.tsv",sep="\t",dtype=str,keep_default_na=False) if (snapshot/"tables/gene_to_pathway.tsv").is_file() else pd.DataFrame()
            if not mapped.empty and not membership.empty:
                keys={str(value).split(":")[-1] for value in mapped["kegg_gene_id"]}; membership=membership[membership.iloc[:,0].isin(keys)]
                pathways=snapshot/"tables/pathways.tsv"
                if pathways.is_file() and not membership.empty:
                    membership=membership.merge(pd.read_csv(pathways,sep="\t",dtype=str,keep_default_na=False),on="pathway_id",how="left")
            tables["KEGG"]=membership; provenance.append(_manifest("KEGG",self.manager)); states.append("KEGG: no records" if membership.empty else "KEGG: available")
        react=self.manager.reactome; rm=react.manifest()
        if not react.is_core_ready(): states.append("Reactome: database not installed")
        elif not self._compatible(identity,rm): states.append("Reactome: incompatible organism")
        else:
            records=[]
            for filename, ids in (("UniProt2Reactome.txt",_ids(identity,"uniprot_accession")),("NCBI2Reactome.txt",_ids(identity,"ncbi_gene_id"))):
                path=react.core_paths().get(filename)
                if path and path.is_file():
                    with path.open(encoding="utf-8") as stream:
                      for line in stream:
                        fields=line.split("\t")
                        if fields and fields[0] in ids: records.append(fields)
            tables["Reactome"]=pd.DataFrame(records); provenance.append(_manifest("Reactome",react)); states.append("Reactome: no records" if not records else "Reactome: available")
        mito=self.manager.mitocarta
        if mito.is_ready() and _ids(identity,"gene_symbol"):
            membership=pd.read_csv(mito.pathway_membership_path(),dtype=str,keep_default_na=False)
            rows=membership[membership.gene_symbol.isin(_ids(identity,"gene_symbol"))].copy()
            if not rows.empty:rows["annotation_granularity"]="gene"
            tables["MitoPathways"]=rows
            provenance.append(_manifest("MitoPathways",mito)); states.append("MitoPathways: no records" if rows.empty else "MitoPathways: available")
        else: states.append("MitoPathways: database not installed or entity not mapped")
        return AnnotationResult("Pathways"," | ".join(states),tables,provenance,["Pathway membership does not imply activation or inhibition."])

    def domains(self, identity):
        db=self.manager.interpro
        if not db.is_annotation_set_ready(self.project.root): return AnnotationResult("Domains","No validated project annotation set is available")
        loaded=db.load_annotation_set(self.project.root); tables={}
        for accession in _ids(identity,"uniprot_accession"):
            tables.setdefault("InterPro memberships",[]); tables["InterPro memberships"].append(db.find_interpro_memberships(self.project.root,accession))
            tables.setdefault("InterPro locations",[]); tables["InterPro locations"].append(db.find_interpro_locations(self.project.root,accession))
            tables.setdefault("Pfam memberships",[]); tables["Pfam memberships"].append(db.find_pfam_memberships(self.project.root,accession))
            tables.setdefault("Pfam locations",[]); tables["Pfam locations"].append(db.find_pfam_locations(self.project.root,accession))
        tables={name:pd.concat(frames,ignore_index=True) if frames else pd.DataFrame() for name,frames in tables.items()}
        provenance=[{"source":"InterPro/Pfam","version":loaded.manifest.get("interpro_release","Unknown"),"snapshot":loaded.manifest.get("annotation_set_id","Unknown"),"current_database":True}]
        return AnnotationResult("Domains","Query completed with no records" if not any(not x.empty for x in tables.values()) else "Available",tables,provenance,["Coordinates remain specific to the annotated sequence or isoform."])

    def complexes(self, identity):
        db=self.manager.complex_portal
        if not db.is_ready(): return AnnotationResult("Complexes","Database not installed")
        if identity.entity_type=="isoform":
            return AnnotationResult("Complexes","No isoform-specific query was performed",{},[_manifest("Complex Portal",db)],
                ["Canonical-protein complex membership is not transferred to an isoform without explicit evidence."])
        rows=[]
        for accession in _ids(identity,"uniprot_accession"): rows.extend(db.get_complexes_for_uniprot(accession))
        complexes=_frame(rows).drop_duplicates() if rows else pd.DataFrame(); participants=[]; proteins=[]; nested=[]
        for cid in complexes.get("complex_id",[]):
            participants.extend(db.get_direct_participants(cid));proteins.extend(db.get_proteins_for_complex(cid));nested.extend(db.get_nested_complexes(cid))
        return AnnotationResult("Complexes","Query completed with no records" if complexes.empty else "Available",
            {"Complexes":complexes,"Documented participants":_frame(participants),"Protein participants":_frame(proteins),"Subcomplexes":_frame(nested)},[_manifest("Complex Portal",db)],
            ["Co-detection of participants is not evidence of complex assembly or activity."])

    def interactions(self, identity):
        tables,provenance,states={},[],[]; string=self.manager.string
        if not string.is_ready(): states.append("STRING: database not installed")
        elif identity.tax_id and identity.tax_id!="9606": states.append("STRING: incompatible organism")
        else:
            mappings=[]; functional=[]; physical=[]
            for accession in _ids(identity,"uniprot_accession"):
                mapping=string.lookup_uniprot(accession); mappings.append(mapping)
                if mapping["mapping_status"]=="mapped_unique":
                    sid=mapping["candidate_string_ids"][0]
                    def neighbors(kind):
                        enriched=[]
                        for edge in string.get_neighbors(sid,kind):
                            other=edge["protein_b"] if edge["protein_a"]==sid else edge["protein_a"]
                            enriched.append({**edge,"query_string_id":sid,"string_protein_id":other,**(string.get_protein(other) or {})})
                        return enriched
                    functional.extend(neighbors("functional"));physical.extend(neighbors("physical"))
            tables.update({"STRING mapping":_frame(mappings),"STRING functional":_frame(functional),"STRING physical":_frame(physical)})
            provenance.append(_manifest("STRING",string)); states.append("STRING: no records" if not functional and not physical else "STRING: available")
        bio=self.manager.biogrid
        if bio.state()!=DatabaseState.READY: states.append("BioGRID: database not installed")
        else:
            records=[]
            for kind in ("uniprot_accession","gene_symbol","ncbi_gene_id"):
                for value in _ids(identity,kind):
                    for record in bio.query(value,taxonomy_id=identity.tax_id or None):
                        side="a" if value in {record.get(name,"") for name in ("biogrid_a","entrez_a","symbol_a","swissprot_a","trembl_a","refseq_a")} else "b"
                        other="b" if side=="a" else "a"
                        records.append({**record,"query_identifier":value,
                            "interactor_biogrid_id":record.get("biogrid_"+other,""),
                            "interactor_gene_symbol":record.get("symbol_"+other,""),
                            "interactor_uniprot_accession":record.get("swissprot_"+other,"") or record.get("trembl_"+other,""),
                            "interactor_tax_id":record.get("tax_id_"+other,"")})
            tables["BioGRID evidence"]=_frame(records).drop_duplicates() if records else pd.DataFrame(); provenance.append(_manifest("BioGRID",bio)); states.append("BioGRID: no records" if not records else "BioGRID: available")
        return AnnotationResult("Interactions"," | ".join(states),tables,provenance,["STRING functional associations are not presented as physical interactions.","Scores from STRING and BioGRID are never combined."])

    def mtdna(self, identity):
        db=self.manager.mtdna_evidence
        if not db.is_ready(): return AnnotationResult("mtDNA Evidence","Database not installed")
        entities=[]
        for gene in _ids(identity,"gene_symbol")+_ids(identity,"ncbi_gene_id"): entities.append(db.lookup_gene(gene))
        for accession in _ids(identity,"uniprot_accession"): entities.append(db.lookup_uniprot(accession)["entities"])
        entities=pd.concat(entities,ignore_index=True).drop_duplicates() if entities else pd.DataFrame(); evidence=[]; categories=[]
        for key in entities.get("entity_key",[]): evidence.append(db.get_evidence_for_entity(key)); categories.append(db.get_categories_for_entity(key))
        tables={"Entities":entities,"Evidence":pd.concat(evidence,ignore_index=True) if evidence else pd.DataFrame(),"Methodological categories":pd.concat(categories,ignore_index=True) if categories else pd.DataFrame()}
        return AnnotationResult("mtDNA Evidence","Query completed with no records" if entities.empty else "Available",tables,[_manifest("mtDNA Evidence",db)],
            ["Indirect, computational, localization and direct mtDNA evidence remain distinct."])

    def external_resources(self, identity):
        rows=[]
        def add(source,values,builder):
            for value in values: rows.append({"source":source,"identifier":value,"url":builder(quote(value,safe=':-'))})
        add("UniProt",_ids(identity,"uniprot_accession"),lambda x:f"https://www.uniprot.org/uniprotkb/{x}/entry")
        add("NCBI Gene",_ids(identity,"ncbi_gene_id"),lambda x:f"https://www.ncbi.nlm.nih.gov/gene/{x}")
        add("Ensembl",_ids(identity,"ensembl_gene_id")+_ids(identity,"ensembl_gene_ids"),lambda x:f"https://www.ensembl.org/id/{x}")
        add("Human Protein Atlas",_ids(identity,"ensembl_gene_id")+_ids(identity,"ensembl_gene_ids"),lambda x:f"https://www.proteinatlas.org/{x}")
        return AnnotationResult("External Resources","No resolved identifiers support official links" if not rows else "Available",{"Official links":pd.DataFrame(rows)},[],["External pages open only after an explicit user action."])

    def export(self,result:AnnotationResult,identity:BiologicalIdentity,destination:Path):
        destination=Path(destination);destination.mkdir(parents=True,exist_ok=True);files=[]
        for name,frame in result.tables.items():
            if not frame.empty:
                path=destination/("".join(c if c.isalnum() else "_" for c in name).strip("_")+".csv");frame.to_csv(path,index=False);files.append(path.name)
        payload={"identity":identity.to_dict(),"section":result.section,"state":result.state,"provenance":result.provenance,"limitations":result.limitations,"files":files,"filters":{}}
        (destination/"provenance.json").write_text(json.dumps(payload,indent=2,default=str)+"\n",encoding="utf-8");return destination
