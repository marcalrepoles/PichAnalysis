"""Preranked GSEA inputs and immutable results using official fgsea."""
from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

from .differential_analysis import load_run as load_differential
from .resources import r_script


class GSEAError(ValueError):
    pass


METRICS = ("method_t", "log2fc", "signed_log10_p")
STRATEGIES = ("unique", "maximum_absolute", "median")
COLLECTIONS = ("GO_BP", "GO_MF", "GO_CC", "KEGG", "Reactome", "MitoPathways")


@dataclass(frozen=True)
class GSEAParameters:
    differential_run_id: str
    metric: str = "method_t"
    strategy: str = "unique"
    collections: tuple[str, ...] = COLLECTIONS
    min_size: int = 15
    max_size: int = 500
    fdr: float = 0.05
    gsea_param: float = 1.0
    seed: int = 12345
    go_evidence_codes: tuple[str, ...] = ()

    def validate(self):
        if self.metric not in METRICS or self.strategy not in STRATEGIES:
            raise GSEAError("Unknown ranking metric or gene aggregation strategy.")
        if not self.collections or set(self.collections) - set(COLLECTIONS):
            raise GSEAError("Select at least one supported gene set collection.")
        if not (1 <= self.min_size <= self.max_size and 0 < self.fdr <= 1
                and math.isfinite(self.gsea_param) and self.gsea_param >= 0
                and 0 <= self.seed <= 2**31 - 1):
            raise GSEAError("Invalid GSEA size, FDR, weight or seed parameter.")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _ids(value):
    return [part.strip() for part in str(value or "").replace("|", ";").split(";")
            if part.strip() and part.strip().lower() not in {"nan", "na", "none"}]


def build_ranking(results: pd.DataFrame, features: pd.DataFrame,
                  catalog: pd.DataFrame, *, method: str, metric: str,
                  strategy: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    """Use stable NCBI gene IDs; never infer a gene from a protein group."""
    if metric not in METRICS or strategy not in STRATEGIES or method not in {"limma", "deqms"}:
        raise GSEAError("Unsupported differential method, metric or aggregation strategy.")
    t_col = "deqms_t" if method == "deqms" else "limma_t"
    p_col = "deqms_P.Value" if method == "deqms" else "limma_P.Value"
    required = {"feature_id", "tested", "effect", "log2FC", t_col, p_col}
    if required - set(results):
        raise GSEAError("Differential results lack required method statistics.")
    if results.feature_id.duplicated().any() or features.feature_id.duplicated().any():
        raise GSEAError("Differential feature IDs are not unique.")
    if "source_row" not in features or not {"source_row", "ncbi_gene_id"} <= set(catalog):
        raise GSEAError("Frozen features or mapping catalog lack stable gene identity.")
    selected_features = features[["feature_id", "source_row", "original_identifier"]].astype(str)
    joined = results.copy()
    for field in ("source_row", "original_identifier"):
        if field not in joined:
            joined = joined.merge(selected_features[["feature_id", field]], on="feature_id",
                                  how="left", validate="one_to_one")
    if not joined.feature_id.astype(str).isin(features.feature_id.astype(str)).all():
        raise GSEAError("Differential results do not match frozen feature metadata.")
    joined["source_row"] = joined.source_row.astype(str)
    catalog_columns = ["source_row", "ncbi_gene_id"] + (["original_id"] if "original_id" in catalog else [])
    joined = joined.merge(catalog[catalog_columns].astype(str),
                          on="source_row", how="left", validate="many_to_one")
    records = []
    for row in joined.to_dict("records"):
        feature_id = str(row["feature_id"])
        reason = ""
        tested = str(row["tested"]).strip().lower() in {"true", "1", "t"}
        effect = pd.to_numeric(row["effect"], errors="coerce")
        if not tested:
            reason = "not_tested"
        elif metric == "method_t":
            stat = pd.to_numeric(row[t_col], errors="coerce")
        elif metric == "log2fc":
            stat = pd.to_numeric(row["log2FC"], errors="coerce")
        else:
            p = pd.to_numeric(row[p_col], errors="coerce")
            if not math.isfinite(effect):
                reason = "nonfinite_effect"
                stat = math.nan
            elif not math.isfinite(p) or p <= 0 or p > 1:
                reason = "invalid_method_p_value"
                stat = math.nan
            else:
                stat = math.copysign(-math.log10(p), effect) if effect != 0 else 0.0
        if not reason and not math.isfinite(stat):
            reason = "nonfinite_statistic"
        genes = sorted(set(_ids(row.get("ncbi_gene_id", ""))))
        if not reason and "original_id" in row and str(row["original_identifier"]) != str(row["original_id"]):
            reason = "mapping_catalog_source_mismatch"
        if not reason and len(genes) != 1:
            reason = "ambiguous_gene_mapping" if genes else "unmapped_gene"
        records.append({"feature_id": feature_id, "source_row": row.get("source_row", ""),
                        "gene_id": genes[0] if len(genes) == 1 else "",
                        "statistic": stat if not reason else math.nan, "reason": reason})
    mapping = pd.DataFrame(records)
    eligible = mapping[mapping.reason == ""].copy()
    counts = eligible.groupby("gene_id").size()
    duplicate_genes = int((counts > 1).sum())
    opposing = int(sum(group.statistic.astype(float).lt(0).any() and
                      group.statistic.astype(float).gt(0).any()
                      for _, group in eligible.groupby("gene_id") if len(group) > 1))
    ranking_rows = []
    for gene, group in eligible.groupby("gene_id", sort=True):
        values = group.statistic.astype(float).tolist()
        if len(values) > 1 and strategy == "unique":
            mapping.loc[group.index, "reason"] = "multiple_eligible_features"
            continue
        if strategy == "maximum_absolute":
            maximum = max(abs(value) for value in values)
            selected = [value for value in values if abs(value) == maximum]
            if len(set(selected)) > 1:
                mapping.loc[group.index, "reason"] = "opposite_sign_maximum_tie"
                continue
            stat = selected[0]
        elif strategy == "median":
            stat = float(pd.Series(values).median())
        else:
            stat = values[0]
        ranking_rows.append({"gene_id": gene, "statistic": stat,
                             "feature_ids": ";".join(sorted(group.feature_id))})
    ranking = pd.DataFrame(ranking_rows, columns=["gene_id", "statistic", "feature_ids"])
    ranking = ranking.sort_values(["statistic", "gene_id"], ascending=[False, True]).reset_index(drop=True)
    excluded = mapping[mapping.reason != ""].copy()
    summary = {"initially_eligible_entities": len(eligible), "mapped_genes": int(counts.size),
               "genes_with_multiple_entities": duplicate_genes,
               "multiple_entity_genes_with_opposite_signs": opposing,
               "excluded_entities": len(excluded), "final_ranked_genes": len(ranking),
               "rank_ties": int(ranking.statistic.duplicated(keep=False).sum()),
               "zero_statistics": int((ranking.statistic == 0).sum())}
    return ranking, mapping, excluded, summary


def list_runs(project):
    root = Path(project.root) / "analyses/GSEA/runs"
    return sorted((p.name for p in root.iterdir() if p.is_dir()), reverse=True) if root.is_dir() else []


def collection_tables(manager, selected, catalog, evidence_codes=()):
    """Return NCBI-ID memberships with the exact local files used."""
    frames, sources = [], {}
    if any(name.startswith("GO_") for name in selected):
        snapshot = manager.gene_ontology.active_snapshot()
        if snapshot is None:
            raise GSEAError("A ready human GO snapshot is required.")
        annotation = snapshot / "tables/go_annotations.csv"
        terms = snapshot / "tables/go_terms.csv"
        gaf = pd.read_csv(annotation, dtype=str, keep_default_na=False)
        names = pd.read_csv(terms, dtype=str, keep_default_na=False).set_index("go_id")["name"].to_dict()
        if evidence_codes:
            gaf = gaf[gaf.evidence_code.isin(evidence_codes)]
        gaf = gaf[~gaf.qualifier.str.split("|").map(lambda x: "NOT" in x)]
        # GAF is UniProt-centric. Retain only unambiguous local UniProt-to-gene
        # mappings, and never turn a protein group into multiple genes.
        links = []
        for row in catalog.to_dict("records"):
            genes = set(_ids(row.get("ncbi_gene_id", "")))
            if len(genes) == 1:
                for accession in _ids(row.get("uniprot_accession", "")):
                    links.append((accession, next(iter(genes))))
        lookup = pd.DataFrame(links, columns=["source_id", "gene_id"]).drop_duplicates()
        lookup = lookup[~lookup.source_id.isin(lookup.groupby("source_id").gene_id.nunique().loc[lambda x: x > 1].index)]
        sources["GO"] = [annotation, terms]
        for collection, aspect in (("GO_BP", "P"), ("GO_MF", "F"), ("GO_CC", "C")):
            if collection in selected:
                part = gaf[gaf.aspect == aspect][["go_id", "db_object_id"]].drop_duplicates()
                part = part.rename(columns={"go_id": "set_id", "db_object_id": "source_id"})
                part["collection"] = collection
                part["set_name"] = part.set_id.map(names).fillna("")
                frames.append(part.merge(lookup, on="source_id", how="inner"))
    if "KEGG" in selected:
        snapshot = manager.active_snapshot()
        if snapshot is None:
            raise GSEAError("A ready human KEGG snapshot is required.")
        base = snapshot / "tables"
        membership = pd.read_csv(base / "pathway_to_gene.tsv", sep="\t", dtype=str, keep_default_na=False)
        conversion = pd.read_csv(base / "kegg_to_ncbi_geneid.tsv", sep="\t", dtype=str, keep_default_na=False)
        pathways = pd.read_csv(base / "pathways.tsv", sep="\t", dtype=str, keep_default_na=False)
        part = membership.rename(columns={"gene_id": "kegg_gene_id"}).merge(conversion, on="kegg_gene_id", how="inner")
        part = part.merge(pathways, on="pathway_id", how="left")
        frames.append(pd.DataFrame({"collection": "KEGG", "set_id": part.pathway_id,
                                    "set_name": part["name"],
                                    "gene_id": part.ncbi_gene_id}))
        sources["KEGG"] = [base / name for name in
                           ("pathway_to_gene.tsv", "kegg_to_ncbi_geneid.tsv", "pathways.tsv")]
    if "Reactome" in selected:
        snapshot = manager.reactome.active_snapshot()
        if snapshot is None:
            raise GSEAError("A ready human Reactome snapshot is required.")
        raw = snapshot / "raw"
        pathways = pd.read_csv(raw / "ReactomePathways.txt", sep="\t", header=None,
                               dtype=str, usecols=[0, 1, 2], names=["set_id", "set_name", "species"])
        pathways = pathways[pathways.species == "Homo sapiens"]
        membership = pd.read_csv(raw / "NCBI2Reactome.txt", sep="\t", header=None,
                                 dtype=str, usecols=[0, 1], names=["gene_id", "set_id"])
        part = membership.merge(pathways[["set_id", "set_name"]], on="set_id")
        part["collection"] = "Reactome"
        frames.append(part)
        sources["Reactome"] = [raw / "ReactomePathways.txt", raw / "NCBI2Reactome.txt"]
    if "MitoPathways" in selected:
        snapshot = manager.mitocarta.active_snapshot()
        if snapshot is None:
            raise GSEAError("A ready human MitoCarta snapshot is required.")
        base = snapshot / "tables"
        membership = pd.read_csv(base / "mitopathway_membership.csv", dtype=str, keep_default_na=False)
        genes = pd.read_csv(base / "mitocarta_genes.csv", dtype=str, keep_default_na=False)
        part = membership.merge(genes[["gene_symbol", "ncbi_gene_id"]].drop_duplicates(),
                                on="gene_symbol", how="inner")
        frames.append(pd.DataFrame({"collection": "MitoPathways", "set_id": part.mitopathway,
                                    "set_name": part.mitopathway, "gene_id": part.ncbi_gene_id}))
        sources["MitoPathways"] = [base / "mitopathway_membership.csv", base / "mitocarta_genes.csv"]
    return frames, sources


def load_run(project, run_id):
    root = Path(project.root) / "analyses/GSEA/runs" / run_id
    if not root.is_dir() or root.name != run_id:
        raise GSEAError("GSEA run was not found.")
    metadata = json.loads((root / "metadata.json").read_text(encoding="utf-8"))
    tables = {name: pd.read_csv(root / f"{name}.csv", dtype=str, keep_default_na=False)
              for name in ("ranking", "mapping", "excluded", "gene_sets", "results")}
    for name, expected in metadata.get("artifact_hashes", {}).items():
        if sha256(root / name) != expected:
            raise GSEAError(f"Frozen GSEA artifact changed: {name}")
    return {"root": root, "metadata": metadata, "tables": tables}


def prepare(project, manager, parameters: GSEAParameters):
    """Read-only preview of ranking and snapshot availability."""
    parameters.validate()
    differential = load_differential(project, parameters.differential_run_id)
    meta = differential["metadata"]
    if str(meta.get("organism_tax_id")) != "9606":
        raise GSEAError("Selected local gene sets support Homo sapiens only.")
    method = meta.get("statistical_method", "limma")
    feature = pd.read_csv(differential["run_root"] / "input/feature_metadata.csv", dtype=str, keep_default_na=False)
    catalog_path = Path(project.root) / "mapping/tables/protein_catalog.csv"
    if not catalog_path.is_file():
        raise GSEAError("Run Identification and Annotation to create a gene mapping catalog.")
    catalog = pd.read_csv(catalog_path, dtype=str, keep_default_na=False)
    ranking, mapping, excluded, summary = build_ranking(
        differential["tables"]["all_results"], feature, catalog, method=method,
        metric=parameters.metric, strategy=parameters.strategy)
    if ranking.empty:
        raise GSEAError("No uniquely mapped genes have a valid ranking statistic.")
    frames, sources = collection_tables(manager, parameters.collections, catalog,
                                        parameters.go_evidence_codes)
    if not frames:
        raise GSEAError("Selected collections contain no gene sets.")
    sets = pd.concat(frames, ignore_index=True)
    sets = sets[["collection", "set_id", "set_name", "gene_id"]].drop_duplicates()
    sets = sets[sets.gene_id.astype(str).str.fullmatch(r"[0-9]+")].copy()
    sets = sets[sets.set_id.astype(str).str.len() > 0].copy()
    if sets.empty:
        raise GSEAError("Selected snapshots contain no stable NCBI gene memberships.")
    summary["gene_set_count"] = int(sets[["collection", "set_id"]].drop_duplicates().shape[0])
    summary["source_hashes"] = {str(path): sha256(path) for paths in sources.values() for path in paths}
    return {"differential": differential, "ranking": ranking, "mapping": mapping,
            "excluded": excluded, "gene_sets": sets, "summary": summary,
            "catalog_path": catalog_path}


def run(project, manager, runtime, run_id: str, parameters: GSEAParameters, timeout=600):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,100}", run_id):
        raise GSEAError("Invalid GSEA run ID.")
    root = Path(project.root) / "analyses/GSEA/runs" / run_id
    if root.exists():
        raise GSEAError("GSEA run ID already exists.")
    prepared = prepare(project, manager, parameters)
    root.mkdir(parents=True)
    try:
        for name in ("ranking", "mapping", "excluded", "gene_sets"):
            prepared[name].to_csv(root / f"{name}.csv", index=False)
        source = prepared["differential"]
        shutil.copy2(source["run_root"] / "input/parameters.json", root / "differential_parameters.json")
        shutil.copy2(source["run_root"] / "results/differential_results_all.csv", root / "differential_results_all.csv")
        shutil.copy2(prepared["catalog_path"], root / "protein_catalog.csv")
        script = r_script("14_gsea.R")
        shutil.copy2(script, root / "14_gsea.R")
        shutil.copy2(r_script("15_gsea_plot.R"), root / "15_gsea_plot.R")
        shutil.copy2(r_script("15_gsea_summary.R"), root / "15_gsea_summary.R")
        outcome = runtime.run(script, str(root / "ranking.csv"), str(root / "gene_sets.csv"),
                              str(root / "fgsea_results.csv"), str(parameters.min_size),
                              str(parameters.max_size), str(parameters.gsea_param),
                              str(parameters.seed), timeout=timeout)
        if outcome.returncode:
            raise GSEAError(outcome.stderr or outcome.stdout or "fgsea failed.")
        raw = pd.read_csv(root / "fgsea_results.csv", dtype={"pathway": str})
        names = prepared["gene_sets"][["collection", "set_id", "set_name"]].drop_duplicates()
        counts = (prepared["gene_sets"].assign(in_rank=lambda x: x.gene_id.isin(prepared["ranking"].gene_id))
                  .groupby(["collection", "set_id"]).in_rank.sum().rename("effective_size").reset_index())
        results = names.merge(counts, on=["collection", "set_id"], how="left")
        raw = raw.rename(columns={"pathway": "set_id", "size": "fgsea_size"})
        results = results.merge(raw, on=["collection", "set_id"], how="left", validate="one_to_one")
        results["status"] = "not_tested"
        tested = results.pval.notna()
        results["not_tested_reason"] = ""
        results.loc[~tested & results.effective_size.lt(parameters.min_size), "not_tested_reason"] = "below_minimum_size"
        results.loc[~tested & results.effective_size.gt(parameters.max_size), "not_tested_reason"] = "above_maximum_size"
        results.loc[~tested & results.not_tested_reason.eq(""), "not_tested_reason"] = "fgsea_no_result"
        results.loc[tested, "status"] = "not_significant"
        significant = tested & results.padj.le(parameters.fdr)
        results.loc[significant & results.NES.gt(0), "status"] = "significant_positive"
        results.loc[significant & results.NES.lt(0), "status"] = "significant_negative"
        results["leading_edge_feature_ids"] = results.leadingEdge.fillna("").map(
            lambda value: ";".join(sorted({feature for gene in _ids(value)
                                             for feature in prepared["ranking"].set_index("gene_id")
                                             .loc[gene, "feature_ids"].split(";")})) if value else "")
        results = results.rename(columns={"pval": "p_value", "padj": "fdr", "ES": "ES",
                                          "NES": "NES", "leadingEdge": "leading_edge_genes"})
        results.to_csv(root / "results.csv", index=False)
        versions = dict(line.split("=", 1) for line in (root / "fgsea_results.csv.versions").read_text().splitlines())
        metadata = {"run_id": run_id, "created_at": datetime.now(timezone.utc).isoformat(),
                    "differential_run_id": parameters.differential_run_id,
                    "differential_metadata": source["metadata"],
                    "metric": parameters.metric, "strategy": parameters.strategy,
                    "collections": list(parameters.collections), "min_size": parameters.min_size,
                    "max_size": parameters.max_size, "fdr_threshold": parameters.fdr,
                    "gsea_param": parameters.gsea_param, "seed": parameters.seed,
                    "score_type": "std", "parallel_workers": 1,
                    "go_evidence_codes": list(parameters.go_evidence_codes),
                    "fdr_family": "BH within each collection among tested gene sets",
                    "tested_sets_by_collection": {str(k): int(v) for k, v in results[tested].groupby("collection").size().items()},
                    "summary": prepared["summary"], "versions": versions,
                    "interpretation": "Enrichment direction does not establish pathway activation or inhibition."}
        metadata["artifact_hashes"] = {p.name: sha256(p) for p in root.iterdir() if p.is_file()}
        (root / "metadata.json").write_text(json.dumps(metadata, indent=2, default=str), encoding="utf-8")
        return load_run(project, run_id)
    except Exception:
        shutil.rmtree(root)
        raise


def compare_runs(destination_project, source_a, run_a, source_b, run_b, *,
                 biological_correspondence_confirmed: bool,
                 contrast_orientation_confirmed: bool, reverse_b: bool = False):
    """Descriptive comparison of frozen GSEA runs; source projects are read-only."""
    if not (biological_correspondence_confirmed and contrast_orientation_confirmed):
        raise GSEAError("Confirm biological condition correspondence and contrast orientation.")
    from .experiment_comparison import source_project, project_identity
    projects = (source_project(destination_project, source_a),
                source_project(destination_project, source_b))
    a, b = (load_run(projects[0], run_a), load_run(projects[1], run_b))
    meta_a, meta_b = a["metadata"], b["metadata"]
    tax_a = str(meta_a["differential_metadata"].get("organism_tax_id", ""))
    tax_b = str(meta_b["differential_metadata"].get("organism_tax_id", ""))
    if not tax_a or tax_a != tax_b:
        raise GSEAError("GSEA source organisms are incompatible or unknown.")
    def selected(frame, suffix):
        fields = ("collection", "set_id", "set_name", "status", "ES", "NES",
                  "p_value", "fdr", "leading_edge_genes", "effective_size")
        return frame[list(fields)].rename(columns={field: field + suffix for field in fields if field not in {"collection", "set_id"}})
    frame = selected(a["tables"]["results"], "_A").merge(
        selected(b["tables"]["results"], "_B"), on=["collection", "set_id"], how="outer", validate="one_to_one")
    if frame.empty:
        raise GSEAError("Selected GSEA runs have no comparable gene sets.")
    for column in ("NES_A", "NES_B", "ES_A", "ES_B", "p_value_A", "p_value_B", "fdr_A", "fdr_B"):
        frame[column] = pd.to_numeric(frame[column], errors="coerce")
    sign_a = frame.status_A.eq("significant_positive").map({True: 1, False: 0}) - frame.status_A.eq("significant_negative").map({True: 1, False: 0})
    sign_b = frame.status_B.eq("significant_positive").map({True: 1, False: 0}) - frame.status_B.eq("significant_negative").map({True: 1, False: 0})
    if reverse_b: sign_b = -sign_b
    both = sign_a.ne(0) & sign_b.ne(0)
    frame["comparison_class"] = "not_comparable"
    comparable = frame.status_A.notna() & frame.status_B.notna() & ~frame.status_A.eq("not_tested") & ~frame.status_B.eq("not_tested")
    frame.loc[comparable & sign_a.eq(0) & sign_b.eq(0), "comparison_class"] = "not_significant_in_both"
    frame.loc[comparable & sign_a.ne(0) & sign_b.eq(0), "comparison_class"] = "significant_only_A"
    frame.loc[comparable & sign_a.eq(0) & sign_b.ne(0), "comparison_class"] = "significant_only_B"
    frame.loc[comparable & both & sign_a.eq(sign_b), "comparison_class"] = "significant_concordant"
    frame.loc[comparable & both & sign_a.ne(sign_b), "comparison_class"] = "significant_opposite"
    frame["leading_edge_shared"] = frame.apply(lambda row: ";".join(sorted(
        set(_ids(row.get("leading_edge_genes_A", ""))) & set(_ids(row.get("leading_edge_genes_B", ""))))), axis=1)
    frame["leading_edge_only_A"] = frame.apply(lambda row: ";".join(sorted(
        set(_ids(row.get("leading_edge_genes_A", ""))) - set(_ids(row.get("leading_edge_genes_B", ""))))), axis=1)
    frame["leading_edge_only_B"] = frame.apply(lambda row: ";".join(sorted(
        set(_ids(row.get("leading_edge_genes_B", ""))) - set(_ids(row.get("leading_edge_genes_A", ""))))), axis=1)
    import uuid
    identifier = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ") + "-" + uuid.uuid4().hex[:8]
    root = Path(destination_project.root) / "analyses/GSEA/comparisons" / identifier
    root.mkdir(parents=True)
    try:
        for side, source in (("A", a), ("B", b)):
            folder = root / f"source_{side}"
            folder.mkdir()
            for name in ("metadata.json", "ranking.csv", "mapping.csv", "excluded.csv", "gene_sets.csv", "results.csv"):
                shutil.copy2(source["root"] / name, folder / name)
        frame.to_csv(root / "comparison.csv", index=False)
        shutil.copy2(r_script("16_gsea_comparison_plot.R"), root / "16_gsea_comparison_plot.R")
        differences = {key: (meta_a.get(key), meta_b.get(key)) for key in
                       ("metric", "strategy", "min_size", "max_size", "gsea_param", "fdr_threshold", "go_evidence_codes")
                       if meta_a.get(key) != meta_b.get(key)}
        if meta_a.get("summary", {}).get("source_hashes") != meta_b.get("summary", {}).get("source_hashes"):
            differences["source_hashes"] = (meta_a.get("summary", {}).get("source_hashes"),
                                           meta_b.get("summary", {}).get("source_hashes"))
        if meta_a.get("versions") != meta_b.get("versions"):
            differences["versions"] = (meta_a.get("versions"), meta_b.get("versions"))
        manifest = {"run_A": run_a, "run_B": run_b, "source_A": project_identity(projects[0]),
                    "source_B": project_identity(projects[1]), "reverse_B_for_comparison": reverse_b,
                    "biological_correspondence_confirmed": True, "contrast_orientation_confirmed": True,
                    "differences": differences, "counts": frame.comparison_class.value_counts().to_dict(),
                    "interpretation": "Different NES or significance is not a statistical interaction test.",
                    "nes_plot_comparable": not differences and
                        sha256(a["root"] / "gene_sets.csv") == sha256(b["root"] / "gene_sets.csv"),
                    "artifact_hashes": {str(path.relative_to(root)): sha256(path)
                                        for path in root.rglob("*") if path.is_file()}}
        (root / "manifest.json").write_text(json.dumps(manifest, indent=2, default=str), encoding="utf-8")
        return root
    except Exception:
        shutil.rmtree(root)
        raise


def plot_comparison(comparison_root: Path, runtime, destination: Path):
    root = Path(comparison_root)
    manifest = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    if not manifest.get("nes_plot_comparable"):
        raise GSEAError("NES plot requires matching ranking metrics, aggregation, parameters and frozen gene sets.")
    destination = Path(destination); destination.parent.mkdir(parents=True, exist_ok=True)
    result = runtime.run(root / "16_gsea_comparison_plot.R", str(root / "comparison.csv"),
                         str(destination), "reverse" if manifest.get("reverse_B_for_comparison") else "same",
                         timeout=180)
    if result.returncode:
        raise GSEAError(result.stderr or result.stdout or "NES comparison plot failed.")
    return {extension: destination.with_suffix("." + extension)
            for extension in ("png", "pdf", "svg", "csv")}


def plot_enrichment(project, run_id, collection, set_id, runtime, destination: Path):
    """Use fgsea's official enrichment plot on frozen ranking and membership."""
    loaded = load_run(project, run_id)
    root = loaded["root"]
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    script = root / "15_gsea_plot.R"
    result = runtime.run(script, str(root / "ranking.csv"), str(root / "gene_sets.csv"),
                         collection, set_id, str(destination), timeout=180)
    if result.returncode:
        raise GSEAError(result.stderr or result.stdout or "Enrichment plot failed.")
    return {extension: destination.with_suffix("." + extension)
            for extension in ("png", "pdf", "svg", "csv")}


def plot_summary(project, run_id, runtime, destination: Path):
    """Generate descriptive plots with the frozen ggplot2 script and results."""
    root = load_run(project, run_id)["root"]
    destination = Path(destination)
    result = runtime.run(root / "15_gsea_summary.R", str(root / "results.csv"),
                         str(destination), timeout=180)
    if result.returncode:
        raise GSEAError(result.stderr or result.stdout or "GSEA summary plot failed.")
    return destination


def leading_edge_handoff(project, run_id, collection, set_id, destination):
    """Resolve frozen leading genes to current source rows for manual review."""
    from .derived_set_handoff import DESTINATIONS
    if destination not in DESTINATIONS:
        raise GSEAError("Unsupported target analysis.")
    loaded = load_run(project, run_id)
    frame = loaded["tables"]["results"]
    selected = frame[(frame.collection == collection) & (frame.set_id == set_id)]
    if len(selected) != 1:
        raise GSEAError("Select one tested gene set.")
    genes = set(_ids(selected.iloc[0].leading_edge_genes))
    if not genes:
        raise GSEAError("Selected gene set has no leading-edge genes.")
    catalog_path = Path(project.root) / "mapping/tables/protein_catalog.csv"
    catalog = pd.read_csv(catalog_path, dtype=str, keep_default_na=False)
    rows = []
    for item in catalog.to_dict("records"):
        ids = set(_ids(item.get("ncbi_gene_id", "")))
        if len(ids) == 1 and ids <= genes:
            rows.append(int(item["source_row"]))
    found = {next(iter(set(_ids(item.get("ncbi_gene_id", ""))))) for item in catalog.to_dict("records")
             if len(set(_ids(item.get("ncbi_gene_id", "")))) == 1 and
             set(_ids(item.get("ncbi_gene_id", ""))) <= genes}
    if found != genes:
        raise GSEAError("Some leading-edge genes are absent from the current Mapping catalog; target handoff is unavailable.")
    return {"source": "GSEA", "gsea_run_id": run_id, "collection": collection, "set_id": set_id,
            "destination": destination, "source_rows": sorted(set(rows)),
            "gene_ids": sorted(genes), "mapping_catalog_sha256": sha256(catalog_path),
            "status": "Awaiting user-confirmed analysis"}
