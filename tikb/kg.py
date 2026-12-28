"""Step: turn the pipeline table into three CSVs for the Neo4j knowledge graph.

tracers.csv      one row per tracer          -> Tracer, Modality
targets.csv      one row per tracer + target -> Readout (UniProt), Gene (NCBI Gene)
indications.csv  one row per tracer + disease -> Disease, STUDIED_IN with evidence
"""

import logging
from pathlib import Path

import pandas as pd

from tikb.enrich.radiopharm.client import DRUG_PAGE_URL
from tikb.utils import merge_ids

log = logging.getLogger(__name__)

# Links that follow from the target IDs; the graph has the IDs, so it does not keep them.
TARGET_LINKS = ("https://www.uniprot.org/uniprotkb/", "https://www.ncbi.nlm.nih.gov/gene/")


def split_ids(value: object) -> list[str]:
    """ "P30874;P23975" -> ["P30874", "P23975"]"""
    merged = merge_ids(value)
    return merged.split(";") if merged else []


def pair_targets(protein_ids: object, gene_ids: object) -> list[tuple[str, str | None]]:
    """Pair UniProt and Gene IDs by position. If the lists differ in length,
    the pairing is unclear, so the proteins get no gene."""
    proteins, genes = split_ids(protein_ids), split_ids(gene_ids)
    if len(proteins) == len(genes):
        return list(zip(proteins, genes))
    if proteins and genes:
        log.warning("Cannot pair proteins %s with genes %s; no gene link", protein_ids, gene_ids)
    return [(protein, None) for protein in proteins]


def radiopharm_link(sources: object) -> str | None:
    """The RadioPharm page among the source links."""
    return next((url for url in split_ids(sources) if url.startswith(DRUG_PAGE_URL)), None)


def evidence_links(sources: object) -> str | None:
    """Source links that back an indication: everything except the RadioPharm page
    (it belongs to the tracer) and UniProt/NCBI Gene links."""
    return merge_ids(*(
        url for url in split_ids(sources)
        if not url.startswith(DRUG_PAGE_URL) and not url.startswith(TARGET_LINKS)
    ))


def tracer_table(df: pd.DataFrame) -> pd.DataFrame:
    first = df.drop_duplicates("Tracer_ID")
    return pd.DataFrame({
        "tracer_id": first["Tracer_ID"],
        "radionuclide": first["Radionuclide_ID"],
        "modality": first["Modality"],
        "radiopharm_id": first["Radiopharm_ID"],
        "cid": first["CID"],
        "type": first["Type"],
        "source": first["Source (URL)"].map(radiopharm_link),
    })


def target_table(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for _, row in df.drop_duplicates("Tracer_ID").iterrows():
        for protein, gene in pair_targets(row["Target protein_ID"], row["Target gene_ID"]):
            rows.append({
                "tracer_id": row["Tracer_ID"],
                "readout_id": f"uniprot:{protein}",
                "entrez_id": f"NCBIGene:{gene}" if gene else None,
            })
    return pd.DataFrame(rows, columns=["tracer_id", "readout_id", "entrez_id"])


def indication_table(df: pd.DataFrame) -> pd.DataFrame:
    """One row per tracer and disease. A disease is known by its MONDO ID (Disease_ID),
    else by its name. If a pair occurs in several rows (e.g. with different phases),
    it keeps the highest evidence level, the earliest year and all links."""
    rows = df[df["Disease name"].notna()]
    names = rows["Disease name"].str.strip()
    table = pd.DataFrame({
        "tracer_id": rows["Tracer_ID"],
        "disease_id": rows["Disease_ID"].fillna(names.str.casefold()),
        "name": names,
        "mondo_id": rows["Disease_ID"],
        "evidence_level": pd.to_numeric(rows["Evidence Level"]).astype("Int64"),
        "year": pd.to_numeric(rows["Year"]).astype("Int64"),
        "sources": rows["Source (URL)"].map(evidence_links),
    })
    return table.groupby(["tracer_id", "disease_id"], as_index=False, sort=False).agg(
        name=("name", "first"),
        mondo_id=("mondo_id", "first"),
        evidence_level=("evidence_level", "max"),
        year=("year", "min"),
        sources=("sources", lambda links: merge_ids(*links)),
    )


def export(df: pd.DataFrame, outdir: str | Path) -> None:
    """Write tracers.csv, targets.csv and indications.csv into outdir."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for name, table in (
        ("tracers", tracer_table(df)),
        ("targets", target_table(df)),
        ("indications", indication_table(df)),
    ):
        table.to_csv(outdir / f"{name}.csv", index=False)
        log.info("Saved %d rows to %s", len(table), outdir / f"{name}.csv")
