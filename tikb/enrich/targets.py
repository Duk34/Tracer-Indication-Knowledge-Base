"""Translate target names (e.g. "PSMA", "SSTR") into UniProt and NCBI Gene IDs with MyGene.info,
or UniProt IDs into genes and species."""

import logging
import re

import mygene
import pandas as pd

from tikb.utils import merge_ids

log = logging.getLogger(__name__)

# Fallbacks for target names that MyGene cannot resolve reliably.
# Values are semicolon-separated for protein complexes or several subunits.
TARGET_ID_MAPPING = {
    "AMPAR": {"protein": "P42261;P42262;P42263;P48058", "gene": "2890;2891;2892;2893"},
    "Aβ": {"protein": "P05067", "gene": "351"},
    "CB1R/CB2R": {"protein": "P21554;P34972", "gene": "1268;1269"},
    "CD3": {"protein": "P04234;P07766;P09693", "gene": "915;916;917"},
    "CD8": {"protein": "P01732;P10966", "gene": "925;926"},
    "FAP": {"protein": "Q12884", "gene": "2191"},
    "FAAH": {"protein": "O00519", "gene": "2166"},
    "GRPR": {"protein": "P30550", "gene": "2925"},
    "Granzyme B": {"protein": "P10144", "gene": "3002"},
    "IDO": {"protein": "P14902", "gene": "3620"},
    "Integrin": {"protein": "P06756;P05106", "gene": "3685;3690"},
    "MAGL": {"protein": "Q99685", "gene": "11343"},
    "Nectin-4": {"protein": "Q96NY8", "gene": "81607"},
    "NTSR-1": {"protein": "P30989", "gene": "4923"},
    "PD-1": {"protein": "Q15116", "gene": "5133"},
    "PD-L1": {"protein": "Q9NZQ7", "gene": "29126"},
    "PSMA": {"protein": "Q04609", "gene": "2346"},
    "SSTR": {"protein": "P30874", "gene": "6752"},
    "Sigma receptors": {"protein": "Q99720", "gene": "10280"},
    "Tau": {"protein": "P10636", "gene": "4137"},
    "UPAR": {"protein": "Q03405", "gene": "5329"},
    "VMAT2": {"protein": "Q05940", "gene": "6571"},
    "α-synuclein": {"protein": "P37840", "gene": "6622"},
}

UNIPROT_ID = r"[OPQ][0-9][A-Z0-9]{3}[0-9]"
UNIPROT_URL = "https://www.uniprot.org/uniprotkb/{}/entry"
GENE_URL = "https://www.ncbi.nlm.nih.gov/gene/{}"
# NCBI taxonomy ID -> species name
SPECIES = {
    9606: "Homo sapiens",
    10029: "Cricetulus griseus",
    10090: "Mus musculus",
    10116: "Rattus norvegicus",
}


def target_urls(protein_ids: object, gene_ids: object) -> str | None:
    """("Q04609", "2346") -> UniProt and NCBI Gene links, semicolon-separated."""
    proteins = (merge_ids(protein_ids) or "").split(";")
    genes = (merge_ids(gene_ids) or "").split(";")
    urls = [UNIPROT_URL.format(p) for p in proteins if p]
    urls += [GENE_URL.format(g) for g in genes if g.isdecimal()]
    return merge_ids(*urls)


def split_target_name(value: object) -> list[str]:
    """ "PSMA/FAP; SSTR" -> ["PSMA", "FAP", "SSTR"]"""
    if pd.isna(value):
        return []
    parts = []
    for semicolon_part in str(value).split(";"):
        parts.extend(part.strip() for part in semicolon_part.split("/") if part.strip())
    return list(dict.fromkeys(parts))


def swiss_prot_id(uniprot: object) -> str | None:
    """Pick the reviewed (Swiss-Prot) UniProt ID from a MyGene result."""
    if isinstance(uniprot, dict):
        swiss_prot = uniprot.get("Swiss-Prot")
        if isinstance(swiss_prot, list):
            return str(swiss_prot[0]) if swiss_prot else None
        if swiss_prot:
            return str(swiss_prot)
    return None


def query_mygene(name: str, client: mygene.MyGeneInfo) -> tuple[str | None, str | None]:
    """Return (UniProt ID, Gene ID) for a human gene whose symbol equals name."""
    matches = client.querymany(
        [name],
        scopes="symbol,name,alias",
        fields="symbol,entrezgene,uniprot",
        species="human",
    )
    for match in matches:
        if "notfound" in match:
            continue
        symbol = str(match.get("symbol", "")).strip()
        if symbol.lower() != name.lower():
            continue
        gene_id = match.get("entrezgene")
        return swiss_prot_id(match.get("uniprot")), str(gene_id) if gene_id else None
    return None, None


def map_target_name(
    name: str, client: mygene.MyGeneInfo
) -> tuple[str | None, str | None]:
    fallback = TARGET_ID_MAPPING.get(name) or TARGET_ID_MAPPING.get(name.lower())
    if fallback:
        return fallback["protein"], fallback["gene"]
    return query_mygene(name, client)


def add_target_ids(df: pd.DataFrame) -> pd.DataFrame:
    """Replace target names in "Target protein_ID" with UniProt IDs, fill "Target gene_ID"
    and add links to both in "Source (URL)"."""
    df["Target protein_ID"] = df["Target protein_ID"].astype("object")
    df["Target gene_ID"] = df["Target gene_ID"].astype("object")
    df["Source (URL)"] = df["Source (URL)"].astype("object")
    client = mygene.MyGeneInfo()
    unresolved = []

    for index, value in df["Target protein_ID"].items():
        if pd.isna(value) or not str(value).strip():
            continue
        text = str(value).strip()

        fallback = TARGET_ID_MAPPING.get(text)
        if fallback:
            protein_ids, gene_ids = fallback["protein"], fallback["gene"]
        else:
            proteins, genes = [], []
            for name in split_target_name(text):
                if re.fullmatch(UNIPROT_ID, name):
                    proteins.append(name)
                    continue
                protein_id, gene_id = map_target_name(name, client)
                if protein_id:
                    proteins.append(protein_id)
                if gene_id:
                    genes.append(gene_id)
                if not protein_id and not gene_id:
                    unresolved.append(name)
            protein_ids, gene_ids = merge_ids(*proteins), merge_ids(*genes)

        df.at[index, "Target protein_ID"] = protein_ids
        df.at[index, "Target gene_ID"] = merge_ids(
            df.at[index, "Target gene_ID"], gene_ids
        )
        df.at[index, "Source (URL)"] = merge_ids(
            df.at[index, "Source (URL)"],
            target_urls(protein_ids, df.at[index, "Target gene_ID"]),
        )

    for name in dict.fromkeys(unresolved):
        log.warning("Unresolved target name: %s", name)
    return df


def find_genes(protein_ids: list[str]) -> dict[str, dict]:
    """UniProt ID -> its MyGene entry (entrezgene, taxid). IDs without a gene are left out."""
    hits = mygene.MyGeneInfo().querymany(
        protein_ids,
        scopes="uniprot",
        fields="entrezgene,taxid,uniprot.Swiss-Prot",
        species="all",
        verbose=False,
    )
    genes = {}
    for hit in hits:
        if "entrezgene" not in hit:
            continue
        protein = hit["query"]
        # Some proteins belong to two genes, e.g. P36544 to CHRNA7 and the fusion gene
        # CHRFAM7A. Prefer the gene that has only this protein.
        only_this = hit.get("uniprot", {}).get("Swiss-Prot") == protein
        if protein not in genes or only_this:
            genes[protein] = hit
    return genes


def add_genes(df: pd.DataFrame) -> pd.DataFrame:
    """Fill "Target gene_ID" and "Target_species" from the UniProt IDs in "Target protein_ID"
    and add links to both in "Source (URL)"."""
    proteins = df["Target protein_ID"].map(lambda ids: ids.split(";"), na_action="ignore")
    unique = sorted(proteins.explode().dropna().unique())
    genes = find_genes(unique)

    species = {}
    for protein in unique:
        if protein not in genes:
            log.warning("No gene found for UniProt ID %s", protein)
            continue
        taxid = genes[protein]["taxid"]
        species[protein] = SPECIES.get(taxid, f"taxid {taxid}")
        if species[protein] != "Homo sapiens":
            log.warning("Target %s is not human: %s", protein, species[protein])
    gene_ids = {protein: gene["entrezgene"] for protein, gene in genes.items()}

    def translate(mapping: dict[str, str]) -> pd.Series:
        return proteins.map(
            lambda ids: merge_ids(*(mapping.get(i) for i in ids)), na_action="ignore"
        )

    df["Target gene_ID"] = translate(gene_ids)
    df["Target_species"] = translate(species)
    df["Source (URL)"] = [
        merge_ids(source, target_urls(protein, gene))
        for source, protein, gene in zip(
            df["Source (URL)"], df["Target protein_ID"], df["Target gene_ID"]
        )
    ]
    return df


def find_gene_ids(names: list[str], scope: str) -> dict[str, str]:
    """Ensembl IDs (scope "ensembl.gene") or symbols (scope "symbol") -> NCBI Gene IDs, human."""
    if not names:
        return {}
    hits = mygene.MyGeneInfo().querymany(
        names, scopes=scope, fields="entrezgene", species="human", verbose=False
    )
    return {hit["query"]: hit["entrezgene"] for hit in hits if "entrezgene" in hit}


def add_proteins(df: pd.DataFrame) -> pd.DataFrame:
    """Fill "Target protein_ID" (reviewed UniProt IDs) and "Target_species" from the human genes
    in "Target gene_ID" (one per row) and add links to both in "Source (URL)"."""
    genes = sorted(df["Target gene_ID"].dropna().unique())
    hits = mygene.MyGeneInfo().querymany(
        genes, scopes="entrezgene", fields="uniprot.Swiss-Prot", species="human", verbose=False
    )
    proteins = {}
    for hit in hits:
        ids = hit.get("uniprot", {}).get("Swiss-Prot")
        if ids:  # one ID, or a list if the gene has several proteins
            proteins[hit["query"]] = ids if isinstance(ids, str) else ";".join(ids)
    missing = [gene for gene in genes if gene not in proteins]
    log.info("%d of %d genes have no reviewed protein: %s", len(missing), len(genes), missing)

    df["Target protein_ID"] = df["Target gene_ID"].map(proteins)
    df["Target_species"] = df["Target gene_ID"].map(lambda _: "Homo sapiens", na_action="ignore")
    df["Source (URL)"] = [
        merge_ids(source, target_urls(protein, gene))
        for source, protein, gene in zip(
            df["Source (URL)"], df["Target protein_ID"], df["Target gene_ID"]
        )
    ]
    return df
