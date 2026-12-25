"""Turn the Imageable Genome into our curation scheme.

Source: Supplementary Data 2 of Nat Commun 2023, doi:10.1038/s41467-023-43123-3
The authors extracted tracer-gene pairs from paper abstracts by text mining. There are no
diseases and no evidence levels in it, and the tracer names are noisy.
"""

import logging

import pandas as pd

from tikb.enrich.targets import find_gene_ids
from tikb.nuclides import find_nuclide, get_modality, has_ligand, normalize_name
from tikb.schema import COLUMNS

log = logging.getLogger(__name__)

SHEET = "Supplementary Data 2"
PUBMED_URL = "https://pubmed.ncbi.nlm.nih.gov/{}/"


def read_table(path: str) -> pd.DataFrame:
    """The first row of the sheet is its title, the second one the header."""
    df = pd.read_excel(path, sheet_name=SHEET, header=1, dtype=str).fillna("")
    return df.apply(lambda column: column.str.replace('"', "").str.strip())


def choose_name(first: str, second: str) -> str:
    """The first name, or the second one if only that has a nuclide ("0" = no name).

    The second name is often another tracer from the same abstract
    (Tc-sestamibi / 99mTc-tetrofosmin), so it is not a synonym of the first one.
    """
    return first if find_nuclide(first) or not find_nuclide(second) else second


def get_tracer_id(name: str, nuclide: str) -> str:
    # Thallium is a tracer without ligand. Sources call it 201Tl, Tl-201, thallium-201, ...
    if nuclide == "201Tl" and not has_ligand(name, nuclide):
        return "[201Tl]Thallium chloride"
    return normalize_name(name, nuclide)


def keep_imaging_tracers(df: pd.DataFrame) -> pd.DataFrame:
    """Only tracers with a PET or SPECT nuclide and a real name."""
    no_nuclide = df["nuclide"].isna()
    log.info("Left out %d rows without a nuclide in the name", no_nuclide.sum())
    df = df[~no_nuclide]

    not_imaging = df["nuclide"].map(get_modality).isna()
    counts = df.loc[not_imaging, "nuclide"].value_counts().to_dict()
    log.info("Left out %d rows with a nuclide not used for imaging: %s", not_imaging.sum(), counts)
    df = df[~not_imaging]

    # 201Tl alone is a tracer, see get_tracer_id.
    named = [n == "201Tl" or has_ligand(name, n) for name, n in zip(df["name"], df["nuclide"])]
    log.info("Left out %d rows with only a nuclide or compound number as name", len(df) - sum(named))
    return df[named]


def add_gene_ids(df: pd.DataFrame) -> pd.DataFrame:
    """One row per gene. Some Ensembl IDs are outdated; for these the gene symbol is used."""
    # Some IDs have quotes around them: 'ENSG00000105357'
    ensembl = df["SIMILAR_ENSEMBL"].str.findall(r"ENSG\d+")
    symbols = df["SIMILAR_GENE_LIST"].str.findall(r"[^,\s]+")
    pairs = [
        # The two lists belong together position by position; without a partner there is no symbol.
        list(zip(ids, names if len(names) == len(ids) else [None] * len(ids)))
        for ids, names in zip(ensembl, symbols)
    ]
    df = df.assign(pair=pairs).explode("pair")
    df["ensembl"], df["symbol"] = df["pair"].str[0], df["pair"].str[1]

    by_ensembl = find_gene_ids(sorted(df["ensembl"].dropna().unique()), "ensembl.gene")
    df["gene_id"] = df["ensembl"].map(by_ensembl)
    missing = df["gene_id"].isna()
    by_symbol = find_gene_ids(sorted(df.loc[missing, "symbol"].dropna().unique()), "symbol")
    df["gene_id"] = df["gene_id"].fillna(df["symbol"].map(by_symbol))

    lost = df[df["gene_id"].isna()]
    for (ensembl_id, symbol), rows in lost.groupby(["ensembl", "symbol"], dropna=False):
        log.warning("No gene found for %s (%s): left out %d rows", ensembl_id, symbol, len(rows))
    return df[df["gene_id"].notna()]


def report_families(df: pd.DataFrame) -> None:
    """Papers often name a protein family ("myosin"); the source then lists all its genes."""
    genes = df.groupby("Tracer_ID")["Target gene_ID"].nunique().sort_values(ascending=False)
    many = genes[genes > 10]
    log.info("%d tracers have more than 10 genes: %s", len(many), many.to_dict())


def build_table(path: str) -> pd.DataFrame:
    """One row per tracer, gene and paper."""
    df = read_table(path)
    df["name"] = [choose_name(a, b) for a, b in zip(df["radiotracer_1"], df["radiotracer_2"])]
    df["nuclide"] = df["name"].map(find_nuclide)
    df = add_gene_ids(keep_imaging_tracers(df))

    ids = [get_tracer_id(name, nuclide) for name, nuclide in zip(df["name"], df["nuclide"])]
    table = pd.DataFrame(
        {
            "Tracer_ID": ids,
            "Synonyms": [name if name != i else None for name, i in zip(df["name"], ids)],
            "Modality": df["nuclide"].map(get_modality),
            "Radionuclide_ID": df["nuclide"],
            "Target gene_ID": df["gene_id"],
            # Some PubMed IDs are stored as b'12345678'
            "Source (URL)": df["pmid"].str.extract(r"(\d+)", expand=False).map(PUBMED_URL.format),
        }
    )
    # The source repeats a pair for every spelling of the author list.
    table = table.drop_duplicates()
    report_families(table)
    return table.reindex(columns=COLUMNS)
