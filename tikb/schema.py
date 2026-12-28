"""Columns of our curation scheme. Every source is brought into this form."""

COLUMNS = [
    "Tracer_ID",  # [nuclide]molecule_name
    "Synonyms",  # separated by semicolons
    "Type",  # small molecule, peptide, antibody
    "CID",  # PubChem Compound ID
    "SID",  # PubChem Substance ID (only if there is no CID)
    "Modality",  # PET or SPECT
    "Radionuclide_ID",  # 18F, 11C, ...
    "Evidence Level",  # 4 (strongest) ... 1 (weakest)
    "Target protein_ID",  # UniProt ID
    "Target gene_ID",  # NCBI Gene ID
    "Disease_ID",  # MONDO ID
    "Disease name",
    "Target_species",  # e.g. Homo sapiens
    "Source (URL)",
    "Mechanism",  # receptor binding, enzyme inhibition, ...
    "Year",  # publication year
]
