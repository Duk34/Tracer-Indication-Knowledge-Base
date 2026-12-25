"""Merge rows of one source that say the same: same tracer, target and disease."""

import logging

import pandas as pd

from tikb.utils import merge_ids

log = logging.getLogger(__name__)

KEY = ["Tracer_ID", "Target protein_ID", "Target gene_ID", "Disease name"]


def join_all(values: pd.Series) -> str | None:
    return merge_ids(*values)


# How to combine the other columns; all not listed here keep their first value.
RULES = {
    "Synonyms": join_all,
    "Source (URL)": join_all,
    "Evidence Level": "max",
    "Year": "min",
}


def merge_duplicates(df: pd.DataFrame) -> pd.DataFrame:
    """One row per tracer, target and disease: all links and synonyms, the highest evidence
    level and the earliest year (these two can come from different papers)."""
    # Upper and lower case do not matter: "Stroke" = "stroke". Missing values form their own group.
    keys = [df[column].fillna("").astype(str).str.casefold() for column in KEY]
    groups = df.groupby(keys, sort=False)

    for column in df.columns.difference([*KEY, *RULES]):
        for (tracer, target, _, disease), count in groups[column].nunique().items():
            if count > 1:
                log.warning(
                    "%s / %s / %s: different values in %s, keeping the first",
                    tracer, target, disease, column,
                )  # fmt: skip

    merged = groups.agg({column: RULES.get(column, "first") for column in df.columns})
    log.info("Merged %d rows into %d", len(df), len(merged))
    return merged.reset_index(drop=True)
