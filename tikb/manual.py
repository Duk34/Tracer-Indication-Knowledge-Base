"""Manual decisions: a person checked a tracer and set one ID by hand.

Each ID column has its own file in config/manual/, e.g. radiopharm_ids.csv:

    Tracer_ID,Value,Note
    [123I]MIBG,RPQWYKCFFM,Iobenguane sulfate I-123 = same tracer
    [11C]SB-13,,not in RadioPharm; 11C-PS13 is a different tracer

A decision always wins over what the step found. An empty Value means
"checked, there is no ID". Note says why; Git shows who decided and when.
"""

import logging

import pandas as pd

log = logging.getLogger(__name__)


def apply_manual(df: pd.DataFrame, column: str, path: str) -> pd.DataFrame:
    """Overwrite `column` for each tracer listed in the decision file `path`."""
    # Read Value with the type of the column (e.g. Int64 for CID), empty -> missing.
    decisions = pd.read_csv(path, dtype={"Tracer_ID": str, "Value": df[column].dtype})
    for tracer, value, note in decisions[["Tracer_ID", "Value", "Note"]].itertuples(index=False):
        rows = df["Tracer_ID"] == tracer
        if not rows.any():
            log.warning("Manual %s for %s: tracer is not in the table", column, tracer)
            continue
        old = df.loc[rows, column].iloc[0]
        df.loc[rows, column] = value
        log.info(
            "Manual %s for %s: %s -> %s (%s)",
            column, tracer, old, "none" if pd.isna(value) else value, note,
        )
    return df


def merge_names(df: pd.DataFrame, path: str) -> pd.DataFrame:
    """Give a tracer that is listed under two names one name (Tracer_ID -> Value in `path`).

    The renamed rows move to the end: kg-export takes the target and CID from the first
    row of a tracer, and that should be a row that had the kept name all along."""
    names = pd.read_csv(path).set_index("Tracer_ID")["Value"]
    for old, new in names.items():
        count = (df["Tracer_ID"] == old).sum()
        if count == 0:
            log.warning("Manual name for %s: tracer is not in the table", old)
        else:
            log.info("Manual name: %s -> %s (%d rows)", old, new, count)
    renamed = df["Tracer_ID"].isin(names.index)
    df = df.assign(Tracer_ID=df["Tracer_ID"].replace(names))
    return pd.concat([df[~renamed], df[renamed]], ignore_index=True)


def clear_indications(df: pd.DataFrame, path: str) -> pd.DataFrame:
    """Empty the disease columns of each tracer + disease pair listed as wrong in `path`.

    The row itself stays: if it is the only one of the tracer, the tracer is not lost.
    kg-export skips rows without a disease."""
    wrong = pd.read_csv(path)
    for tracer, disease, note in wrong[["Tracer_ID", "Disease name", "Note"]].itertuples(index=False):
        rows = (df["Tracer_ID"] == tracer) & (df["Disease name"] == disease)
        if not rows.any():
            log.warning("Wrong indication %s / %s: not in the table", tracer, disease)
            continue
        df.loc[rows, ["Disease_ID", "Disease name", "Evidence Level", "Year"]] = pd.NA
        log.info("Wrong indication removed: %s / %s (%s)", tracer, disease, note)
    return df
