"""Add human-readable names to *training* compounds in the cureATime LINCS task.

Requires a local LINCS perturbagen metadata file such as
``GSE92742_Broad_LINCS_pert_info.txt.gz`` (columns ``pert_id`` and
``pert_iname``). Download it via NCBI GEO accession GSE92742 or use a copy
already included with the hackathon materials.

IMPORTANT: Never use this module to annotate mystery/test compounds.
The challenge forbids external identification of mystery compounds.
"""

from __future__ import annotations

from pathlib import Path
import re

import pandas as pd


_BRD_BASE = re.compile(r"(BRD-[A-Za-z]\d{8})(?:\b|[-_])", re.IGNORECASE)


def _base_brd_id(value: object) -> str | None:
    """Return short Broad ID, e.g. BRD-K26011976 from a longer sample ID."""
    if pd.isna(value):
        return None
    found = _BRD_BASE.search(str(value).strip())
    return found.group(1).upper() if found else None


def annotate_training_compounds(
    meta_train: pd.DataFrame,
    annotation_file: str | Path,
) -> pd.DataFrame:
    """Return a copy of meta_train with `compound_name` and `compound_display`.

    Mapping is deliberately limited to the *labeled training* metadata.
    Unmapped and ambiguous identifiers remain as their original Broad IDs.
    The original `compound` column is never overwritten.

    Args:
        meta_train: DataFrame containing `sample_id`, `compound`, `cv_fold`.
        annotation_file: local TSV (possibly .gz) with `pert_id`, `pert_iname`.

    Returns:
        Metadata with extra `compound_name`, `compound_display` fields.
    """
    if not isinstance(meta_train, pd.DataFrame):
        raise TypeError("meta_train must be a pandas DataFrame.")
    required = {"compound", "cv_fold"}
    if not required.issubset(meta_train.columns):
        raise ValueError(
            "Expected labeled training metadata with 'compound' and 'cv_fold'. "
            "Do not map mystery/test compounds."
        )

    annotation_file = Path(annotation_file)
    if not annotation_file.is_file():
        raise FileNotFoundError(
            f"Missing LINCS annotation file: {annotation_file}\n"
            "Download GSE92742_Broad_LINCS_pert_info.txt.gz from NCBI GEO "
            "(GSE92742) or use your organizer-supplied annotation file."
        )

    reference = pd.read_csv(
        annotation_file,
        sep="\t",
        compression="infer",
        dtype=str,
        low_memory=False,
    )
    reference.columns = reference.columns.str.strip()
    if not {"pert_id", "pert_iname"}.issubset(reference.columns):
        raise ValueError(
            "Annotation file must contain 'pert_id' and 'pert_iname' columns. "
            f"Found: {reference.columns.tolist()}"
        )

    reference = reference[["pert_id", "pert_iname"]].dropna().copy()
    reference["brd_base"] = reference["pert_id"].map(_base_brd_id)
    reference["pert_iname"] = reference["pert_iname"].str.strip()
    reference = reference[
        reference["brd_base"].notna()
        & reference["pert_iname"].ne("")
        & ~reference["pert_iname"].str.lower().isin({"unknown", "na", "none", "-666"})
    ]

    # Skip ambiguous mappings, rather than guessing when several names
    # are associated with the same short Broad ID.
    names_by_id = reference.groupby("brd_base")["pert_iname"].agg(
        lambda values: sorted(set(values), key=str.casefold)
    )
    unique_name_lookup = {
        brd: names[0]
        for brd, names in names_by_id.items()
        if len({name.casefold() for name in names}) == 1
    }

    result = meta_train.copy()
    result["_brd_base"] = result["compound"].map(_base_brd_id)
    result["compound_name"] = result["_brd_base"].map(unique_name_lookup)
    result["compound_display"] = result["compound_name"].fillna(result["compound"])
    result.drop(columns=["_brd_base"], inplace=True)

    per_compound = result[["compound", "compound_name"]].drop_duplicates("compound")
    mapped = per_compound["compound_name"].notna().sum()
    print(f"Mapped {mapped}/{len(per_compound)} unique TRAINING compounds to names.")
    print("Unmapped compounds keep their BRD IDs; no mystery compounds were queried.")
    return result
