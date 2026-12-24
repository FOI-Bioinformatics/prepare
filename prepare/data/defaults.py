"""Resolution of default input files so pipeline steps chain without extra flags."""

import logging
from pathlib import Path
from typing import List, Optional, Tuple, Union

import pandas as pd

from prepare.core.exceptions import DataAccessError

logger = logging.getLogger(__name__)

# Order matters: the NCBI table (parse_metadata) is richer than the Branchwater one.
METADATA_TABLE_CANDIDATES: List[Path] = [
    Path("metadata_table.txt"),
    Path("metadata/metadata_table.txt"),
    Path("metadata/branchwater_metadata.txt"),
]

# Per-sample summaries that parse_containment writes next to the genome columns.
CONTAINMENT_SUMMARY_COLUMNS: Tuple[str, str] = ("max_containment", "max_containment_annotation")


def resolve_metadata_table(explicit: Optional[str], registry: Optional[str] = None) -> Path:
    """Return the metadata table to use.

    An explicit path must exist. Otherwise the first existing candidate in
    ``METADATA_TABLE_CANDIDATES``, taken against the project root, is used, so a project that only ran
    ``extract_branchwater_metadata`` still works with the defaults.

    Raises:
        DataAccessError: If nothing usable exists.
    """
    if explicit:
        path = Path(explicit)
        if not path.exists():
            raise DataAccessError(f"Metadata table not found: {explicit}")
        return path

    from prepare.data.registry import project_root, registry_path

    root = project_root(registry_path(registry))
    for candidate in (root / name for name in METADATA_TABLE_CANDIDATES):
        if candidate.exists():
            logger.info("Using metadata table %s", candidate)
            return candidate

    tried = ", ".join(str(c) for c in METADATA_TABLE_CANDIDATES)
    raise DataAccessError(
        f"No metadata table found (tried {tried}). Run parse_metadata or extract_branchwater_metadata, "
        "or pass --metadata-file."
    )


def _separator_for(path: Path) -> str:
    """Return the field separator implied by a file's extension.

    Tab-separated ``.txt``/``.tsv`` files (as written by parse_containment and
    parse_metadata) and comma-separated files are both accepted. A trailing ``.gz``
    is ignored, so ``table.tsv.gz`` is tab-separated.
    """
    suffix = Path(path.name.lower().removesuffix(".gz")).suffix
    return "\t" if suffix in {".txt", ".tsv"} else ","


def is_containment_table(path: Union[str, Path]) -> bool:
    """Tell whether a file's header row has a ``max_containment`` column.

    Only the header is read, with the same separator rule as ``read_matrix``. A
    file that cannot be read is reported as not being a containment table, since
    callers use the answer to choose behaviour.
    """
    path = Path(path)
    try:
        header = pd.read_csv(path, sep=_separator_for(path), nrows=0)
    except (OSError, ValueError, EOFError):
        return False
    return CONTAINMENT_SUMMARY_COLUMNS[0] in header.columns


def read_matrix(path: Union[str, Path]) -> pd.DataFrame:
    """Read a samples x features table as numeric data.

    Use this for numeric samples x features matrices (e.g. abundance or
    containment tables). Non-numeric columns and the containment summary
    columns (``CONTAINMENT_SUMMARY_COLUMNS``, which are not features) are
    dropped with a log line. For sample metadata tables, which are
    predominantly categorical, use ``read_table`` instead so text columns are
    not lost.
    """
    path = Path(path)
    df = pd.read_csv(path, sep=_separator_for(path), index_col=0)
    numeric = df.select_dtypes(include="number")
    matrix = numeric.drop(columns=[c for c in CONTAINMENT_SUMMARY_COLUMNS if c in numeric.columns])
    dropped = [str(c) for c in df.columns if c not in matrix.columns]
    if dropped:
        logger.info("Ignoring non-numeric or summary column(s) in %s: %s", path.name, ", ".join(dropped))
    return matrix


def read_table(path: Union[str, Path]) -> pd.DataFrame:
    """Read a sample table keeping every column (text columns included).

    Tab-separated ``.txt``/``.tsv`` files and comma-separated files are both
    accepted; the first column becomes the index. Use this for metadata
    tables, and ``read_matrix`` for numeric samples x features matrices.
    """
    path = Path(path)
    return pd.read_csv(path, sep=_separator_for(path), index_col=0)


def read_records(path: Union[str, Path]) -> pd.DataFrame:
    """Read a record table (one row per entity, no index column); TSV or CSV by suffix."""
    path = Path(path)
    return pd.read_csv(path, sep=_separator_for(path))
