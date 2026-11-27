import warnings

def map_probe_ids(probe_ids: list[str]) -> dict[str, str]:
    """Resolve Affymetrix reporter/probe-set IDs to human gene symbols."""
    candidates = [p for p in dict.fromkeys(probe_ids) if p.endswith(("_at", "_s_at", "_x_at", "_a_at", "_g_at"))]
    if not candidates:
        return {}  # Columns may already be gene symbols.

    try:
        import mygene
    except ImportError as exc:
        raise ImportError("Install the annotation client in your notebook: %pip install mygene") from exc

    try:
        hits = mygene.MyGeneInfo().querymany(
            candidates,
            scopes="reporter",
            fields="symbol",
            species="human",
            verbose=False,
        )
    except Exception as exc:
        warnings.warn(f"Could not reach MyGene.info ({exc}). Keeping original probe IDs.", stacklevel=2)
        return {}

    mapping = {}
    ambiguous = set()
    for hit in hits:
        probe = hit.get("query")
        symbol = hit.get("symbol")
        if not isinstance(probe, str) or not isinstance(symbol, str):
            continue
        if probe in mapping and mapping[probe] != symbol:
            ambiguous.add(probe)  # Avoid guessing when a probe maps to several genes.
        else:
            mapping[probe] = symbol

    for probe in ambiguous:
        mapping.pop(probe, None)

    return mapping
