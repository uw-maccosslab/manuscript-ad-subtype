"""GO Biological Process enrichment through Enrichr (proteomics-toolkit), cached on disk.

The manuscript reports biological process terms by adjusted p-value, keeping terms with low
overlap: a term is dropped when half or more of its genes already appear in a more
significant term that was kept.
"""

import contextlib
import hashlib
import io
import json

import pandas as pd
import proteomics_toolkit as ptk

from . import config

LIBRARY = "GO_Biological_Process_2023"


def _cache_path(genes, library):
    digest = hashlib.sha1((library + "\n" + "\n".join(sorted(genes))).encode()).hexdigest()[:16]
    path = config.RESULTS_ROOT / "enrichr"
    path.mkdir(parents=True, exist_ok=True)
    return path / f"{library}_{digest}.json"


def enrichr(genes, library=LIBRARY):
    """All Enrichr terms for a gene list, as a DataFrame sorted by adjusted p-value."""
    genes = sorted({g for g in genes if isinstance(g, str) and g})
    cache = _cache_path(genes, library)
    if cache.exists():
        raw = json.loads(cache.read_text())
    else:
        cfg = ptk.EnrichmentConfig(enrichr_libraries=[library], pvalue_cutoff=1.0, top_n=10000, min_genes=5)
        with contextlib.redirect_stdout(io.StringIO()):
            raw = ptk.query_enrichr(genes, cfg, description="manuscript-ad-subtype")
        if not raw:
            raise RuntimeError(f"Enrichr returned nothing for {len(genes)} genes (network or service problem).")
        cache.write_text(json.dumps(raw))
    cfg = ptk.EnrichmentConfig(enrichr_libraries=[library], pvalue_cutoff=1.0, top_n=10000)
    table = ptk.parse_enrichr_results(raw, cfg)
    if table.empty:
        return table
    return table.sort_values("Adj_P_Value").reset_index(drop=True)


def low_overlap_terms(table, n=10, max_shared=0.5, alpha=0.05):
    """The ``n`` most significant terms, skipping any that mostly repeat a kept term's genes."""
    kept, kept_genes = [], []
    for _, row in table[table["Adj_P_Value"] < alpha].iterrows():
        genes = set(row["Genes"].split(";"))
        if any(len(genes & other) >= max_shared * len(genes) for other in kept_genes):
            continue
        kept.append(row)
        kept_genes.append(genes)
        if len(kept) == n:
            break
    return pd.DataFrame(kept)
