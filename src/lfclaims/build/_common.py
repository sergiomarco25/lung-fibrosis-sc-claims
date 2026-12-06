"""Helpers shared by this field's loaders: 10x readers from tar archives, the author-label -> cell-class rules, and
the final obs layout. Not a dataset (the leading underscore keeps it out of the pipeline's dataset list)."""
import gzip
import io
import re

import numpy as np
import pandas as pd

OBS = ["dataset", "donor", "sample", "region", "disease", "disease_raw", "sex", "age", "pmi", "stage",
       "author_cell_type", "species", "age_group", "smoking"]

# Author label -> cell class, by ordered regular expressions on the lower-cased label (first match wins). One rule set
# for every dataset of the field, so the same name always lands in the same class; each loader's AUTHOR_TO_CLASS is
# built from its own labels with it and printed, and harmonise checks it against marker genes.
CLASS_RULES = [
    (r"multiplet|doublet|low.?qual|unassigned|^unknown|^nan$|ambient|^mixed", None),
    (r"prolif|mki67|top2a|cycling", None),   # mixed lineages: excluded from classes (kept as author labels)
    (r"aberrant.?basaloid|krt5-/krt17\+|krt8.?adi|\badi\b|transitional|datp|pats|krt17\+|translational at1",
     "Transitional epithelial"),
    (r"\bat1\b|ati\b|at1 |(?<!dc )(?<!dc_)type 1|ai cells|alveolar type i\b|at1-like", "AT1"),
    (r"\bat2\b|atii\b|at2 |(?<!dc )(?<!dc_)type 2|aii cells|alveolar type ii", "AT2"),
    (r"basal", "Basal"),
    (r"ciliat", "Ciliated"),
    (r"club|secretory|goblet|scgb|muc5b|serous|mucous", "Secretory"),
    (r"pnec|neuroendocrine|ionocyte|tuft|epithel", "Epithelial (other)"),
    (r"myofib|myofb", "Myofibroblasts"),
    (r"smooth|\bsmc|airway sm|vascular sm", "Smooth muscle"),
    (r"pericyte", "Pericytes"),
    (r"mesothel", "Mesothelial"),
    (r"fibroblast|\bfb\b|plin2\+ fb|has1|adventitial|lipofib|matrix fib|mesenchym", "Fibroblasts"),
    (r"lymphatic|\blec", "Lymphatic endothelial"),
    (r"^cap\d|^cap$|arteriol|venule|endotheli|\bvec|\bcec|capillar|arterial|artery|venous|vein|^ve_|\bve\b|gcap|acap|aerocyte|vascular", "Endothelial"),
    (r"macrophage|\bam\b|am \(|\bims?\b|alveolar mac|^mdm|^mono-?mac", "Macrophages"),
    (r"monocyte|^mono|cmonocyte|ncmonocyte", "Monocytes"),
    (r"\bdc|modc|dendritic|langerhans|cdc|pdc", "Dendritic cells"),
    (r"mast|basophil", "Mast cells"),
    (r"neutrophil|granulocyte", "Neutrophils"),
    (r"plasma", "Plasma cells"),
    (r"\bb\b|b.?cell|b-lymph|^b_|b lymph", "B cells"),
    (r"\bnk\b|natural killer|^nk|ilc", "NK cells"),
    (r"\bt\b|t.?cell|t-lymph|^t_|cd4|cd8|treg|t_regulatory|nkt|themis|gamma.?delta|mait|t lymph", "T cells"),
    (r"immune|myeloid|lymphoid", "Immune (other)"),
]


def label_to_class(label):
    s = str(label).strip().lower()
    for pat, cls in CLASS_RULES:
        if re.search(pat, s):
            return cls
    return None


def author_map(labels, target):
    """Fill the loader's AUTHOR_TO_CLASS (target, in place) from its labels with CLASS_RULES; print the map."""
    target.clear()
    for lab in sorted(pd.unique(pd.Series(labels).astype(str))):
        c = label_to_class(lab)
        if c is not None:
            target[lab] = c
    unmapped = sorted(set(pd.unique(pd.Series(labels).astype(str))) - set(target))
    print("AUTHOR_TO_CLASS:", target, flush=True)
    print("labels left unmapped (excluded):", unmapped, flush=True)
    return target


def read_mtx_triplet(read):
    """read(kind) -> bytes for kind in matrix/barcodes/features(genes); returns (cells x genes CSR, barcodes, genes)."""
    import scipy.io
    m = scipy.io.mmread(io.BytesIO(_gunzip(read("matrix")))).T.tocsr()
    b = pd.read_csv(io.BytesIO(_gunzip(read("barcodes"))), sep="\t", header=None)[0].astype(str).values
    f = pd.read_csv(io.BytesIO(_gunzip(read("features"))), sep="\t", header=None)
    sym = f[1] if f.shape[1] > 1 else f[0]
    return m, b, sym.astype(str).values


def _gunzip(b):
    return gzip.decompress(b) if b[:2] == b"\x1f\x8b" else b


def finish(parts, obs_parts, genes_list, dataset, union=False):
    """Stack per-sample matrices (same genes, or the union when union=True) into an AnnData with the field's obs."""
    import anndata as ad
    import scipy.sparse as sp
    if union:
        allg = pd.Index(sorted(set().union(*[set(g) for g in genes_list])))
        fixed = []
        for m, g in zip(parts, genes_list):
            g = pd.Index(g)
            keep = ~g.duplicated()
            m = m[:, np.where(keep)[0]]
            idx = allg.get_indexer(g[keep])
            coo = m.tocoo()
            fixed.append(sp.csr_matrix((coo.data, (coo.row, idx[coo.col])), shape=(m.shape[0], len(allg))))
        parts, genes = fixed, allg
    else:
        genes = pd.Index(genes_list[0])
        for g in genes_list[1:]:
            assert list(g) == list(genes), "gene lists differ between samples"
    X = sp.vstack(parts, format="csr")
    X.data = np.rint(X.data).astype(np.float32)
    obs = pd.concat(obs_parts)
    obs["dataset"] = dataset
    for c in OBS:
        if c not in obs:
            obs[c] = np.nan if c in ("age", "pmi", "stage") else "unknown"
    a = ad.AnnData(X, obs=obs, var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    a.obs_names_make_unique()
    return a


def summary(a):
    d = a.obs.groupby("donor", observed=True).first()
    print(f"{a.n_obs} cells, {a.n_vars} genes, {d.shape[0]} donors/animals", flush=True)
    print(pd.crosstab(d["disease"], d["stage"].fillna(-1)) if d["stage"].notna().any() else d["disease"].value_counts(),
          flush=True)
