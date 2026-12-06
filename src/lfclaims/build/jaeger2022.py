"""jaeger2022: Jaeger et al. 2022, bronchial brushings of fibrotic ILD patients (UIP vs non-UIP), NCBI GEO GSE141939
(raw/jaeger2022/GSE141939_Brushes.processed.{mtx,genes,barcodes}.tsv.gz: genes x cells integer counts of the cells the
authors kept, barcodes "BR0nn__<barcode>"; GSE141939_series_matrix.txt.gz: group, age, sex, smoking per brush).

Donors: one brush per patient, donor = brush id (15: 9 UIP, 6 non-UIP); ids "jaeger_BR0nn".
Disease (rule 2026-12-03): group UIP -> IPF; nonUIP -> ILD_other. There are no healthy controls, so this dataset
enters only patient-vs-patient (IPF vs ILD_other) contrasts. Region `airway` (bronchial brushings, not parenchyma).
Age, sex (m/f -> male/female) and smoking (never / ex) from the series matrix. Cells: the authors' processed matrix
(already filtered), no further filter. No author cell labels released: classes from the engine's marker clustering.
"""
import numpy as np
import pandas as pd

from oktopy.config import RAW
from lfclaims.build import _common as C
from lfclaims.build import _geo as G

D = RAW / "jaeger2022"
AUTHOR_TO_CLASS = {}
DISEASE = {"UIP": "IPF", "nonUIP": "ILD_other"}


def load():
    import scipy.io
    s = G.series_table(D / "GSE141939_series_matrix.txt.gz").set_index("title")
    m = scipy.io.mmread(str(D / "GSE141939_Brushes.processed.mtx.gz")).T.tocsr()
    b = pd.read_csv(D / "GSE141939_Brushes.processed.barcodes.tsv.gz", header=None)[0].astype(str).values
    g = pd.read_csv(D / "GSE141939_Brushes.processed.genes.tsv.gz", sep="\t", header=None)
    sym = (g[1] if g.shape[1] > 1 else g[0]).astype(str).values
    assert m.shape == (len(b), len(sym)), (m.shape, len(b), len(sym))
    brush = pd.Series(b).str.split("__").str[0].values
    r = s.reindex(brush)
    assert r["group"].notna().all(), "barcodes of brushes missing from the series matrix"
    obs = pd.DataFrame({
        "donor": "jaeger_" + brush, "sample": brush, "region": "airway",
        "disease": r["group"].map(DISEASE).values, "disease_raw": r["group"].values,
        "sex": r["sex"].map({"m": "male", "f": "female"}).values, "age": r["age"].astype(float).values,
        "species": "human", "smoking": r["smoking"].values,
    }, index=b)
    a = C.finish([m], [obs], [sym], "jaeger2022")
    C.summary(a)  # no author labels: AUTHOR_TO_CLASS stays empty and the engine labels classes by markers
    return a
