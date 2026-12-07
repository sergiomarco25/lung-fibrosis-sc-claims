"""Consensus statements: the 416 claims grouped by hand into statements, human and mouse kept apart.

Writes claims/consensus_statements.tsv (read by `oktopy store`). Each statement lists its supporting (and opposing)
claims, a verdict set by hand from the ratings of those claims, and the evidence text: a note plus the ratings of the
supporting claims counted from claims/store/claim_rating.tsv (so the counts follow the current round).
Run in the project folder: python -I scripts/dev/consensus.py
Verdicts: supported, partly supported, inconclusive, contradicted, not yet tested.
"""
import csv
from collections import Counter

# id, statement, short, supporting, opposing, verdict, note
S = [
    # ---------------------------------------------------------------- human
    ("CS-H01", "In human IPF and fibrotic ILD the alveolar epithelium is lost: AT1 and AT2 cells make up a smaller share of epithelial cells",
     "loss of AT1 and AT2 cells (human)",
     "adams2020-C04 habermann2020-C04 mayr2021-C09 adams2020-C05 mayr2021-C10 morse2019-C10 habermann2020-C29", "",
     "supported", "Lower AT1 and AT2 shares replicate across the human lung datasets with high certainty."),
    ("CS-H02", "Airway-type epithelium expands into the fibrotic human lung (bronchiolisation): basal, ciliated, goblet, club and SCGB3A2+ secretory cells make up a larger share",
     "airway cells expand (human)",
     "adams2020-C01 habermann2020-C01 morse2019-C06 adams2020-C02 morse2019-C07 mayr2021-C15 adams2020-C03 morse2019-C08 morse2019-C09 habermann2020-C02 vannan2025-C01 strunz2020-C31", "",
     "supported", "Shares of basal, ciliated, goblet, club and SCGB3A2+ cells among epithelial cells are higher in IPF/ILD; Morse's basal share of all cells is the one inconclusive test."),
    ("CS-H03", "An aberrant KRT5-/KRT17+ basaloid (PATS-like) epithelial state appears in human IPF and is nearly absent from control lungs",
     "aberrant basaloid cells appear (human)",
     "adams2020-C07 adams2020-C10 adams2020-C11 adams2020-C13 habermann2020-C03 habermann2020-C11 kobayashi2020-C19 mayr2021-C11 strunz2020-C30 choi2020-C29 mayr2021-C13 vannan2025-C12", "",
     "supported", "The basaloid share is higher in IPF/ILD wherever basaloid labels pass the marker check (moderate certainty, several tests on transferred labels); the DATP-like claim choi2020-C29 is inconclusive."),
    ("CS-H04", "Aberrant basaloid cells carry a matrix/EMT, p53-senescence and IPF-biomarker programme (MMP7, ITGB6, COL1A1, SOX4/SOX9, CDKN1A)",
     "basaloid programme (human)",
     "adams2020-C08 adams2020-C09 habermann2020-C12 habermann2020-C13 habermann2020-C14 kobayashi2020-C20 kobayashi2020-C21 kobayashi2020-C22 kobayashi2020-C24 kobayashi2020-C25 vannan2025-C18 vannan2025-C19", "",
     "partly supported", "The marker genes are higher in basaloid cells than in the other epithelial cells, but only part of each named gene set reproduces (mostly Partly supported)."),
    ("CS-H05", "Alveolar epithelial cells of fibrotic lungs change expression: KRT17, SFN/TNC and CHI3L1 rise, CRTAC1 and NR1D1 fall",
     "alveolar epithelial expression changes (human)",
     "mayr2021-C01 mayr2021-C22 mayr2021-C31 reyfman2019-C05 reyfman2019-C22 habermann2020-C21 adams2020-C06 habermann2020-C24 habermann2020-C25", "reyfman2019-C16",
     "supported", "The named genes change as stated in AT1/AT2 pseudobulk across datasets; the one exception is the Wnt target AXIN2, which is not higher (contradicted in vannan2025)."),
    ("CS-H06", "A CTHRC1+ pathologic fibroblast state with the highest collagen and matrix genes (COL1A1, POSTN, TNC, COMP) appears in human IPF",
     "CTHRC1+ fibroblasts and matrix genes (human)",
     "tsukui2020-C15 tsukui2020-C16 tsukui2020-C17 tsukui2020-C22 tsukui2020-C23 morse2019-C23 morse2019-C24 adams2020-C19 mayr2021-C03 adams2020-C18", "",
     "supported", "CTHRC1+ fibroblasts are a larger share of fibroblasts in human ILD, and the matrix genes are up in IPF fibroblasts and myofibroblasts with high certainty."),
    ("CS-H07", "Fibroblasts and their substates (ACTA2+ myofibroblasts, PLIN2+, HAS1-high) make up a larger share of cells in fibrotic lungs, at the expense of alveolar fibroblasts",
     "fibroblast shares (human)",
     "habermann2020-C06 morse2019-C05 habermann2020-C07 habermann2020-C08 habermann2020-C09 habermann2020-C10 tsukui2020-C20", "",
     "inconclusive", "Shares of fibroblasts and their substates do not replicate consistently: fibroblast capture differs between tissue dissociation protocols, and transferred myofibroblast, PLIN2+ and HAS1hi labels rarely pass the marker check."),
    ("CS-H08", "SPP1+ profibrotic macrophages expand in human IPF/ILD and replace FABP4+ alveolar macrophages",
     "SPP1+ macrophages replace FABP4+ (human)",
     "morse2019-C14 morse2019-C15 reyfman2019-C01 reyfman2019-C24 adams2020-C25 mayr2021-C04 morse2019-C11 vannan2025-C25 vannan2025-C22", "",
     "supported", "Higher SPP1+ and lower FABP4hi shares among macrophages in 6 datasets (3 author-labelled, 3 transferred); moderate certainty."),
    ("CS-H09", "Macrophages of fibrotic lungs express profibrotic genes (SPP1, CHI3L1, MERTK, IL1RN, MMP9, MHC class II, MAFB) and less FABP4",
     "profibrotic macrophage genes (human)",
     "reyfman2019-C03 reyfman2019-C04 reyfman2019-C06 reyfman2019-C07 mayr2021-C05 mayr2021-C06 mayr2021-C07 morse2019-C19 morse2019-C20 morse2019-C21 morse2019-C26 aran2019-C13 aran2019-C14 morse2019-C25", "aran2019-C15",
     "supported", "SPP1, CHI3L1, IL1RN, MMP9, MERTK and MAFB are up in macrophage pseudobulk with high or moderate certainty; MHC class II, TGM2 and MRC1 are inconclusive; CX3CR1, proposed from mouse as a marker of these macrophages, is lower in human fibrotic lungs in 4 of 4 datasets."),
    ("CS-H10", "The macrophage shift is the same in IPF and in other causes of lung fibrosis",
     "IPF vs other ILD macrophages (human)",
     "reyfman2019-C25", "",
     "contradicted", "The SPP1+ macrophage share is higher in IPF than in other fibrotic ILD in 4 datasets (log-odds CI 0.16 to 0.95, I2 0%)."),
    ("CS-H11", "COL15A1+ systemic venous / peribronchial endothelial cells expand in the human fibrotic lung",
     "COL15A1+ endothelium expands (human)",
     "adams2020-C14 adams2020-C15 truchi2025-C21 vannan2025-C05", "",
     "supported", "COL15A1+ endothelial cells are a larger share of endothelial cells in IPF with high certainty."),
    ("CS-H12", "Lymphocytes shift in IPF: more regulatory T cells among T cells and fewer NK cells, while T, B and plasma cell shares change little",
     "lymphocyte shifts (human)",
     "adams2020-C24 morse2019-C13 morse2019-C17 adams2020-C23", "",
     "partly supported", "More Tregs and fewer NK cells replicate; the no-difference claim for T, B and plasma cells and the Langerhans DC increase are inconclusive."),
    ("CS-H13", "An activated SSTR2+/CFHR1+ pericyte state, and more pericytes, mark the fibrotic human lung",
     "activated pericytes (human)",
     "mayr2021-C23 mayr2021-C24 mayr2021-C26 tsukui2020-C19 mayr2021-C27 mayr2021-C28", "",
     "partly supported", "The activated pericyte state is enriched in ILD (low certainty) and its gene programme partly reproduces; the pericyte share is inconclusive and the trajectory and imaging claims are untested."),
    ("CS-H14", "IPF genetic risk acts through epithelial cells: risk loci are eQTLs mainly in AT2, transitional and secretory cells (DSP, MUC5B, KANSL1)",
     "genetic risk in epithelial cells (human)",
     "natri2024-C17 natri2024-C19 natri2024-C20 natri2024-C21 natri2024-C22 natri2024-C23", "",
     "not yet tested", "eQTL and colocalisation claims need donor genotypes, which the harmonised datasets do not carry."),
    ("CS-H15", "The fibrotic lung is reorganised into transitional epithelial, fibrotic and immune niches, already in minimally remodelled regions",
     "tissue niches (human, spatial)",
     "vannan2025-C09 vannan2025-C10 vannan2025-C11 vannan2025-C12 vannan2025-C14 vannan2025-C15 vannan2025-C16", "",
     "not yet tested", "Niche and graded-region claims need spatial neighbourhoods and region-level units, which the engine's templates do not test yet."),
    # ---------------------------------------------------------------- mouse
    ("CS-M01", "After bleomycin, AT2 cells pass through a Krt8+ transitional state (ADI / DATP / PATS) that expands at the fibrotic peak",
     "Krt8+ transitional state expands (mouse)",
     "choi2020-C01 kobayashi2020-C06 strunz2020-C08 strunz2020-C07 strunz2020-C09 kobayashi2020-C04 choi2020-C02 strunz2020-C10", "",
     "supported", "The Krt8+ ADI/DATP/PATS share is higher after bleomycin in the mouse datasets (moderate certainty, transferred labels in part)."),
    ("CS-M02", "The mouse transitional cells carry p53/senescence, hypoxia, interferon and profibrotic programmes and low AT1 identity",
     "transitional-state programme (mouse)",
     "choi2020-C03 choi2020-C04 choi2020-C05 choi2020-C06 choi2020-C07 choi2020-C23 choi2020-C24 kobayashi2020-C12 kobayashi2020-C13 strunz2020-C15 strunz2020-C17", "",
     "supported", "The programme genes are higher in transitional cells than in the other epithelial cells in 4 datasets; certainty is low because the labels are transferred."),
    ("CS-M03", "After bleomycin AT2 cells shift to primed / activated states with less AT2 identity and more inflammatory genes",
     "AT2 activation (mouse)",
     "choi2020-C08 choi2020-C09 strunz2020-C11 choi2020-C10", "",
     "supported", "Lower AT2 identity genes and higher inflammatory genes in AT2 cells after bleomycin replicate; the activated AT2 share is inconclusive."),
    ("CS-M04", "Cthrc1+ pathologic fibroblasts with the highest collagen expression arise after bleomycin while alveolar fibroblasts decline; Acta2+ myofibroblasts form transiently",
     "Cthrc1+ fibroblasts (mouse)",
     "tsukui2020-C01 tsukui2020-C09 tsukui2020-C10 tsukui2020-C14 tsukui2020-C28 tsukui2020-C04 strunz2020-C04", "",
     "supported", "Cthrc1+ fibroblasts expand and carry the matrix genes after bleomycin (moderate to high certainty); the Acta2+ myofibroblast share rises at very low certainty."),
    ("CS-M05", "Macrophages expand after bleomycin and shift from resident alveolar to monocyte-derived, profibrotic subsets",
     "macrophage expansion and shift (mouse)",
     "aran2019-C04 peyser2019-C08 truchi2025-C06 aran2019-C08 truchi2025-C14 truchi2025-C05 aran2019-C07 strunz2020-C03 strunz2020-C05 choi2020-C13", "",
     "partly supported", "More macrophages, fewer resident alveolar macrophages and the profibrotic genes replicate; Arg1+ and Mfge8+ states rise at low certainty; the shares of monocyte-derived (AM3), C2/C3 and interstitial macrophages are inconclusive."),
    ("CS-M06", "Lung capillaries are remodelled after bleomycin: Lrg1 rises, Lrg1+ and Col15a1+ (sCap, systemic venous) endothelial cells appear and gCap express angiogenic genes",
     "capillary remodelling (mouse)",
     "truchi2025-C13 truchi2025-C16 truchi2025-C17 truchi2025-C18 truchi2025-C09 truchi2025-C11 truchi2025-C19 truchi2025-C20 truchi2025-C08 truchi2025-C10 truchi2025-C12", "",
     "supported", "Lrg1 and the angiogenic programme are up in endothelial cells after bleomycin (high certainty); the sCap and Lrg1+ subpopulation claims are inconclusive or untested (no mouse endothelial reference)."),
    ("CS-M07", "Ageing delays resolution of bleomycin fibrosis: old mice keep fibrotic and inflammatory endothelial programmes longer",
     "ageing delays resolution (mouse)",
     "truchi2025-C31 truchi2025-C32 truchi2025-C33 truchi2025-C34 truchi2025-C35 truchi2025-C36 truchi2025-C15 truchi2025-C29 truchi2025-C30 truchi2025-C01", "",
     "partly supported", "The old-versus-young gCap differences reproduce in the source data only (very low certainty); the later peaks in old mice are inconclusive."),
    ("CS-M08", "Immune cells enter the lung early after bleomycin: T cells, dendritic cells and monocytes",
     "early immune influx (mouse)",
     "strunz2020-C01 peyser2019-C09 strunz2020-C02 peyser2019-C10", "",
     "partly supported", "The dendritic cell increase replicates (low certainty); the early T cell increase is inconclusive; monocyte and proliferating myeloid claims are untested."),
    # ---------------------------------------------------------------- across species
    ("CS-X01", "The mouse Krt8+ transitional cells and the human KRT5-/KRT17+ basaloid cells are the same injury-induced state",
     "mouse transitional = human basaloid",
     "strunz2020-C32 choi2020-C30", "",
     "not yet tested", "Cross-species claims need ortholog-matched tests, which this project does not run (each claim is tested in its own species)."),
    ("CS-X02", "A conserved capillary signature (pro-angiogenic genes up; FOXF1, SMAD6, GATA2, EPAS1 down) is shared by bleomycin mice and human IPF",
     "conserved capillary signature",
     "truchi2025-C23 truchi2025-C24", "",
     "supported", "Both directions of the sCap signature reproduce (high certainty)."),
]

VSHORT = {"Supported": "Supported", "Partly supported": "Partly supported", "Inconclusive": "Inconclusive",
          "Contradicted": "Contradicted", "Untested": "Untested", "No effect": "No effect"}


def main():
    rating = {r["claim_id"]: r for r in csv.DictReader(open("claims/store/claim_rating.tsv"), delimiter="\t")}
    claims = {r["id"] for r in csv.DictReader(open("claims/claims.tsv"), delimiter="\t")}
    rows = []
    for sid, st, short, sup, opp, verdict, note in S:
        sup, opp = sup.split(), opp.split()
        missing = [c for c in sup + opp if c not in claims]
        assert not missing, (sid, missing)
        cnt = Counter(rating.get(c, {}).get("verdict") or "Untested" for c in sup)
        tally = ", ".join(f"{n} {v}" for v, n in sorted(cnt.items(), key=lambda x: -x[1]))
        ev = f"{note} Supporting claims: {tally}." + (f" Opposing: {', '.join(opp)} ({', '.join((rating.get(c, {}).get('verdict') or 'Untested') for c in opp)})." if opp else "")
        rows.append(dict(id=sid, statement=st, short=short, supporting_claims=";".join(sup),
                         opposing_claims=";".join(opp), our_evidence=ev, verdict=verdict))
    with open("claims/consensus_statements.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    used = {c for r in rows for c in r["supporting_claims"].split(";") + r["opposing_claims"].split(";") if c}
    print(f"{len(rows)} statements, {len(used)} claims grouped")


if __name__ == "__main__":
    main()
