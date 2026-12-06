cd ~/notebooks/lung_fibrosis_claims/raw
for t in reyfman2019/GSE122960_RAW.tar ediga2025/GSE279404_RAW.tar truchi2025/GSE234197_RAW.tar peyser2019/GSE129605_RAW.tar aran2019/GSE111664_RAW.tar; do echo "== $t"; tar tf $t | head -40; echo "n=$(tar tf $t | wc -l)"; done
echo "== ediga meta"; zcat ediga2025/GSE279404_All_metadata.csv.gz | head -3
for f in strunz2020/GSE141259_WholeLung_cellinfo.csv.gz strunz2020/GSE141259_HighResolution_cellinfo.csv.gz; do echo "== $f"; zcat $f | head -3; done
echo "== strunz wholelung samples"; zcat strunz2020/GSE141259_WholeLung_cellinfo.csv.gz | python3 -c "
import sys,csv,collections
r=csv.reader(sys.stdin); h=next(r); print(h)
rows=list(r)
for col in h[1:]:
    i=h.index(col); c=collections.Counter(x[i] for x in rows)
    if len(c)<60: print(col, len(c), c.most_common(40))
"
for g in adams2020/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz; do echo "== adams"; zcat $g | python3 -c "
import sys,csv,collections
r=csv.reader(sys.stdin, delimiter='\t'); h=next(r); rows=list(r)
d={}
for x in rows: d[x[7]]=x[6]
print(collections.Counter(d.values()))
for col in ['CellType_Category','Manuscript_Identity']:
    i=h.index(col); print(col, collections.Counter(x[i] for x in rows).most_common(50))
"; done
