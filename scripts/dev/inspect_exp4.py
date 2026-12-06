import tarfile, zipfile, io, os, gzip
R=os.path.expanduser("~/notebooks/lung_fibrosis_claims/raw/")
with tarfile.open(R+"moos2024/GSE247520_processed.tar.gz") as t:
    for m in t:
        z=zipfile.ZipFile(io.BytesIO(t.extractfile(m).read()))
        print("==", m.name)
        for i in z.infolist(): print("  ", i.filename, i.file_size)
        for i in z.infolist():
            if "barcodes" in i.filename or "features" in i.filename or "genes" in i.filename:
                b=z.read(i.filename); b=gzip.decompress(b) if b[:2]==b"\x1f\x8b" else b
                print("   ", i.filename, b.decode()[:200].replace("\n"," | "), len(b.splitlines())); 
