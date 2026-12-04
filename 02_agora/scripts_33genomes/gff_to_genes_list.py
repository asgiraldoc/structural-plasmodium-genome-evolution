#!/usr/bin/env python3
"""GFF3 (Companion) -> genes.<ID>.list (chr, start, end, strand 1/-1, geneID), mismo formato que agoraHP/data.
Solo conserva genes cuyo ID esta en el proteoma (para que coincida con OrthoFinder)."""
import re, sys
gff, faa, out = sys.argv[1:4]
ids = {l[1:].split()[0] for l in open(faa) if l.startswith(">")}
n = 0
with open(gff) as g, open(out, "w") as o:
    for l in g:
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] not in ("gene", "pseudogene"): continue
        m = re.search(r"(?:^|;)ID=([^;]+)", f[8])
        if not m or m.group(1).replace(":pseudogene","") not in ids: continue
        chrom = re.sub(r"_\d+$", "", f[0])          # Pfragile_chr01_816198 -> Pfragile_chr01
        o.write(f"{chrom}\t{f[3]}\t{f[4]}\t{'1' if f[6]=='+' else '-1'}\t{m.group(1).replace(':pseudogene','')}\n"); n += 1
print(f"{out}: {n} genes de {len(ids)} proteinas")
