"""Extract Dataset S5 (ES-ranked genes per label) from the article PDF (supplementary Dataset S5 pages).

Dataset S5 is printed as a 7-column table ('ES Rank', Ep_1, Gc_1..Gc_5) on PDF pages 144-453 of the
MHR submission. Long gene names overflow their cell, so neighbouring names can be fused in the text layer
(e.g. 'Csgalnact1Kcnip4'). Fused tokens are split into valid gene symbols of the CellRanger reference.
Usage: python py/extract_dataset_s5.py <article.pdf> <features.tsv.gz> <out.tsv> [top_n]
"""
import re, sys
from functools import lru_cache
import pandas as pd
import pypdfium2 as pdfium

FIRST_PAGE, LAST_PAGE = 144, 453
COLS = ["ES_rank", "Ep_1", "Gc_1", "Gc_2", "Gc_3", "Gc_4", "Gc_5"]


def split_fused(token, genes):
    @lru_cache(None)
    def seg(i):
        if i == len(token):
            return [[]]
        out = []
        for j in range(i + 1, len(token) + 1):
            if token[i:j] in genes:
                out += [[token[i:j]] + r for r in seg(j)]
        return out
    sols = [s for s in seg(0) if len(s) > 1]
    return min(sols, key=len) if sols else [token]


def extract(pdf_path, features_path):
    genes = set(pd.read_csv(features_path, sep="\t", header=None)[1])
    pdf = pdfium.PdfDocument(pdf_path)
    rows, unresolved = [], []
    for p in range(FIRST_PAGE, LAST_PAGE + 1):
        for line in pdf[p - 1].get_textpage().get_text_range().split("\r\n"):
            tk = line.split()
            if not tk or not re.fullmatch(r"\d+", tk[0]):
                continue
            cells = []
            for x in tk[1:]:
                cells += [x] if x in genes else split_fused(x, genes)
            (rows if len(cells) == 6 else unresolved).append([int(tk[0])] + cells)
    df = pd.DataFrame(rows, columns=COLS).sort_values("ES_rank")
    return df, unresolved


if __name__ == "__main__":
    df, bad = extract(sys.argv[1], sys.argv[2])
    if len(sys.argv) > 4:
        df = df[df.ES_rank < int(sys.argv[4])]
    df.to_csv(sys.argv[3], sep="\t", index=False)
    print(f"{len(df)} ranks written; {len(bad)} rows unresolved (clipped long names):", [b[0] for b in bad])
