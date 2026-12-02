#!/usr/bin/env python3
"""Summarise skani search hits of bins against IMG/M genomes.

Per bin:
  * hits are ranked by score = ANI * query AF / 100
  * species-level hits: ANI >= 95 and query AF >= 50  (GTDB-style species rule)
  * the consensus taxonomy is the lowest common ancestor (LCA) of all
    species-level hits; placeholder labels ("Pseudomonas sp.",
    "Bacteria bacterium", blanks) are ignored when building it
  * without species-level hits, the best hit with ANI >= 85 and
    query AF >= 50 gives a tentative genus

Outputs:
  skani_hits_annotated.tsv   every hit joined to IMG taxonomy, with score and flags
  bin_classification_img.tsv one row per bin
"""
import argparse
import os
import re

import pandas as pd

RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species"]
SPECIES_ANI, GENUS_ANI, MIN_QAF = 95.0, 85.0, 50.0
PLACEHOLDER = re.compile(r"(\bsp\.?$|\bbacterium$|^unclassified|^uncultured|^candidate division|^$)",
                         re.IGNORECASE)


def informative(value):
    return isinstance(value, str) and not PLACEHOLDER.search(value.strip())


def lca(df):
    """Rank-by-rank agreement over informative labels; stop at first conflict."""
    out = {r: "" for r in RANKS}
    for r in RANKS:
        vals = {v.strip() for v in df[r] if informative(v)}
        if len(vals) == 1:
            out[r] = vals.pop()
        elif len(vals) > 1:
            break
        # no informative value at this rank: leave blank, keep going
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skani", required=True)
    ap.add_argument("--tax", required=True)
    ap.add_argument("--bins", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    hits = pd.read_csv(a.skani, sep="\t")
    hits.columns = [c.strip() for c in hits.columns]
    tax = pd.read_csv(a.tax, sep="\t", dtype=str).fillna("")

    hits["bin"] = hits["Query_file"].map(lambda p: re.sub(r"\.fa$", "", os.path.basename(p)))
    hits = hits.merge(tax, left_on="Ref_file", right_on="fasta", how="left")
    if hits["taxon_oid"].isna().any():
        raise SystemExit("Some skani reference paths are missing from the taxonomy table")

    hits["score"] = hits["ANI"] * hits["Align_fraction_query"] / 100
    hits["species_level"] = (hits["ANI"] >= SPECIES_ANI) & (hits["Align_fraction_query"] >= MIN_QAF)
    hits["genus_level"] = (hits["ANI"] >= GENUS_ANI) & (hits["Align_fraction_query"] >= MIN_QAF)
    hits = hits.sort_values(["bin", "score"], ascending=[True, False])
    hits["rank_in_bin"] = hits.groupby("bin").cumcount() + 1

    keep = ["bin", "rank_in_bin", "taxon_oid", "taxon_display_name", "ANI",
            "Align_fraction_query", "Align_fraction_ref", "score", "species_level",
            "genus_level", *RANKS, "ncbi_taxon_id", "seq_status", "Ref_file"]
    hits[keep].to_csv(os.path.join(a.out, "skani_hits_annotated.tsv"), sep="\t", index=False)

    all_bins = sorted(re.sub(r"\.fa$", "", f) for f in os.listdir(a.bins) if f.endswith(".fa"))
    rows = []
    for b in all_bins:
        h = hits[hits["bin"] == b]
        row = {"bin": b, "n_hits": len(h)}
        if h.empty:
            row["classification_level"] = "no_hit (<~80% ANI to all IMG genomes)"
            rows.append(row)
            continue
        best = h.iloc[0]
        sp = h[h["species_level"]]
        if not sp.empty:
            level = "species"
            cons = lca(sp)
            if not cons["species"]:
                level = "species-cluster (LCA unresolved at species)"
        elif best["genus_level"]:
            level = "genus (tentative)"
            cons = {r: (best[r] if r not in ("species",) else "") for r in RANKS}
        else:
            level = "no close relative (best hit below genus threshold)"
            cons = {r: "" for r in RANKS}
        row.update({
            "classification_level": level,
            **{f"consensus_{r}": cons[r] for r in RANKS},
            "n_species_level_hits": len(sp),
            "species_labels_in_hits": "; ".join(sorted({s for s in sp["species"] if s})),
            "best_hit_taxon_oid": best["taxon_oid"],
            "best_hit_name": best["taxon_display_name"],
            "best_hit_ANI": best["ANI"],
            "best_hit_AF_query": best["Align_fraction_query"],
            "best_hit_AF_ref": best["Align_fraction_ref"],
            "max_ANI_any_hit": h["ANI"].max(),
        })
        rows.append(row)

    summary = pd.DataFrame(rows)
    summary.to_csv(os.path.join(a.out, "bin_classification_img.tsv"), sep="\t", index=False)
    print(summary["classification_level"].value_counts().to_string())


if __name__ == "__main__":
    main()
