import os
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import gseapy as gp

CONTRASTS = [
    "acute_infected_vs_control",
    "chronic_infected_vs_control",
    "chronic_vs_acute_infected",
]

GMT_FILES = {
    "GO_BP": "refs/genesets/GO_BP_2023.gmt",
    "KEGG": "refs/genesets/KEGG_2019_Mouse.gmt",
}

os.makedirs("results_enrichment", exist_ok=True)

map_df = pd.read_csv("refs/gene_id_to_symbol.tsv", sep="\t", header=None, names=["ensembl", "symbol"])
id_map = dict(zip(map_df["ensembl"], map_df["symbol"]))
print(f"Loaded {len(id_map)} local gene symbol mappings.")

def plot_dotplot(df, title, out_path, top_n=15):
    sub = df.sort_values("Adjusted P-value").head(top_n).copy().iloc[::-1]
    sub["neglog10padj"] = -np.log10(np.maximum(sub["Adjusted P-value"].astype(float), 1e-300))
    sub["gene_count"] = sub["Genes"].apply(lambda s: len(str(s).split(";")) if pd.notna(s) and s else 0)
    sub["term_short"] = sub["Term"].str.slice(0, 60)

    fig, ax = plt.subplots(figsize=(9, 6))
    sc = ax.scatter(
        sub["neglog10padj"], sub["term_short"],
        s=sub["gene_count"] * 12 + 30,
        c=sub["neglog10padj"], cmap="viridis", alpha=0.85, edgecolors="k", linewidths=0.4
    )
    plt.colorbar(sc, ax=ax, label="-log10(adj p-value)")
    ax.set_xlabel("-log10(adjusted p-value)")
    ax.set_title(title, fontsize=12, fontweight="bold")
    ax.grid(axis="x", linestyle="--", alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_path, dpi=300)
    plt.close()

for ct in CONTRASTS:
    print(f"\n=== {ct} ===")
    df = pd.read_csv(f"results/DESeq2_{ct}_all.csv")
    df["ensembl_clean"] = df["gene_id"].astype(str).str.replace(r"\..*$", "", regex=True)
    df["symbol"] = df["ensembl_clean"].map(id_map).fillna(df["gene_id"])
    df.to_csv(f"results_enrichment/DESeq2_{ct}_annotated_all.csv", index=False)

    sig = df[df["status"] != "NS"].copy()
    sig.to_csv(f"results_enrichment/DESeq2_{ct}_annotated_sig.csv", index=False)

    # Symbol-labeled volcano plot
    p_df = df.dropna(subset=["padj", "log2FoldChange"]).copy()
    p_df["neglog10padj"] = -np.log10(np.maximum(p_df["padj"].astype(float), 1e-300))
    colors = {"Up": "#c53030", "Down": "#2b6cb0", "NS": "#b0b0b0"}
    fig, ax = plt.subplots(figsize=(8.5, 6))
    for st in ["NS", "Down", "Up"]:
        s = p_df[p_df["status"] == st]
        ax.scatter(s["log2FoldChange"], s["neglog10padj"], s=14, alpha=0.65, color=colors[st], label=f"{st} ({len(s)})")
    ax.axvline(1, ls="--", color="grey", lw=1); ax.axvline(-1, ls="--", color="grey", lw=1)
    ax.axhline(-np.log10(0.05), ls="--", color="grey", lw=1)
    for _, row in p_df[p_df["status"] != "NS"].sort_values("padj").head(12).iterrows():
        ax.annotate(row["symbol"], (row["log2FoldChange"], row["neglog10padj"]),
                    fontsize=7.5, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel("log2 Fold Change"); ax.set_ylabel("-log10(adjusted p-value)")
    ax.set_title(f"Volcano (Gene Symbols): {ct.replace('_', ' ')}", fontweight="bold")
    ax.legend()
    plt.tight_layout()
    plt.savefig(f"results_enrichment/Volcano_symbols_{ct}.png", dpi=300)
    plt.close()

    # Local offline gseapy enrichment (background = all tested symbols in dataset)
    gene_list = [str(g).upper() for g in sig["symbol"].unique() if not str(g).startswith("ENSMUSG")]
    bg_list = [str(g).upper() for g in df["symbol"].unique() if not str(g).startswith("ENSMUSG")]
    print(f"  Running offline gseapy on {len(gene_list)} DEGs (background: {len(bg_list)})...")

    for label, gmt_path in GMT_FILES.items():
        if not os.path.exists(gmt_path) or os.path.getsize(gmt_path) == 0:
            print(f"  [skip] {gmt_path} missing or empty")
            continue
        enr = gp.enrich(
            gene_list=gene_list,
            gene_sets=gmt_path,
            background=bg_list,
            outdir=None,
            verbose=False,
        )
        res = enr.results
        res.to_csv(f"results_enrichment/{label}_{ct}.csv", index=False)
        sig_terms = res[res["Adjusted P-value"] < 0.05]
        print(f"  {label}: {len(sig_terms)} significant terms (padj < 0.05)")
        if len(sig_terms) > 0:
            plot_dotplot(sig_terms, f"{label}: {ct.replace('_', ' ')}",
                         f"results_enrichment/{label}_dotplot_{ct}.png")

print("\nDone! Check results_enrichment/")
