"""
@brief  Демонстрационный прогон первого эшелона графиков по готовым артефактам:
logcpm_edger.csv, results_<TAG>.csv, deg_<TAG>.csv и маппингу Ensembl->symbol.
Ничего не пересчитывает: только чтение и отрисовка.
Контрольная точка: число значимых генов в results при порогах (FDR, |log2FC|)
должно равняться числу строк deg-файла; расхождение = рассинхрон порогов.
"""
import os

import pandas as pd
import matplotlib.pyplot as plt

from data_loader import infer_sample_groups
from enrichment import parse_gmt, load_id_mapping, map_symbols, ora_by_direction
from plotter import make_display_labels, plot_volcano, plot_heatmap, plot_pca,plot_enrichment_dotplot, plot_enrichment_network

TAG = "MY1-Fat_OM1"
OUT = rf"D:\bmstu\5semestr\КР_ТРПС\out\{TAG}"
LOGCPM_PATH = os.path.join(OUT, "logcpm_edger.csv")
RESULTS_PATH = os.path.join(OUT, f"results_{TAG}.csv")
DEG_PATH = os.path.join(OUT, f"deg_{TAG}.csv")
MAP_PATH = r"D:\книги&статьи\биология\данные_секвинирования\ensembl_to_gs.tsv"
GMT_PATH=r"D:\книги&статьи\биология\данные_секвинирования\idep_KEGG.gmt"

FDR, LFC_THR = 0.1, 2.0          # padj < 0.1 и |log2FC| >= log2(2) = 1
TOP_ANNOT, TOP_HEAT = 15, 50
TEST_GROUP, REF_GROUP = TAG.split('-')
HEAT_CONTRAST_ONLY = False       # True - heatmap только по образцам контраста
TOP_DOT= 20


def main() -> None:
    logcpm = pd.read_csv(LOGCPM_PATH, index_col=0)
    results = pd.read_csv(RESULTS_PATH, index_col=0)
    deg = pd.read_csv(DEG_PATH, index_col=0)
    mapping = load_id_mapping(MAP_PATH)

    labels = make_display_labels(
        results.index.union(deg.index).union(logcpm.index), mapping)

    mask = (results["padj"] < FDR) & (results["log2FC"].abs() >= LFC_THR)
    print(f"Значимых в results: {int(mask.sum())}; строк в deg: {len(deg)}")
    if int(mask.sum()) != len(deg):
        print("ВНИМАНИЕ: расхождение - проверьте пороги и колонку padj.")

    groups = infer_sample_groups(logcpm.columns)

    fig_v = plot_volcano(results, fdr_thr=FDR, lfc_thr=LFC_THR,
                         top_n=TOP_ANNOT, labels=labels,
                         title=f"Volcano: {TEST_GROUP} vs {REF_GROUP}")

    heat_logcpm = logcpm
    heat_groups = groups
    if HEAT_CONTRAST_ONLY:
        cols = [s for s in logcpm.columns
                if groups.get(s) in (TEST_GROUP, REF_GROUP)]
        heat_logcpm = logcpm.loc[:, cols]
        heat_groups = groups.reindex(cols)
    fig_h = plot_heatmap(heat_logcpm, deg, groups=heat_groups,
                         top_n=TOP_HEAT, labels=labels,
                         title=f"Top-{TOP_HEAT} DEG: {TEST_GROUP} vs {REF_GROUP}")

    fig_p = plot_pca(logcpm, groups=groups, title="PCA (all samples)")

    for fig, name in ((fig_v, "volcano"), (fig_h, "heatmap_top50"), (fig_p, "pca")):
        fig.savefig(os.path.join(OUT, f"{name}.png"), dpi=200, bbox_inches="tight")
        fig.savefig(os.path.join(OUT, f"{name}.svg"), bbox_inches="tight")


    # Фон - все протестированные гены в символах (не "все гены человека").
    if (GMT_PATH).split('\\')[-1][:4]=='idep':
        mapping = {g: g for g in results.index}
    else:
        mapping = load_id_mapping(MAP_PATH)
    gene_sets = parse_gmt(GMT_PATH)
    background = map_symbols(results.index, mapping)
    ora_df = ora_by_direction(deg, mapping, background, gene_sets)
    ora_df.to_csv(os.path.join(OUT, "ora_by_direction.csv"), sep=";", index=False)

    for d in ("Up", "Down"):
        sub = ora_df[ora_df["direction"] == d]
        n_sig = int((sub["qvalue"] < FDR).sum())
        print(f"[{d}] значимых путей: {n_sig}")
        if n_sig == 0:
            print(f"[{d}] графики пропущены: нет значимых путей.")
            continue

        fig_d = plot_enrichment_dotplot(sub, top_n=TOP_DOT,
                                        title=f"Enrichment dotplot ({d})")
        fig_d.savefig(os.path.join(OUT, f"dotplot_{d}.png"), dpi=200, bbox_inches="tight")
        fig_d.savefig(os.path.join(OUT, f"dotplot_{d}.svg"), bbox_inches="tight")

    plt.show()


if __name__ == "__main__":
    main()


