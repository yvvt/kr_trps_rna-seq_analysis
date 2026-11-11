"""
@brief  Модуль визуализации (первый эшелон): volcano plot, heatmap топ-N DEG,
PCA scatter. Функции возвращают matplotlib.figure.Figure для встраивания
в PyQt5 (FigureCanvasQTAgg) и для сохранения в файл.
Слой отображения: подписи генов - символы HGNC через маппинг Ensembl->symbol;
все вычисления остаются на Ensembl ID.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
import seaborn as sns
from sklearn.decomposition import PCA
import re

try:
    from adjustText import adjust_text
    _HAS_ADJUSTTEXT = True
except ImportError:
    _HAS_ADJUSTTEXT = False

PAL = {"up": "#D62728", "down": "#1F77B4", "ns": "#BFBFBF"}
_RC = {
    "figure.dpi":     110,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 9,
}


# ---------------------------------------------------------------------------
# Вспомогательные
# ---------------------------------------------------------------------------
def make_display_labels(ids, mapping: dict) -> pd.Series:
    """@brief  Отображаемые имена генов: символ, если ID маппится, иначе сам ID.
    @param ids      iterable идентификаторов генов (индекс будущего результата);
    @param mapping  словарь {ensembl_id: symbol}.
    @return Series: index = исходный ID, values = отображаемое имя.
    """
    return pd.Series({i: str(mapping.get(str(i), str(i))) for i in ids})


def _group_colors(groups: pd.Series) -> dict:
    """@brief  Единая палитра групп (tab10) для PCA и col_colors heatmap."""
    palette = sns.color_palette("tab10", n_colors=max(1, groups.nunique()))
    return dict(zip(sorted(groups.dropna().unique()), palette))


def _classify_volcano(df: pd.DataFrame, lfc_thr: float, fdr_thr: float) -> pd.Series:
    """@brief  Метка значимости для volcano plot: Up / Down / NS."""
    padj = df["padj"].fillna(1.0)
    lfc = df["log2FC"].fillna(0.0)
    cond = pd.Series("NS", index=df.index)
    cond[(padj < fdr_thr) & (lfc >= lfc_thr)] = "Up"
    cond[(padj < fdr_thr) & (lfc <= -lfc_thr)] = "Down"
    return cond


# ---------------------------------------------------------------------------
# 1. Volcano plot
# ---------------------------------------------------------------------------
def plot_volcano(
    results: pd.DataFrame,
    fdr_thr: float = 0.1,
    lfc_thr: float = 1.0,
    top_n: int = 10,
    labels: pd.Series | None = None,
    title: str | None = None,
) -> Figure:
    """@brief  Volcano plot: -log10(padj) vs log2FC с раскраской Up/Down/NS.
    @param results  DataFrame с колонками log2FC и padj (индекс - gene_id);
    @param fdr_thr  горизонтальная линия значимости по padj;
    @param lfc_thr  вертикальные линии значимости по |log2FC|;
    @param top_n    число топ-генов (по padj среди значимых) для аннотации;
    @param labels   Series отображаемых имён (make_display_labels); если None -
                    подписи берутся из индекса (Ensembl ID).
    @return Figure.
    """
    missing = {"log2FC", "padj"} - set(results.columns)
    if missing:
        raise ValueError(f"Отсутствуют колонки {missing} в results.")

    df = results.copy()
    if labels is not None:
        fallback = pd.Series(df.index.astype(str), index=df.index)
        df["label"] = labels.reindex(df.index).fillna(fallback)
    else:
        df["label"] = df.index.astype(str)
    # Гены с padj = NaN (Cooks / независимая фильтрация) не имеют ординаты
    # -log10(padj) и на volcano не отрисовываются (поведение EnhancedVolcano).
    df = df[np.isfinite(df["log2FC"]) & np.isfinite(df["padj"])]
    padj_clip = df["padj"].clip(lower=1e-300)

    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    with plt.rc_context(_RC):
        cls = _classify_volcano(df, lfc_thr, fdr_thr)
        for label, color, z in [("NS", PAL["ns"], 1),
                                ("Down", PAL["down"], 2),
                                ("Up", PAL["up"], 3)]:
            mask = cls == label
            ax.scatter(df.loc[mask, "log2FC"], -np.log10(padj_clip[mask]),
                       c=color, s=10, alpha=0.75, edgecolors="none",
                       label=f"{label} ({mask.sum()})", zorder=z)

        ax.axhline(-np.log10(fdr_thr), color="black", lw=0.7, ls="--", alpha=0.6)
        ax.axvline(lfc_thr,  color="black", lw=0.7, ls="--", alpha=0.6)
        ax.axvline(-lfc_thr, color="black", lw=0.7, ls="--", alpha=0.6)

        sig = df[cls != "NS"].nsmallest(top_n, "padj")
        texts = [ax.text(row["log2FC"], -np.log10(max(row["padj"], 1e-300)),
                         str(row["label"]), fontsize=8)
                 for _, row in sig.iterrows()]
        if _HAS_ADJUSTTEXT and texts:
            adjust_text(texts, ax=ax,
                        arrowprops=dict(arrowstyle="-", color="grey", lw=0.5))

        ax.set_xlabel("log2 Fold Change")
        ax.set_ylabel("-log10 adjusted p-value")
        ax.set_title(title or "Volcano plot")
        ax.legend(loc="upper right", framealpha=0.9)
        ax.yaxis.set_major_locator(MaxNLocator(integer=True))
        fig.set_layout_engine("tight")   # вместо "constrained"
    return fig


# ---------------------------------------------------------------------------
# 2. Heatmap топ-N генов
# ---------------------------------------------------------------------------
_CMAP_DIV = LinearSegmentedColormap.from_list(
    "blue_white_red", ["#1F77B4", "#FFFFFF", "#D62728"]
)

def _make_heatmap_relayout(max_row_chars: int, max_col_chars: int):
    """@brief  Замыкание пересчёта полей clustermap при смене размера фигуры.
    Оси clustermap размещены вручную (seaborn), layout-движки их не обслуживают;
    без пересчёта метки фиксированного кегля при сжатии полотна выходили бы за
    уменьшающиеся поля. Потребности меток в дюймах постоянны, доли - пересчитываются.
    @param max_row_chars  максимальная длина метки строки (справа);
    @param max_col_chars  максимальная длина метки столбца (повёрнута на 90).
    @return callable(fig), вызываемый при создании и при каждом ресайзе полотна.
    """
    def relayout(fig) -> None:
        W, H = fig.get_size_inches()
        row_in = 0.15 + 0.062 * max_row_chars   # место под метки строк справа
        col_in = 0.45 + 0.062 * max_col_chars   # повёрнутые метки образцов + xlabel
        right = max(0.60, 1.0 - row_in / W)
        bottom = max(0.12, min(0.50, col_in / H))
        fig.subplots_adjust(top=0.93, bottom=bottom, left=0.16, right=right)
    return relayout

def plot_heatmap(
    logcpm: pd.DataFrame,
    deg: pd.DataFrame,
    groups: pd.Series | None = None,
    top_n: int = 50,
    value_col: str = "padj",
    labels: pd.Series | None = None,
    title: str | None = None,
) -> Figure:
    """@brief  Heatmap топ-N DEG: z-score по строкам, иерархическая кластеризация,
    аннотация образцов группами, подписи строк - символы (если заданы labels).
    @param logcpm     матрица log-CPM (гены x образцы);
    @param deg        таблица DEG (индекс - gene_id, совпадает с logcpm.index);
    @param groups     Series: образец -> группа (col_colors); None - без аннотации;
    @param top_n      число генов из deg (сортировка по value_col);
    @param value_col  колонка ранжирования ('padj');
    @param labels     Series отображаемых имён строк.
    @return Figure (извлечён из ClusterGrid: seaborn.clustermap не возвращает Figure).
    """
    if top_n < 2:
        raise ValueError("Heatmap требует top_n >= 2 (кластеризация по одному объекту не определена).")
    if value_col not in deg.columns:
        raise ValueError(f"Колонка {value_col!r} отсутствует в deg.")

    deg = deg[deg.index.isin(logcpm.index)].sort_values(value_col).head(top_n)
    if len(deg) < 2:
        raise ValueError(f"После фильтрации осталось <2 генов для heatmap (есть {len(deg)}).")

    mat = logcpm.loc[deg.index].copy()
    # Z-score по строкам: убирает доминирование высокоэкспрессируемых генов.
    z = mat.subtract(mat.mean(axis=1), axis=0).div(mat.std(axis=1).replace(0, 1), axis=0)
    z = z.clip(-3, 3)

    if labels is not None:
        fallback = pd.Series(z.index.astype(str), index=z.index)
        z.index = labels.reindex(z.index).fillna(fallback).to_numpy()

    col_colors = None
    if groups is not None:
        g = groups.reindex(mat.columns)
        if not g.isna().any():
            col_colors = g.map(_group_colors(g))

    with plt.rc_context(_RC):
        cg = sns.clustermap(
            z, cmap=_CMAP_DIV, center=0, vmin=-3, vmax=3,
            col_colors=col_colors, row_cluster=True, col_cluster=True,
            xticklabels=True, yticklabels=True,
            figsize=(max(6.0, 0.25 * mat.shape[1] + 4.5),
                     max(5.0, 0.18 * mat.shape[0] + 3)),
            cbar_kws={"label": "z-score"}, linewidths=0,
        )
        plt.setp(cg.ax_heatmap.get_xticklabels(), rotation=90, fontsize=7)
        plt.setp(cg.ax_heatmap.get_yticklabels(), fontsize=8)
        cg.ax_heatmap.set_xlabel("Samples")
        cg.fig.suptitle(title or f"Top-{len(deg)} DEG heatmap (z-score)", y=0.98)
        max_row = max((len(str(s)) for s in z.index), default=0)
        max_col = max((len(str(s)) for s in z.columns), default=0)
        cg.fig._relayout = _make_heatmap_relayout(max_row, max_col)
        cg.fig._relayout(cg.fig)          # первичная раскладка по Creation-размеру
        return cg.fig                     # флаг _embed_scroll больше не ставится


# ---------------------------------------------------------------------------
# 3. PCA scatter
# ---------------------------------------------------------------------------
def plot_pca(
    logcpm: pd.DataFrame,
    groups: pd.Series | None = None,
    n_components: int = 2,
    title: str | None = None,
) -> Figure:
    """@brief  PCA scatter по log-CPM: точки - образцы, раскраска по группам,
    оси подписаны долей объяснённой дисперсии.
    @param logcpm        матрица log-CPM (гены x образцы);
    @param groups        Series: образец -> группа;
    @param n_components  число компонент (>= 2 для 2D-проекции).
    @return Figure.
    """
    if n_components < 2:
        raise ValueError("Для 2D-графика требуется n_components >= 2.")
    if logcpm.shape[1] < 2:
        raise ValueError(f"Для PCA требуется >= 2 образцов, есть {logcpm.shape[1]}.")

    X = logcpm.T.to_numpy(dtype=float)
    Xc = X - X.mean(axis=0)
    k = min(n_components, Xc.shape[0], Xc.shape[1])
    pca = PCA(n_components=k)
    coords = pca.fit_transform(Xc)
    var = pca.explained_variance_ratio_ * 100.0

    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    with plt.rc_context(_RC):
        if groups is None:
            ax.scatter(coords[:, 0], coords[:, 1], c=PAL["ns"], s=80,
                       edgecolor="black", lw=0.6)
        else:
            g = groups.reindex(logcpm.columns)
            color_map = _group_colors(g)
            pts = pd.DataFrame({"PC1": coords[:, 0], "PC2": coords[:, 1],
                                "grp": g.to_numpy()}, index=logcpm.columns)
            for grp, sub in pts.groupby("grp", dropna=False):
                ax.scatter(sub["PC1"], sub["PC2"],
                           c=[color_map.get(grp, PAL["ns"])], s=80,
                           edgecolor="black", lw=0.6, alpha=0.9, label=str(grp))
            ax.legend(loc="best", framealpha=0.9, title="group",
                  ncol=2 if g.nunique() > 6 else 1, fontsize=8)

        ax.set_xlabel(f"PC1 ({var[0]:.1f}% variance)")
        ax.set_ylabel(f"PC2 ({var[1]:.1f}% variance)")
        ax.set_title(title or "PCA (samples)")
        ax.grid(alpha=0.25)
        fig.set_layout_engine("tight")   # вместо "constrained"
    return fig

# ---------------------------------------------------------------------------
# 4. Enrichment dotplot
# ---------------------------------------------------------------------------
def _clean_pathway_label(name: str, max_len: int = 60) -> str:
    """@brief  Человекочитаемая метка пути: снимает префикс коллекции и нижние
    подчеркивания. Регистр не меняется намеренно (title() испортил бы 'DNA', 'TLR').
    """
    s = re.sub(r"^(KEGG_MEDICUS|KEGG|WP|REACTOME|BIOCARTA|PID|HALLMARK)_", "", str(name))
    s = re.sub(r"\s+", " ", s.replace("_", " ")).strip()
    if len(s) > max_len:
        s = s[: max_len - 1].rstrip() + "…"
    return s


def plot_enrichment_dotplot(
    ora_df: pd.DataFrame,
    direction: str | None = None,
    top_n: int = 20,
    size_scale: float = 10.0,
    title: str | None = None,
) -> Figure:
    """@brief  Dotplot обогащения (аналог clusterProfiler::dotplot).
    Ось X - gene ratio = overlap / deg_size; размер точки - overlap;
    цвет - -log10(qvalue); по оси Y - топ top_n путей по qvalue.
    @param ora_df      таблица из ora()/ora_by_direction(): колонки pathway, overlap,
                       deg_size, qvalue; опционально direction;
    @param direction   'Up'/'Down' - фильтр по колонке direction, если она есть;
    @param top_n       число путей на графике;
    @param size_scale  множитель размера точки (overlap * size_scale).
    @return Figure.
    """
    missing = {"pathway", "overlap", "deg_size", "qvalue"} - set(ora_df.columns)
    if missing:
        raise ValueError(f"Отсутствуют колонки {missing} в ora_df.")
    df = ora_df.copy()
    if direction is not None and "direction" in df.columns:
        df = df[df["direction"] == direction]
    df = df.dropna(subset=["qvalue"]).sort_values("qvalue").head(top_n)
    if df.empty:
        raise ValueError("После фильтрации не осталось путей для dotplot.")

    df["gene_ratio"] = df["overlap"] / df["deg_size"]
    df["label"] = [_clean_pathway_label(p) for p in df["pathway"]]
    df["neg_log_q"] = -np.log10(df["qvalue"].clip(lower=1e-300))

    fig, ax = plt.subplots(figsize=(7.2, 0.28 * len(df) + 2.2))
    with plt.rc_context(_RC):
        sc = ax.scatter(df["gene_ratio"], df["label"],
                        s=df["overlap"] * size_scale, c=df["neg_log_q"],
                        cmap="RdYlBu_r", edgecolors="black", lw=0.5, zorder=3)
        ax.invert_yaxis()                      # наиболее значимый путь - сверху
        cbar = fig.colorbar(sc, ax=ax)
        cbar.set_label("-log10 q-value")

        vals = sorted({int(df["overlap"].min()),
                       int(df["overlap"].median()),
                       int(df["overlap"].max())})
        for v in vals:
            ax.scatter([], [], s=v * size_scale, c="grey",
                       edgecolors="black", lw=0.5, label=str(v))
        ax.legend(loc="lower right", title="overlap", framealpha=0.9, borderpad=0.8)

        ax.set_xlabel("Gene ratio (overlap / DEG list size)")
        ax.set_ylabel("")
        ax.grid(axis="x", alpha=0.25, zorder=0)
        ax.set_title(title or f"Enrichment dotplot"
                              f"{'' if direction is None else f' ({direction})'}")
        fig.set_layout_engine("tight")   # вместо "constrained"
    return fig
