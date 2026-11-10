"""
@brief  Этап 2: дифференциальная экспрессия (DESeq2 через PyDESeq2) и отбор DEG.

Воспроизводит конфигурацию вкладки Stats iDEP из рабочей сессии:
  method = DESeq2, дизайн ~group по всем образцам, парный контраст;
  Threshold-based Wald Test = off  -> lfc_null = 0;
  Independent filtering = on       -> independent_filter=True;
  FDR cutoff = 0.1                 -> alpha и порог на padj;
  Min fold-change = 2              -> пост-фильтр |log2FC| >= 1.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats


@dataclass
class DegResult:
    """@brief  Результаты этапа 2."""
    results: pd.DataFrame   # полная таблица: baseMean, log2FC, lfcSE, stat, pvalue, padj
    deg: pd.DataFrame       # то же после порогов FDR и |log2FC|, отсортировано по padj
    contrast: tuple         # (factor, tested_group, ref_group)
    n_up: int               # значимых генов с log2FC > 0 (выше в tested-группе)
    n_down: int


def _as_int_counts(counts: pd.DataFrame) -> pd.DataFrame:
    """@brief  Контроль целочисленности счетов: DESeq2 неприменим к дробным значениям."""
    mat = counts.to_numpy(dtype=float)
    if not np.allclose(mat, np.rint(mat)):
        raise ValueError("Матрица счетов содержит нецелые значения; DESeq2 требует целых счетов.")
    return counts.astype(np.int64)


def run_deg_analysis(counts_filtered: pd.DataFrame, groups: pd.Series,
                     test_group: str, ref_group: str,
                     fdr_cutoff: float = 0.1, min_fold_change: float = 2.0,
                     factor: str = "group") -> DegResult:
    """@brief  Подгонка DESeq2 и извлечение парного контраста (логика iDEP).
        @param  counts_filtered  сырые счета после фильтра этапа 1 (гены x образцы);
        @param  groups           Series: образец -> группа (все образцы = полный дизайн);
        @param  test_group       группа-числитель контраста ("Fat_OM1" в "Fat_OM1 vs. FY2");
        @param  ref_group        группа-знаменатель ("FY2");
        @param  fdr_cutoff       порог FDR (он же alpha независимой фильтрации);
        @param  min_fold_change  порог кратности изменения (2 -> |log2FC| >= 1);
        @param  factor           имя фактора дизайна.
        @return DegResult с полной таблицей и списком DEG.
    """
    for g in (test_group, ref_group):
        if g not in set(groups.values):
            raise ValueError(f"Группа {g!r} не найдена; доступны: {sorted(set(groups.values))}")
    samples = [s for s in groups.index if s in counts_filtered.columns]
    counts = _as_int_counts(counts_filtered.loc[:, samples])
    metadata = pd.DataFrame({factor: groups.reindex(samples).astype(str)})

    # PyDESeq2 ожидает ориентацию "образцы x гены", поэтому транспонируем.
    dds = DeseqDataSet(counts=counts.T, metadata=metadata,
                       design=f"~{factor}", refit_cooks=False, # см. пояснение о Cooks-выбросах при n=3
                       n_cpus=1)  
    dds.deseq2()

    ds = DeseqStats(dds, contrast=[factor, test_group, ref_group],
                    alpha=fdr_cutoff,          # порог независимой фильтрации (в R DESeq2 по умолчанию 0.1)
                    cooks_filter=True,         # аналог results(cooksCutoff=TRUE)
                    independent_filter=True,   # флажок iDEP "Independent filtering of lower counts"
                    n_cpus=1)
    ds.summary()                               # Wald-тест, поправка BH, независимая фильтрация
    res = ds.results_df.copy()
    res.index.name = "gene_id"
    res.rename(columns={'log2FoldChange':'log2FC'},inplace=True)

    lfc_thr = np.log2(min_fold_change)
    mask = (res["padj"] < fdr_cutoff) & (res["log2FC"].abs() >= lfc_thr)
    deg = res.loc[mask].sort_values("padj")
    return DegResult(results=res, deg=deg, contrast=(factor, test_group, ref_group),
                     n_up=int((deg["log2FC"] > 0).sum()),
                     n_down=int((deg["log2FC"] < 0).sum()))
