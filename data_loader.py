"""
@brief  Этап 1 (сокращённый): загрузка матрицы счетов и предобработка в стиле iDEP (Prep).

Модуль выполняет:
  1) чтение таблицы счетов (xlsx/csv/tsv) в pandas.DataFrame;
  2) санитизацию (типы, дубликаты идентификаторов, пропуски);
  3) фильтр низкоэкспрессируемых генов по правилу Min CPM / n libraries;
  4) трансформацию edgeR log-CPM с prior count (псевдосчётом).

Статистический анализ здесь НЕ выполняется: это задача этапа 2 (analyzer.py).
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd

# Параметры вкладки Prep iDEP из вашей сессии: Min CPM = 0.5, n libraries = 1, c = 4.
MIN_CPM = 0.5
MIN_LIBRARIES = 1
PRIOR_COUNT = 4.0


@dataclass
class PreprocessedData:
    """@brief Контейнер результатов этапа 1."""
    raw: pd.DataFrame            # санитизированная сырая матрица (гены x образцы)
    filtered: pd.DataFrame       # сырые счета после фильтра (вход для DESeq2!)
    logcpm: pd.DataFrame         # edgeR log-CPM отфильтрованной матрицы (вход для PCA/heatmap)
    lib_sizes_raw: pd.Series     # размеры библиотек до фильтрации
    lib_sizes_filtered: pd.Series
    n_genes_before: int
    n_genes_after: int


def _sanitize(df: pd.DataFrame) -> pd.DataFrame:
    """@brief  Приведение сырой таблицы к виду, пригодному для анализа.
        @param  df  таблица, прочитанная из файла (индекс - идентификаторы генов).
        @return санитизированная матрица счетов.
    """
    df.index = df.index.astype(str).str.strip()
    df.columns = df.columns.astype(str).str.strip()
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(how="all", axis=0)                 # гены без данных ни в одном образце
    n_na = int(df.isna().sum().sum())
    if n_na:                                          # политика iDEP: импутация медианой по гену
        df = df.fillna(df.median(axis=1))
    if df.index.duplicated().any():                   # дубликаты ID суммируются (стандарт для counts)
        df = df.groupby(level=0).sum()
    return df.clip(lower=0.0)                         # отрицательные счета невозможны


def load_count_matrix(path: str, sheet: str = "gene_count", use_cache: bool = True) -> pd.DataFrame:
    """@brief  Чтение матрицы счетов; повторные вызовы используют CSV-кэш (xlsx читается медленно).
        @param  path       путь к файлу xlsx/csv/tsv;
        @param  sheet      имя листа для xlsx (в вашем файле - "gene_count");
        @param  use_cache  хранить/использовать кэш рядом с исходным файлом.
        @return матрица счетов (гены x образцы).
    """
    cache_path = os.path.splitext(path)[0] + "__cache.csv"
    if use_cache and os.path.exists(cache_path):
        return pd.read_csv(cache_path, index_col=0)
    ext = os.path.splitext(path)[1].lower()
    if ext in (".xlsx", ".xls"):
        df = pd.read_excel(path, sheet_name=sheet, index_col=0)
    elif ext in (".tsv", ".txt"):
        df = pd.read_csv(path, sep="\t", index_col=0)
    else:
        df = pd.read_csv(path, index_col=0)
    df = _sanitize(df)
    if use_cache:
        df.to_csv(cache_path)
    return df


def filter_low_counts(counts: pd.DataFrame, min_cpm: float = MIN_CPM,
                      min_libraries: int = MIN_LIBRARIES):
    """@brief  Фильтр низких счетов по правилу iDEP: CPM >= min_cpm хотя бы в min_libraries библиотеках.
        @return (отфильтрованная матрица, размеры библиотек сырой матрицы, маска генов).
    """
    lib = counts.sum(axis=0)                          # lib.size по сырой матрице, как в edgeR::cpm(DGEList(counts=x))
    cpm = counts.div(lib, axis=1) * 1e6
    keep = (cpm >= min_cpm).sum(axis=1) >= min_libraries
    return counts.loc[keep], lib, keep


def log_cpm_edger(counts: pd.DataFrame, prior_count: float = PRIOR_COUNT,
                  lib_sizes: pd.Series | None = None) -> pd.DataFrame:
    """@brief  Трансформация edgeR::cpm(log=TRUE, prior.count=c).
        Формула: p_s = c * lib_s / mean(lib);  logCPM = log2((count + p_s) / (lib_s + 2*p_s) * 1e6).
        @param  counts     отфильтрованная матрица счетов (гены x образцы);
        @param  prior_count  псевдосчёт c (в вашей сессии iDEP c = 4);
        @param  lib_sizes  необязательно внешние размеры библиотек (для сверки базы lib.size);
                           по умолчанию - суммы столбцов переданной (отфильтрованной) матрицы.
        @return матрица log-CPM той же формы.
    """
    lib = counts.sum(axis=0).to_numpy(dtype=float) if lib_sizes is None \
          else lib_sizes.reindex(counts.columns).to_numpy(dtype=float)
    p = prior_count * lib / lib.mean()                # масштабируемый prior count
    denom = lib + 2.0 * p                             # скорректированные размеры библиотек (реализация edgeR)
    mat = np.log2((counts.to_numpy(dtype=float) + p[np.newaxis, :]) / denom[np.newaxis, :] * 1e6)
    return pd.DataFrame(mat, index=counts.index, columns=counts.columns)


def infer_sample_groups(samples) -> pd.Series:
    """@brief  Разбор имён образцов на группы так же, как iDEP (detectGroups):
               отбрасывается завершающий номер реплики ("Fat_OM1_1" -> "Fat_OM1",
               "MY1_ctrl" -> "MY1_ctrl"). @return Series: образец -> группа.
    """
    return pd.Series({s: re.sub(r"_\d+$", "", str(s)) for s in samples})


def preprocess(path: str, sheet: str = "gene_count", min_cpm: float = MIN_CPM,
               min_libraries: int = MIN_LIBRARIES, prior_count: float = PRIOR_COUNT,
               use_cache: bool = True) -> PreprocessedData:
    """@brief  Полный сокращённый этап 1: чтение -> санитизация -> фильтр -> трансформация."""
    raw = load_count_matrix(path, sheet=sheet, use_cache=use_cache)
    filtered, lib_raw, _ = filter_low_counts(raw, min_cpm, min_libraries)
    logcpm = log_cpm_edger(filtered, prior_count)
    return PreprocessedData(raw=raw, filtered=filtered, logcpm=logcpm,
                            lib_sizes_raw=lib_raw, lib_sizes_filtered=filtered.sum(axis=0),
                            n_genes_before=raw.shape[0], n_genes_after=filtered.shape[0])
