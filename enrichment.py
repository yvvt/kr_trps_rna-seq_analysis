"""
@brief  Этап 3: анализ обогащения путей (ORA) по спискам DEG.

Схема:
  1) список DEG и фон (все протестированные гены) переводятся из Ensembl ID
     в символы генов через локальный файл маппинга;
  2) для каждого пути из GMT строится таблица 2x2 и применяется односторонний
     точный тест Фишера (гипотеза обогащения);
  3) p-value корректируются методом Бенджамини-Хохберга по всем путям.

Дополнительно: сравнение двух прогонов ORA (наши DEG против DEG iDEP)
для оценки чувствительности выводов к расхождениям входных списков.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import os
from scipy.stats import fisher_exact, spearmanr

## @brief Минимальный размер пути (генов в фоне), допускаемого к тесту.
MIN_SET_SIZE = 5
## @brief Максимальный размер пути: сверхширокие наборы неинформативны.
MAX_SET_SIZE = 500


def parse_gmt(path: str) -> dict:
    """@brief  Разбор GMT (MSigDB или экспорт iDEP).
    Для файлов iDEP (имя начинается с 'idep'): колонка 0 - числовой ID,
    колонка 1 - строка вида 'Path:hsaNNNNN Name'; именем пути берётся часть
    после первого пробела, description='-'. Детекция - через os.path.basename,
    поэтому работает при любых разделителях пути ('/' и '\\').
    """
    is_idep = os.path.basename(path).startswith("idep")
    sets = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            genes = {g.strip() for g in parts[2:] if g.strip()}
            if is_idep:
                head = parts[1].split(" ", maxsplit=1)
                name = head[1] if len(head) > 1 else head[0]
                sets[name] = {"description": "-", "genes": genes}
            else:
                sets[parts[0]] = {"description": parts[1], "genes": genes}
    return sets


def load_id_mapping(path: str, id_col: str | None = None,
                    sym_col: str | None = None) -> dict:
    """@brief  Чтение локального маппинга Ensembl ID -> символ гена.
        @param path     TSV/CSV из Ensembl BioMart (или аналог);
        @param id_col   имя колонки с Ensembl ID (автопоиск, если None);
        @param sym_col  имя колонки с символом (автопоиск, если None).
        @return словарь {ensembl_id: symbol} без пустых и NA-символов.
    """
    sep = '\t' if path.lower().endswith(('.tsv', '.txt')) else ','
    df = pd.read_csv(path, sep=sep, dtype=str)
##    print(df.head(),df.columns)
    low = {c for c in df.columns}
    if id_col is None:
        for cand in ('Ensembl_ID', 'gene id', ):
            if cand in low:
                id_col = cand
                break
    if sym_col is None:
        for cand in ('Symbol', 'gene name', 'symbol'):
            if cand in low:
                sym_col = cand
                break
    if id_col is None or sym_col is None:
        raise ValueError(f'Не распознаны колонки {list(df.columns)}; задайте id_col/sym_col явно')
    df = df[[id_col, sym_col]].dropna()
    df = df[df[sym_col].str.strip().ne('') & df[sym_col].str.strip().ne('NA')]
    return dict(zip(df[id_col].str.strip(), df[sym_col].str.strip()))


def map_symbols(ids, mapping: dict) -> set:
    """@brief  Преобразование набора Ensembl ID в множество символов (дедупликация).
        @param ids      iterable идентификаторов;
        @param mapping  словарь {ensembl_id: symbol}.
        @return множество символов; немаппящиеся ID отбрасываются.
    """
    return {mapping[i] for i in ids if i in mapping}


def bh_adjust(p: np.ndarray) -> np.ndarray:
    """@brief  Поправка Бенджамини-Хохберга.
        @param p  массив сырых p-value.
        @return массив q-value того же порядка элементов.
    """
    p = np.asarray(p, dtype=float)
    m = p.size
    order = np.argsort(p)
    adj = p[order] * m / np.arange(1, m + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]          # монотонность q-value
    out = np.empty(m, dtype=float)
    out[order] = np.minimum(adj, 1.0)
    return out


def ora(sig_symbols: set, background_symbols: set, gene_sets: dict,
        min_size: int = MIN_SET_SIZE, max_size: int = MAX_SET_SIZE) -> pd.DataFrame:
    """@brief  Over-Representation Analysis (односторонний тест Фишера).
        @param sig_symbols         символы значимых генов (DEG);
        @param background_symbols  символы всех протестированных генов (фон);
        @param gene_sets           результат parse_gmt;
        @param min_size, max_size  границы размера пути в фоне.
        @return таблица: pathway, set_size, overlap, fold_enrichment, pvalue, qvalue, overlap_genes.
    """
    bg = set(background_symbols)
    sig = set(sig_symbols) & bg
    n, N = len(sig), len(bg)
    rows = []
    for name, gs in gene_sets.items():
        s = gs['genes'] & bg
        K = len(s)
        if K < min_size or K > max_size:
            continue
        k = len(s & sig)
        table = [[k, K - k], [n - k, (N - n) - (K - k)]]
        _, p = fisher_exact(table, alternative='greater')
        fe = (k / n) / (K / N) if n and N else np.nan
        rows.append({'pathway': name, 'description': gs['description'],
                     'set_size': K, 'overlap': k, 'deg_size': n, 'background_size': N,
                     'fold_enrichment': fe, 'pvalue': p,
                     'overlap_genes': ';'.join(sorted(s & sig))})
    cols = ['pathway', 'description', 'set_size', 'overlap', 'deg_size',
            'background_size', 'fold_enrichment', 'pvalue', 'overlap_genes']
    res = pd.DataFrame(rows, columns=cols).sort_values('pvalue').reset_index(drop=True)
    res['qvalue'] = bh_adjust(res['pvalue'].to_numpy())
    # Порядок вывода: значимость прежде описательных полей, список генов последним.
    # Воспринимаемые колонки таблицы после ora_by_direction:
    # № (вертикальный заголовок), direction, pathway, qvalue, pvalue, fold_enrichment, …, overlap_genes.
    order = ['pathway', 'qvalue', 'pvalue', 'fold_enrichment', 'description',
             'set_size', 'overlap', 'deg_size', 'background_size', 'overlap_genes']
    return res[order]

def ora_by_direction(deg: pd.DataFrame, mapping: dict, background: set,
                     gene_sets: dict, lfc_col: str = 'log2FC',
                     min_size: int = MIN_SET_SIZE,
                     max_size: int = MAX_SET_SIZE) -> pd.DataFrame:
    """@brief ORA раздельно по up- и down-генам (структура таблицы iDEP DEG->Enrichment)."""
    frames = []
    for direction, mask in (('Up', deg[lfc_col] > 0), ('Down', deg[lfc_col] < 0)):
        sig = map_symbols(deg.index[mask], mapping)
        res = ora(sig, background, gene_sets, min_size=min_size, max_size=max_size)
        res.insert(0, 'direction', direction)
        frames.append(res)
    return pd.concat(frames, ignore_index=True)

def compare_ora(a: pd.DataFrame, b: pd.DataFrame, q_thr: float = 0.1,
                top_n: int = 20) -> dict:
    """@brief  Сравнение двух прогонов ORA (чувствительность к входным спискам).
        @param a, b   таблицы ora() для двух DEG-списков на одном фоне и одной GMT;
        @param q_thr  порог значимости путей по q-value;
        @param top_n  размер сравниваемого топа путей.
        @return словарь метрик: размеры множеств значимых путей, Jaccard,
                перекрытие топа, Спирмен по p-value, список «перевернувшихся» путей.
    """
    sa = set(a.loc[a.qvalue < q_thr, 'pathway'])
    sb = set(b.loc[b.qvalue < q_thr, 'pathway'])
    union = sa | sb
    merged = a[['pathway', 'pvalue']].merge(b[['pathway', 'pvalue']],
                                            on='pathway', suffixes=('_a', '_b'))
    rho = spearmanr(merged.pvalue_a, merged.pvalue_b).statistic if len(merged) > 2 else np.nan
    top_a, top_b = set(a.head(top_n)['pathway']), set(b.head(top_n)['pathway'])
    return {'n_sig_a': len(sa), 'n_sig_b': len(sb),
            'jaccard_sig': len(sa & sb) / len(union) if union else np.nan,
            'top_overlap': len(top_a & top_b) / top_n,
            'spearman_p': rho,
            'flipped': sorted(sa ^ sb),
            'merged': merged}
