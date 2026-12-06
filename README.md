# RNA-seq DEG Analyzer

Десктопное приложение для анализа дифференциальной экспрессии генов (RNA-seq) с визуализацией и анализом обогащения путей. Курсовая работа по ТРПС, 5 семестр. Датасет-пример взят из `GSE280361` на странице `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280361`

## Структура проекта

### Корневые файлы (код)

| Файл | Назначение |
|------|-----------|
| `.gitignore` | Игнорирование файлов |
| `analyzer.py` | DESeq2 анализ |
| `concat_csv.py` | Склейка CSV |
| `config.py` | Настройки приложения |
| `data_loader.py` | Загрузка матрицы |
| `enrichment.py` | ORA обогащение |
| `main.py` | Точка входа |
| `ora_idep_compare.py` | Сравнение enrichment-таблиц |
| `plotter.py` | Графики визуализации |
| `run_deg.py` | Прогон этапов 1–2 |
| `run_ora_compare.py` | Сравнение ORA |
| `run_plots.py` | Прогон графиков |
| `settings.json` | Сохранённые настройки |
| `ui_main_window.py` | Главное окно |
| `ui_plots_window.py` | Окно графиков |
| `ui_settings_dialog.py` | Диалог настроек |
| `vis_network_plot.py` | Сеть путей (прототип) |
| `workers.py` | Фоновые потоки |

---

### `data/` — исходные данные и эталоны iDEP

| Файл | Назначение |
|------|-----------|
| `gens_mapping.csv` | Маппинг iDEP |
| `GSE280361_counts_heterochronic_WAT_MPS.xlsx` | Counts heterochronic |
| `GSE280361_counts_OCM_YCM_treated_WAT_MPS.xlsx` | Counts OCM/YCM |
| `GSE280361_series_matrix.txt` | Несмотря на название,<br>только описание экспериментов |

#### `data/Fat_OM1-FY2/`

| Файл | Назначение |
|------|-----------|
| `deg_Fat_OM1_vs_FY2.csv` | DEG iDEP (старый) |
| `DEG_gene_list_Fat_OM1-FY2.csv` | iDEP up-гены |
| `DEG_gene_list_Fat_OM1-FY2 (1).csv` | iDEP down-гены |
| `enrichment.csv` | iDEP enrichment KEGG |
| `gs_deg_Fat_OM1_vs_FY2.csv` | DEG символами |
| `idep_DEG_gene_list_Fat_OM1-FY2.csv` | Склеенный iDEP DEG |
| `sig_pathways.csv` | iDEP GSEA пути |

#### `data/MY1-Fat_OM1/`

| Файл | Назначение |
|------|-----------|
| `converted_counts_data.csv` | Маппинг iDEP ID |
| `DEG_gene_list_MY1-Fat_OM1.csv` | iDEP up-гены |
| `DEG_gene_list_MY1-Fat_OM1 (1).csv` | iDEP down-гены |
| `enrichment_gobp.csv` | iDEP GO BP |
| `enrichment_kegg.csv` | iDEP KEGG enrichment |
| `idep_DEG_gene_list_MY1-Fat_OM1.csv` | Склеенный iDEP DEG |
| `sig_pathways.csv` | iDEP GSEA пути |
| `Up_and_down_genes_DESeq2.csv` | iDEP DESeq2 up/down |

---

#### `out/Fat_OM1-FY2/`

| Файл | Назначение |
|------|-----------|
| `counts_filtered.csv` | Отфильтрованные счета |
| `deg_Fat_OM1-FY2.csv` | DEG наш |
| `gs_deg_Fat_OM1_vs_FY2.csv` | DEG символами |
| `logcpm_edger.csv` | Log-CPM матрица |
| `ora_compare.csv` | Сравнение ORA |
| `ora_compare_Down.csv` | Сравнение Down |
| `ora_compare_Up.csv` | Сравнение Up |
| `ora_idep.csv` | ORA по iDEP |
| `ora_ours.csv` | ORA наш |
| `results_Fat_OM1-FY2.csv` | Полная таблица результатов |

#### `out/MY1-Fat_OM1/`

| Файл | Назначение |
|------|-----------|
| `counts_filtered.csv` | Отфильтрованные счета |
| `deg_MY1-Fat_OM1.csv` | DEG наш |
| `dotplot_Down.png` | Dotplot Down |
| `dotplot_Down.svg` | Dotplot Down (вектор) |
| `heatmap_top50.png` | Heatmap топ-50 |
| `heatmap_top50.svg` | Heatmap (вектор) |
| `logcpm_edger.csv` | Log-CPM матрица |
| `ora_by_direction.csv` | ORA по направлениям |
| `ora_compare.csv` | Сравнение ORA |
| `ora_compare_Down.csv` | Сравнение Down |
| `ora_compare_Up.csv` | Сравнение Up |
| `ora_idep.csv` | ORA по iDEP |
| `ora_ours.csv` | ORA наш |
| `pca.png` | PCA график |
| `pca.svg` | PCA (вектор) |
| `results_MY1-Fat_OM1.csv` | Полная таблица результатов |
| `volcano.png` | Volcano график |
| `volcano.svg` | Volcano (вектор) |

---

## Примечание

1. Папки `data/` и `out/` содержат файлы с похожими именами (например, `deg_*`). 

Различие:
* В `data/` лежат **экспорты из iDEP** (эталон для сверки).
* В `out/` — **результаты, сгенерированные данным пайплайном**.

2. В исходном `GSE280361_counts_heterochronic_WAT_MPS.xlsx` образцы были подписаны как "OY1, OY2, ..."; заменил на "OY_1, OY_2, ...".