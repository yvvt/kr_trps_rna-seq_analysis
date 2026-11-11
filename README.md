\# RNA-seq DEG Analyzer



Десктопное приложение для анализа дифференциальной экспрессии генов (RNA-seq) с визуализацией и анализом обогащения путей. Курсовая работа по ТРПС, 5 семестр.



\## Структура проекта



\### Корневые файлы (код)



| Файл | Назначение |

|------|-----------|

| `.gitignore` | Игнорирование файлов |

| `analyzer.py` | DESeq2 анализ |

| `concat\_csv.py` | Склейка CSV |

| `config.py` | Настройки приложения |

| `data\_loader.py` | Загрузка матрицы |

| `enrichment.py` | ORA обогащение |

| `main.py` | Точка входа |

| `ora\_idep\_compare.py` | Сравнение enrichment-таблиц |

| `plotter.py` | Графики визуализации |

| `run\_deg.py` | Прогон этапов 1–2 |

| `run\_ora\_compare.py` | Сравнение ORA |

| `run\_plots.py` | Прогон графиков |

| `settings.json` | Сохранённые настройки |

| `ui\_main\_window.py` | Главное окно |

| `ui\_plots\_window.py` | Окно графиков |

| `ui\_settings\_dialog.py` | Диалог настроек |

| `vis\_network\_plot.py` | Сеть путей (прототип) |

| `workers.py` | Фоновые потоки |



\---



\### `data/` — исходные данные и эталоны iDEP



| Файл | Назначение |

|------|-----------|

| `gens\_mapping.csv` | Маппинг iDEP |

| `GSE280361\_counts\_heterochronic\_WAT\_MPS.xlsx` | Counts heterochronic |

| `GSE280361\_counts\_OCM\_YCM\_treated\_WAT\_MPS.xlsx` | Counts OCM/YCM |

| `GSE280361\_counts\_OCM\_YCM\_treated\_WAT\_MPS\_\_cache.csv` | Кэш xlsx |



\#### `data/Fat\_OM1-FY2/`



| Файл | Назначение |

|------|-----------|

| `deg\_Fat\_OM1\_vs\_FY2.csv` | DEG iDEP (старый) |

| `DEG\_gene\_list\_Fat\_OM1-FY2.csv` | iDEP up-гены |

| `DEG\_gene\_list\_Fat\_OM1-FY2 (1).csv` | iDEP down-гены |

| `enrichment.csv` | iDEP enrichment KEGG |

| `gs\_deg\_Fat\_OM1\_vs\_FY2.csv` | DEG символами |

| `idep\_DEG\_gene\_list\_Fat\_OM1-FY2.csv` | Склеенный iDEP DEG |

| `sig\_pathways.csv` | iDEP GSEA пути |



\#### `data/MY1-Fat\_OM1/`



| Файл | Назначение |

|------|-----------|

| `converted\_counts\_data.csv` | Маппинг iDEP ID |

| `DEG\_gene\_list\_MY1-Fat\_OM1.csv` | iDEP up-гены |

| `DEG\_gene\_list\_MY1-Fat\_OM1 (1).csv` | iDEP down-гены |

| `enrichment\_gobp.csv` | iDEP GO BP |

| `enrichment\_kegg.csv` | iDEP KEGG enrichment |

| `idep\_DEG\_gene\_list\_MY1-Fat\_OM1.csv` | Склеенный iDEP DEG |

| `sig\_pathways.csv` | iDEP GSEA пути |

| `Up\_and\_down\_genes\_DESeq2.csv` | iDEP DESeq2 up/down |



\---



\#### `out/Fat\_OM1-FY2/`



| Файл | Назначение |

|------|-----------|

| `counts\_filtered.csv` | Отфильтрованные счета |

| `deg\_Fat\_OM1-FY2.csv` | DEG наш |

| `gs\_deg\_Fat\_OM1\_vs\_FY2.csv` | DEG символами |

| `logcpm\_edger.csv` | Log-CPM матрица |

| `ora\_compare.csv` | Сравнение ORA |

| `ora\_compare\_Down.csv` | Сравнение Down |

| `ora\_compare\_Up.csv` | Сравнение Up |

| `ora\_idep.csv` | ORA по iDEP |

| `ora\_ours.csv` | ORA наш |

| `results\_Fat\_OM1-FY2.csv` | Полная таблица результатов |



\#### `out/MY1-Fat\_OM1/`



| Файл | Назначение |

|------|-----------|

| `counts\_filtered.csv` | Отфильтрованные счета |

| `deg\_MY1-Fat\_OM1.csv` | DEG наш |

| `dotplot\_Down.png` | Dotplot Down |

| `dotplot\_Down.svg` | Dotplot Down (вектор) |

| `heatmap\_top50.png` | Heatmap топ-50 |

| `heatmap\_top50.svg` | Heatmap (вектор) |

| `logcpm\_edger.csv` | Log-CPM матрица |

| `ora\_by\_direction.csv` | ORA по направлениям |

| `ora\_compare.csv` | Сравнение ORA |

| `ora\_compare\_Down.csv` | Сравнение Down |

| `ora\_compare\_Up.csv` | Сравнение Up |

| `ora\_idep.csv` | ORA по iDEP |

| `ora\_ours.csv` | ORA наш |

| `pca.png` | PCA график |

| `pca.svg` | PCA (вектор) |

| `results\_MY1-Fat\_OM1.csv` | Полная таблица результатов |

| `volcano.png` | Volcano график |

| `volcano.svg` | Volcano (вектор) |



\---



\## Примечание



Папки `data/` и `out/` содержат файлы с похожими именами (например, `deg\_\*`). Различие: в `data/` лежат \*\*экспорты из iDEP\*\* (эталон для сверки), в `out/` — \*\*результаты, сгенерированные данным пайплайном\*\*.

