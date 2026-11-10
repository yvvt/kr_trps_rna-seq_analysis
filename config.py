"""
@brief  Настройки приложения: параметры этапов 1-3 и отображения.
Хранятся в settings.json рядом с main.py; отсутствующие ключи получают значения по умолчанию.
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, asdict

DEFAULT_SETTINGS_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), "settings.json")


@dataclass
class AppConfig:
    """@brief Контейнер настроек; тонкий клиент для диалога настроек и боковой панели."""
    # этап 1 (вкладка Prep iDEP)
    sheet: str = "gene_count"
    min_cpm: float = 0.5
    min_libraries: int = 1
    prior_count: float = 4.0
    use_cache: bool = True
    # этап 2 (рабочие параметры, дублируются в боковой панели окна)
    fdr_cutoff: float = 0.1
    min_fold_change: float = 2.0
    # этап 3
    gmt_path: str = ""
    mapping_path: str = ""
    min_set_size: int = 5
    max_set_size: int = 500
    # отображение и экспорт
    top_annot: int = 15
    top_heat: int = 50
    top_dot: int = 20
    csv_sep: str = ";"          # Excel с русской локалью открывает ';' без мастера импорта

    @classmethod
    def load(cls, path: str = DEFAULT_SETTINGS_PATH) -> "AppConfig":
        """@brief Чтение настроек; отсутствующий файл или ключи -> значения по умолчанию."""
        cfg = cls()
        if os.path.exists(path):
            with open(path, encoding="utf-8") as fh:
                data = json.load(fh)
            for key, val in data.items():
                if hasattr(cfg, key):
                    setattr(cfg, key, val)
        return cfg

    def save(self, path: str = DEFAULT_SETTINGS_PATH) -> None:
        """@brief Сохранение настроек в JSON."""
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(asdict(self), fh, ensure_ascii=False, indent=2)
