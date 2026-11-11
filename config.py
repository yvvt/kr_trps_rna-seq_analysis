from __future__ import annotations
import json
import os
import sys
from dataclasses import dataclass, asdict


def app_dir() -> str:
    """@brief Корневая папка приложения: папка .exe в замороженной сборке,
    папка config.py при разработке. К ней привязаны settings.json и все
    относительные пути настроек."""
    if getattr(sys, "frozen", False):          # запуск под PyInstaller
        return os.path.dirname(os.path.abspath(sys.executable))
    return os.path.dirname(os.path.abspath(__file__))


APP_DIR = app_dir()
DEFAULT_SETTINGS_PATH = os.path.join(APP_DIR, "settings.json")


def resolve_path(p: str) -> str:
    """@brief Абсолютный путь из пути настройки: относительный разворачивается
    от APP_DIR (папку можно переносить и разархивировать куда угодно),
    абсолютный и пустой возвращаются без изменения."""
    p = (p or "").strip()
    if not p or os.path.isabs(p):
        return p
    return os.path.normpath(os.path.join(APP_DIR, p))


def relativize_path(p: str) -> str:
    """@brief Обратная операция: путь внутри APP_DIR заменяется относительным
    (переносимость settings.json), прочий возвращается без изменения."""
    p = (p or "").strip()
    if not p:
        return p
    ap = os.path.normpath(os.path.abspath(p))
    base = os.path.normpath(APP_DIR)
    if ap == base or ap.startswith(base + os.sep):
        return os.path.relpath(ap, base).replace(os.sep, "/")
    return p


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
    gmt_path: str = "data/idep_KEGG.gmt"
    mapping_path: str = "data/ensembl_to_gs.tsv"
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
        """@brief Сохранение настроек в JSON; пути лежащие внутри APP_DIR
        записываются относительными, чтобы дистрибутив оставался переносимым."""
        d = asdict(self)
        d["gmt_path"] = relativize_path(d["gmt_path"])
        d["mapping_path"] = relativize_path(d["mapping_path"])
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(d, fh, ensure_ascii=False, indent=2)

    def gmt_file(self) -> str:
        """@brief Путь GMT, готовый для open(): относительный разрешён от APP_DIR."""
        return resolve_path(self.gmt_path)

    def mapping_file(self) -> str:
        """@brief Путь маппинга, готовый для open()."""
        return resolve_path(self.mapping_path)
