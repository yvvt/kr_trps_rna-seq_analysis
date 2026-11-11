"""
@brief  Фоновые потоки (QThread) для этапов 1-3: подгонка DESeq2 и ORA по ~17 тыс. генов
занимает десятки секунд, поэтому в основном потоке GUI не выполняется.
Каждый поток имеет сигналы log/error; результаты передаются сигналом done.
"""
from __future__ import annotations

import inspect

from PyQt5.QtCore import QThread, pyqtSignal

from data_loader import preprocess, infer_sample_groups
from analyzer import run_deg_analysis
from enrichment import parse_gmt, load_id_mapping, map_symbols, ora_by_direction


import re

_RE_ENSG = re.compile(r"^ENSG\d{11}$", re.IGNORECASE)
_RE_ENTREZ = re.compile(r"^\d+$")


def _id_space(ids, sample: int = 1000) -> str:
    """@brief Пространство идентификаторов по формату: ensembl / entrez / symbol.
    Класс определяется долей строк образца, подходящих под шаблон; сравнение
    классов не зависит ни от размера матрицы, ни от полноты покрытия генома
    базой путей (в отличие от доли пересечения множеств).
    @param ids     iterable идентификаторов (ключи GMT или индекс матрицы);
    @param sample  размер образца для оценки (полный перебор не нужен).
    """
    it = [str(i) for i in list(ids)[:sample]]
    if not it:
        return "symbol"
    n_ensg = sum(1 for x in it if _RE_ENSG.match(x))
    n_entrez = sum(1 for x in it if _RE_ENTREZ.match(x))
    if n_ensg * 2 >= len(it):
        return "ensembl"
    if n_entrez * 2 >= len(it):
        return "entrez"
    return "symbol"


def resolve_mapping(gene_sets: dict, index, mapping_path: str, log) -> dict:
    """@brief  Выбор маппинга GMT->индекс матрицы по пространству идентификаторов.
    Если ключи GMT и индекс матрицы лежат в одном пространстве - маппинг
    тождественный (случай idep_KEGG.gmt); если в разных - читается файл
    маппинга, при необходимости в обратную сторону. Пересечение множеств
    используется только как контроль и как строка протокола.
    @param gene_sets     результат parse_gmt;
    @param index         индекс матрицы/таблицы результатов (все протестированные гены);
    @param mapping_path  путь к TSV/CSV маппинга (может быть пустым);
    @param log           callable(str) для протокола.
    @return словарь {id_матрицы: ключ_GMT}.
    """
    union = set()
    for gs in gene_sets.values():
        union |= gs["genes"]
    idx = {str(i) for i in index}
    if not union or not idx:
        raise ValueError("Пустая база путей или пустой индекс матрицы: "
                         "выбор маппинга невозможен.")
    space_gmt, space_idx = _id_space(union), _id_space(idx)
    inter = union & idx
    log(f"Пространства имён: GMT={space_gmt}, матрица={space_idx}; "
        f"пересечение {len(inter)} "
        f"({len(inter) / len(union):.0%} GMT, {len(inter) / len(idx):.0%} матрицы).")
    if space_gmt == space_idx:
        if not inter:
            raise ValueError(
                f"Формат идентификаторов совпадает ({space_gmt}), но GMT и матрица "
                f"не пересекаются: проверьте организм и версию базы путей.")
        log("Ключи GMT и ID матрицы в одном пространстве: тождественный маппинг.")
        return {g: g for g in idx}
    if not mapping_path:
        raise ValueError(
            f"Ключи GMT ({space_gmt}) и ID матрицы ({space_idx}) из разных "
            f"пространств, а файл маппинга в настройках не указан.")
    mapping = load_id_mapping(mapping_path)          # по построению: ensembl -> symbol
    if space_gmt == "ensembl" and space_idx == "symbol":
        mapping = {v: k for k, v in mapping.items()}  # обратное направление
    covered = len(idx & set(mapping))
    log(f"Маппинг загружен: пар {len(mapping)}; покрытие матрицы {covered}/{len(idx)}.")
    probe = {mapping.get(i) for i in idx} & union
    if not probe:
        raise ValueError(
            "Маппинг не переводит ID матрицы в пространство ключей GMT: "
            "проверьте согласованность файла маппинга и базы путей.")
    return mapping


class _WorkerBase(QThread):
    """@brief База потоков: единые сигналы протокола и ошибок."""
    log = pyqtSignal(str)
    error = pyqtSignal(str)

    def __init__(self, parent=None):
        super().__init__(parent)


class PrepWorker(_WorkerBase):
    """@brief Этап 1: чтение матрицы, санитизация, фильтр низких счетов, edgeR log-CPM."""
    done = pyqtSignal(object, object)   # PreprocessedData, groups (Series)

    def __init__(self, path: str, cfg, parent=None):
        super().__init__(parent)
        self._path = path
        self._cfg = cfg

    def run(self) -> None:
        try:
            self.log.emit(f"Этап 1: чтение {self._path} ...")
            pp = preprocess(self._path, sheet=self._cfg.sheet,
                            min_cpm=self._cfg.min_cpm,
                            min_libraries=self._cfg.min_libraries,
                            prior_count=self._cfg.prior_count,
                            use_cache=self._cfg.use_cache)
            groups = infer_sample_groups(pp.filtered.columns)
            self.log.emit(f"Этап 1 завершён: генов {pp.n_genes_before} -> {pp.n_genes_after}; "
                          f"образцов {pp.filtered.shape[1]}; групп {groups.nunique()}.")
            self.done.emit(pp, groups)
        except Exception as exc:
            self.error.emit(f"Этап 1: {type(exc).__name__}: {exc}")


class DegWorker(_WorkerBase):
    """@brief Этап 2: DESeq2 (PyDESeq2) в конфигурации iDEP и отбор DEG."""
    done = pyqtSignal(object)           # DegResult

    def __init__(self, counts, groups, test_group: str, ref_group: str, cfg, parent=None):
        super().__init__(parent)
        self._counts = counts
        self._groups = groups
        self._test = test_group
        self._ref = ref_group
        self._cfg = cfg

    def run(self) -> None:
        try:
            self.log.emit(f"Этап 2: DESeq2, контраст {self._test} vs {self._ref} "
                          f"(FDR {self._cfg.fdr_cutoff}, minFC {self._cfg.min_fold_change}) ...")
            res = run_deg_analysis(self._counts, self._groups, self._test, self._ref,
                                   fdr_cutoff=self._cfg.fdr_cutoff,
                                   min_fold_change=self._cfg.min_fold_change)
            self.log.emit(f"Этап 2 завершён: DEG {len(res.deg)} "
                          f"(up {res.n_up}, down {res.n_down}).")
            self.done.emit(res)
        except Exception as exc:
            self.error.emit(f"Этап 2: {type(exc).__name__}: {exc}")


class OraWorker(_WorkerBase):
    """@brief Этап 3: ORA раздельно по up/down на фоне всех протестированных генов."""
    done = pyqtSignal(object, object)   # ora_df, mapping

    def __init__(self, deg, results_index, cfg, parent=None):
        super().__init__(parent)
        self._deg = deg
        self._index = results_index
        self._cfg = cfg

    def run(self) -> None:
        try:
            self.log.emit(f"Этап 3: чтение базы путей {self._cfg.gmt_file()} ...")
            gene_sets = parse_gmt(self._cfg.gmt_file())
            self.log.emit(f"Наборов путей: {len(gene_sets)}.")
            mapping = resolve_mapping(gene_sets, self._index,
                                      self._cfg.mapping_file(), self.log.emit)
            background = map_symbols(self._index, mapping)
            self.log.emit(f"Фон ORA (ключей GMT): {len(background)}.")
            kwargs = {}
            if "min_size" in inspect.signature(ora_by_direction).parameters:
                kwargs = {"min_size": self._cfg.min_set_size,
                          "max_size": self._cfg.max_set_size}
            else:
                self.log.emit("ora_by_direction не принимает min/max size: "
                              "используются значения по умолчанию модуля enrichment.")
            ora_df = ora_by_direction(self._deg, mapping, background, gene_sets,
                                      lfc_col="log2FC", **kwargs)
            if ora_df.empty:
                raise ValueError(
                    "пустая таблица ORA: ключи фона и ключи множеств GMT не "
                    "пересекаются (проверьте согласованность типов ключей: оба "
                    "в символах либо оба в ID матрицы; для файлов idep ключи - ID матрицы).")
            n_sig = int((ora_df["qvalue"] < self._cfg.fdr_cutoff).sum())
            self.log.emit(f"Этап 3 завершён: строк {len(ora_df)}, значимых путей {n_sig}.")
            self.done.emit(ora_df, mapping)
        except Exception as exc:
            self.error.emit(f"Этап 3: {type(exc).__name__}: {exc}")
