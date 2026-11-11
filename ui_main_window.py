"""
@brief  Главное окно приложения: таблицы результатов (DEG, все гены, ORA),
боковая панель параметров сравнения, протокол выполнения и меню экспорта.
Графики вынесены в отдельное окно (ui_plots_window.PlotsWindow), открываемое
только по команде «Построить графики».
Вычисления вынесены в workers.py; окно только оркестрирует этапы.
Состояния: НетДанных -> ДанныеЗагружены -> DEGРассчитаны -> OraРассчитаны.
Переход в действия «ORA» и «Графики» разрешён лишь пока группы панели совпадают
с контрастом последнего завершённого этапа 2; при расхождении доступен только
пересчёт DEG (требование к согласованности подписей и содержимого графиков).
"""
from __future__ import annotations

import math
import os

import numpy as np
import pandas as pd
from PyQt5.QtCore import Qt, QAbstractTableModel, QModelIndex, QSortFilterProxyModel
from PyQt5.QtGui import QColor
from PyQt5.QtWidgets import (QMainWindow, QTableView, QTabWidget, QDockWidget, QWidget,
                             QVBoxLayout, QFormLayout, QComboBox, QDoubleSpinBox, QCheckBox,
                             QPushButton, QFileDialog, QMessageBox, QPlainTextEdit, QAction)

from config import AppConfig
from workers import PrepWorker, DegWorker, OraWorker
from analyzer import DegResult
from plotter import (make_display_labels, plot_volcano, plot_heatmap, plot_pca,
                     plot_enrichment_dotplot)
from ui_settings_dialog import SettingsDialog
from ui_plots_window import PlotsWindow


def _fmt(val) -> str:
    """@brief Формат ячейки таблицы: короткие числа обычно, очень малые - экспоненциально."""
    if isinstance(val, float):
        if pd.isna(val):
            return ""
        if val != 0.0 and abs(val) < 1e-4:
            return f"{val:.3e}"
        return f"{val:.6g}"
    return str(val)


class GeneTableModel(QAbstractTableModel):
    """@brief Табличная модель над DataFrame без копирования данных в виджеты.
    Окраска строки по направлению изменения - только для колонки log2FC при padj < FDR."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._df = pd.DataFrame()
        self._fdr = 0.1

    def set_dataframe(self, df: pd.DataFrame, fdr_thr: float = 0.1) -> None:
        self.beginResetModel()
        self._df = df if df is not None else pd.DataFrame()
        self._fdr = fdr_thr
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()) -> int:
        return 0 if self._df.empty else len(self._df)

    def columnCount(self, parent=QModelIndex()) -> int:
        return 0 if self._df.empty else self._df.shape[1]

    def data(self, index: QModelIndex, role: int = Qt.DisplayRole):
        if not index.isValid():
            return None
        try:
            col = self._df.columns[index.column()]
            val = self._df.iat[index.row(), index.column()]
            if role == Qt.UserRole:
                return val.item() if isinstance(val, (np.floating, np.integer)) else val
            if role == Qt.DisplayRole:
                return _fmt(val)
            if role == Qt.ForegroundRole and col == "log2FC" and "padj" in self._df.columns:
                padj = self._df["padj"].iat[index.row()]
                if pd.notna(padj) and padj < self._fdr:
                    return QColor("#D62728") if val > 0 else QColor("#1F77B4")
        except Exception:
            return None
        return None

    def headerData(self, section: int, orientation, role: int = Qt.DisplayRole):
        if role != Qt.DisplayRole or self._df.empty:
            return None
        try:
            if orientation == Qt.Horizontal:
                return str(self._df.columns[section])
            return str(self._df.index[section])
        except (IndexError, KeyError):
            return None


class _SortProxy(QSortFilterProxyModel):
    """@brief Сортировка по сырым значениям (UserRole): числа (int и float) как числа,
    NaN всегда в конец, разнотипные значения - через строковое представление."""

    def lessThan(self, left: QModelIndex, right: QModelIndex) -> bool:
        try:
            lv = self.sourceModel().data(left, Qt.UserRole)
            rv = self.sourceModel().data(right, Qt.UserRole)
        except Exception:
            return False
        ln = isinstance(lv, (int, float)) and not isinstance(lv, bool)
        rn = isinstance(rv, (int, float)) and not isinstance(rv, bool)
        if ln and rn:
            if pd.isna(lv):
                return False
            if pd.isna(rv):
                return True
            return lv < rv
        if ln != rn:
            return ln
        return str(lv) < str(rv)


class MainWindow(QMainWindow):
    """@brief Главное окно; оркестрация этапов 1-3 и построение графиков в отдельном окне."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = AppConfig.load()
        self.counts_path = None
        self.pp = None                # PreprocessedData
        self.groups = None            # Series: образец -> группа
        self.deg = None               # DegResult
        self.ora = None               # DataFrame ORA
        self.mapping = None           # dict: id матрицы -> symbol (для подписей)
        self.labels = None            # Series отображаемых имён генов
        self._deg_contrast = None     # (test, ref) последнего завершённого этапа 2
        self.plot_win = None          # PlotsWindow, создаётся лениво
        self._worker = None
        self._busy = False
        self._sort_state = {}
        self._build_ui()
        self._update_state()

    # ------------------------------------------------------------------ UI
    def _build_ui(self) -> None:
        self.setWindowTitle("RNA-seq DEG Analyzer (курсовая ТРПС)")
        self.resize(1500, 850)

        self.model_deg = GeneTableModel(self)
        self.model_all = GeneTableModel(self)
        self.model_ora = GeneTableModel(self)
        self.view_deg = self._make_table(self.model_deg)
        self.view_all = self._make_table(self.model_all)
        self.view_ora = self._make_table(self.model_ora)
        self.tables_tabs = QTabWidget()
        self.tables_tabs.addTab(self.view_deg, "DEG")
        self.tables_tabs.addTab(self.view_all, "Все гены")
        self.tables_tabs.addTab(self.view_ora, "ORA")
        self.setCentralWidget(self.tables_tabs)     # графики больше не делят место с таблицами

        dock = QDockWidget("Параметры сравнения", self)
        w = QWidget()
        v = QVBoxLayout(w)
        form = QFormLayout()
        self.cmb_test = QComboBox()
        self.cmb_ref = QComboBox()
        self.spin_fdr = QDoubleSpinBox()
        self.spin_fdr.setRange(0.001, 1.0); self.spin_fdr.setDecimals(3)
        self.spin_fdr.setSingleStep(0.05); self.spin_fdr.setValue(self.cfg.fdr_cutoff)
        self.spin_fc = QDoubleSpinBox()
        self.spin_fc.setRange(1.0, 100.0); self.spin_fc.setDecimals(2)
        self.spin_fc.setValue(self.cfg.min_fold_change)
        self.chk_heat = QCheckBox("Heatmap: только образцы контраста")
        form.addRow("Группа (test):", self.cmb_test)
        form.addRow("Группа (reference):", self.cmb_ref)
        form.addRow("FDR (padj <):", self.spin_fdr)
        form.addRow("Min fold change:", self.spin_fc)
        v.addLayout(form)
        v.addWidget(self.chk_heat)
        self.btn_deg = QPushButton("2. Рассчитать DEG (DESeq2)")
        self.btn_ora = QPushButton("3. Обогащение путей (ORA)")
        self.btn_plots = QPushButton("Построить графики")
        for b in (self.btn_deg, self.btn_ora, self.btn_plots):
            v.addWidget(b)
        v.addStretch(1)
        dock.setWidget(w)
        self.addDockWidget(Qt.RightDockWidgetArea, dock)

        self.log_dock = QDockWidget("Протокол", self)
        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumBlockCount(5000)
        self.log_dock.setWidget(self.log_view)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.log_dock)

        self.act_open = QAction("Открыть матрицу счетов...", self)
        self.act_open_deg = QAction("Открыть таблицу результатов этапа 2 (results_*.csv)...", self)
        self.act_settings = QAction("Настройки...", self)
        self.act_exit = QAction("Выход", self)
        self.act_prep = QAction("1. Предобработка (повторно)", self)
        self.act_deg = QAction("2. Дифференциальная экспрессия (DESeq2)", self)
        self.act_ora = QAction("3. Обогащение путей (ORA)", self)
        self.act_plots = QAction("Построить графики", self)
        self.act_exp_deg = QAction("Таблицу DEG (CSV)...", self)
        self.act_exp_all = QAction("Таблицу всех генов (CSV)...", self)
        self.act_exp_ora = QAction("Таблицу ORA (CSV)...", self)
        self.act_exp_plot = QAction("Текущий график (PNG/SVG)...", self)
        self.act_about = QAction("О программе", self)

        m_file = self.menuBar().addMenu("&Файл")
        m_file.addActions([self.act_open, self.act_open_deg, self.act_settings])
        m_file.addSeparator()
        m_file.addAction(self.act_exit)
        m_analysis = self.menuBar().addMenu("&Анализ")
        m_analysis.addActions([self.act_prep, self.act_deg, self.act_ora, self.act_plots])
        m_export = self.menuBar().addMenu("&Экспорт")
        m_export.addActions([self.act_exp_deg, self.act_exp_all,
                             self.act_exp_plot, self.act_exp_ora])
        m_help = self.menuBar().addMenu("&Справка")
        m_help.addAction(self.act_about)

        self.act_open.triggered.connect(self._open_counts)
        self.act_open_deg.triggered.connect(self._open_deg_results)
        self.act_settings.triggered.connect(self._show_settings)
        self.act_exit.triggered.connect(self.close)
        self.act_prep.triggered.connect(self._start_prep)
        self.act_deg.triggered.connect(self._start_deg)
        self.act_ora.triggered.connect(self._start_ora)
        self.act_plots.triggered.connect(self._rebuild_plots)
        self.btn_deg.clicked.connect(self._start_deg)
        self.btn_ora.clicked.connect(self._start_ora)
        self.btn_plots.clicked.connect(self._rebuild_plots)
        self.act_exp_deg.triggered.connect(lambda: self._export_table("deg"))
        self.act_exp_all.triggered.connect(lambda: self._export_table("all"))
        self.act_exp_ora.triggered.connect(lambda: self._export_table("ora"))
        self.act_exp_plot.triggered.connect(self._export_plot)
        self.act_about.triggered.connect(self._about)

        # Любое изменение групп/порогов сразу пересчитывает доступность кнопок.
        self.cmb_test.currentTextChanged.connect(lambda _: self._update_state())
        self.cmb_ref.currentTextChanged.connect(lambda _: self._update_state())
        self.spin_fdr.valueChanged.connect(lambda _: self._update_state())
        self.spin_fc.valueChanged.connect(lambda _: self._update_state())

        self.statusBar().showMessage("Готов: откройте матрицу счетов (Файл -> Открыть).")

    def _make_table(self, model: GeneTableModel) -> QTableView:
        view = QTableView()
        proxy = _SortProxy(self)
        proxy.setSourceModel(model)
        view.setModel(proxy)
        view.setAlternatingRowColors(True)
        view.verticalHeader().setDefaultSectionSize(20)
        view.horizontalHeader().sectionClicked.connect(
            lambda i, v=view: self._on_header_clicked(v, i))
        return view

    def _on_header_clicked(self, view: QTableView, idx: int) -> None:
        """@brief Первый клик по столбцу - убывание, повторный - переключение порядка."""
        prev = self._sort_state.get(view)
        if prev is not None and prev[0] == idx:
            order = (Qt.AscendingOrder if prev[1] == Qt.DescendingOrder
                     else Qt.DescendingOrder)
        else:
            order = Qt.DescendingOrder
        self._sort_state[view] = (idx, order)
        view.horizontalHeader().setSortIndicator(idx, order)
        try:
            view.model().sort(idx, order)
        except Exception as exc:
            self._log(f"Сортировка не выполнена: {type(exc).__name__}: {exc}")
            return
        name = view.model().headerData(idx, Qt.Horizontal, Qt.DisplayRole)
        self._log(f"Сортировка '{name}': "
                  + ("убывание" if order == Qt.DescendingOrder else "возрастание"))

    def _clear_sort(self, view: QTableView) -> None:
        view.horizontalHeader().setSortIndicatorShown(False)
        self._sort_state.pop(view, None)
        try:
            view.model().sort(-1, Qt.AscendingOrder)   # -1 = порядок источника
        except Exception:
            pass

    # ------------------------------------------------------------- состояние
    def _log(self, msg: str) -> None:
        self.log_view.appendPlainText(msg)

    def _set_busy(self, busy: bool) -> None:
        self._busy = busy
        self._update_state()
        self.statusBar().showMessage("Вычисление..." if busy else "Готов.")

    def _update_state(self) -> None:
        has_path = self.counts_path is not None
        has_pp = self.pp is not None
        has_deg = self.deg is not None
        has_ora = self.ora is not None
        busy = self._busy
        test, ref = self.cmb_test.currentText(), self.cmb_ref.currentText()
        groups_ok = bool(test) and bool(ref) and test != ref
        # Графики и ORA допустимы только для завершённого контраста: иначе
        # подписи/содержимое графиков противоречили бы таблицам результатов.
        contrast_ok = has_deg and (test, ref) == self._deg_contrast
        self.act_open.setEnabled(not busy)
        self.act_prep.setEnabled(has_path and not busy)
        self.act_open_deg.setEnabled(has_pp and not busy)
        for a in (self.act_deg, self.btn_deg):
            a.setEnabled(has_pp and groups_ok and not busy)
        for a in (self.act_ora, self.btn_ora, self.act_plots, self.btn_plots):
            a.setEnabled(has_deg and contrast_ok and not busy)
        self.act_exp_deg.setEnabled(has_deg)
        self.act_exp_all.setEnabled(has_deg)
        self.act_exp_ora.setEnabled(has_ora)
        self.act_exp_plot.setEnabled(self.plot_win is not None and self.plot_win.has_plots())
        if has_deg and not contrast_ok and not busy:
            self.statusBar().showMessage(
                f"Группы панели отличаются от контраста "
                f"{self._deg_contrast[0]} vs {self._deg_contrast[1]}: "
                f"доступен только пересчёт DEG.")

    def _on_error(self, msg: str) -> None:
        self._log(f"ОШИБКА: {msg}")
        self._set_busy(False)
        QMessageBox.critical(self, "Ошибка конвейера", msg)

    # ------------------------------------------------------------- этап 1
    def _open_counts(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Матрица счетов", "",
            "Таблицы (*.xlsx *.xls *.csv *.tsv *.txt);;Все файлы (*)")
        if not path:
            return
        self.counts_path = path
        self._log(f"Выбран файл: {path}")
        self._start_prep()

        # ---------------------------------------------------------- загрузка DEG
    def _open_deg_results(self) -> None:
        """@brief Загрузка готовых результатов этапа 2 (results_*.csv) вместо
        пересчёта DESeq2. Требует завершённого этапа 1: группы, подписи генов
        и log-CPM для heatmap/PCA берутся оттуда; этап 1 с CSV-кэшём быстр.
        Таблица DEG восстанавливается из полной таблицы по текущим порогам
        панели; контраст - из имени файла, при неудаче - из выбора панели
        с предупреждением в протокол."""
        if self._busy or self.pp is None:
            QMessageBox.warning(self, "Загрузка DEG",
                                "Сначала загрузите матрицу счетов (этап 1): "
                                "группы и подписи графиков берутся из неё.")
            return
        path, _ = QFileDialog.getOpenFileName(
            self, "Полная таблица результатов этапа 2 (CSV)", "",
            "CSV (*.csv);;Все файлы (*)")
        if not path:
            return
        base = os.path.basename(path)
        if base.startswith("deg_"):
            # deg_<TAG>.csv - отфильтрованный список: в нём нет NS-генов.
            # Полная таблица лежит рядом под именем results_<TAG>.csv.
            cand = os.path.join(os.path.dirname(path),
                                base.replace("deg_", "results_", 1))
            if os.path.exists(cand):
                ans = QMessageBox.question(
                    self, "Загрузка DEG",
                    f"Выбран {base} - отфильтрованный список DEG: в нём нет "
                    f"незначимых генов, поэтому таблица «Все гены», серое облако "
                    f"volcano и фон ORA восстановлены быть не могут. Рядом есть "
                    f"полная таблица {os.path.basename(cand)}: использовать её?")
                if ans == QMessageBox.Yes:
                    path = cand
        try:
            res_df = self._read_results_csv(path)
        except Exception as exc:
            QMessageBox.critical(self, "Загрузка DEG", f"Не удалось прочитать файл: {exc}")
            return
        universe = self.pp.filtered.index
        inter = res_df.index.intersection(universe)
        if len(inter) < 0.5 * len(res_df.index):
            QMessageBox.critical(
                self, "Загрузка DEG",
                "Загруженная таблица пересекается менее чем наполовину с матрицей "
                "этапа 1: файлы принадлежат разным датасетам.")
            return
        cover = len(inter) / max(1, len(universe))
        if cover < 0.9:
            QMessageBox.critical(
                self, "Загрузка DEG",
                f"Таблица покрывает лишь {cover:.1%} протестированных генов "
                f"({len(inter)} из {len(universe)}): это отфильтрованный список DEG, "
                f"а не полная таблица результатов. Откройте results_<контраст>.csv "
                f"(этап 2 кладёт его рядом с deg_<контраст>.csv).")
            return
        contrast = self._parse_contrast_from_name(os.path.basename(path))
        if contrast is None:
            contrast = (self.cmb_test.currentText(), self.cmb_ref.currentText())
            self._log("Предупреждение: контраст не распознан по имени файла; "
                      "взяты группы из текущего выбора панели.")
        test, ref = contrast
        fdr = self.spin_fdr.value()
        lfc_thr = math.log2(self.spin_fc.value())
        mask = (res_df["padj"] < fdr) & (res_df["log2FC"].abs() >= lfc_thr)
        deg_df = res_df.loc[mask].sort_values("padj")
        self.deg = DegResult(results=res_df, deg=deg_df,
                             contrast=("group", test, ref),
                             n_up=int((deg_df["log2FC"] > 0).sum()),
                             n_down=int((deg_df["log2FC"] < 0).sum()))
        self._deg_contrast = (test, ref)
        # ORA прежнего контраста недействительна (аналог _on_deg_done).
        had_ora = self.ora is not None
        self.ora = None
        self.model_ora.set_dataframe(pd.DataFrame())
        self._clear_sort(self.view_ora)
        if had_ora:
            self._log("Таблица ORA сброшена: рассчитана для другого контраста.")
        for cmb, val in ((self.cmb_test, test), (self.cmb_ref, ref)):
            i = cmb.findText(val)
            if i >= 0:
                cmb.setCurrentIndex(i)
        self.model_deg.set_dataframe(deg_df, fdr)
        self._clear_sort(self.view_deg)
        self.model_all.set_dataframe(res_df, fdr)
        self._clear_sort(self.view_all)
        self.view_deg.resizeColumnsToContents()
        self.view_all.resizeColumnsToContents()
        self.setWindowTitle(f"RNA-seq DEG Analyzer — {test} vs {ref} (DEG из файла)")
        self._log(f"DEG загружен из файла: {os.path.basename(path)}; "
                  f"генов {len(res_df)}, DEG {len(deg_df)} "
                  f"(up {self.deg.n_up}, down {self.deg.n_down}); "
                  f"контраст {test} vs {ref}; пороги панели "
                  f"(FDR {fdr}, minFC {self.spin_fc.value()}).")
        self._update_state()
        self.statusBar().showMessage("DEG загружен из файла: этап 2 пропущен.")
        if self.plot_win is not None and self.plot_win.isVisible():
            self._rebuild_plots()   # старые вкладки, включая dotplot, недействительны

    @staticmethod
    def _read_results_csv(path: str) -> pd.DataFrame:
        """@brief Чтение таблицы результатов этапа 2 с устойчивостью к
        разделителю (',', затем ';') и к имени колонки log2FoldChange."""
        df = pd.read_csv(path, index_col=0)
        if df.shape[1] < 2:
            df = pd.read_csv(path, index_col=0, sep=";")
        df.columns = [str(c).strip() for c in df.columns]
        df = df.rename(columns={"log2FoldChange": "log2FC"})
        missing = {"log2FC", "padj"} - set(df.columns)
        if missing:
            raise ValueError(f"Отсутствуют колонки {missing}.")
        df.index = df.index.astype(str).str.strip()
        return df

    def _parse_contrast_from_name(self, fname: str):
        """@brief Разбор контраста из имени файла (results_MY1-Fat_OM1.csv и т.п.):
        метка после префикса results_/deg_ разбивается по '-' в точке, где обе
        части совпадают с известными группами этапа 1.
        @return (test, ref) или None, если разбор невозможен."""
        stem = os.path.splitext(fname)[0]
        tag = stem
        for pref in ("results_", "deg_"):
            if tag.startswith(pref):
                tag = tag[len(pref):]
                break
        groups = set(self.groups.unique()) if self.groups is not None else set()
        parts = tag.split("-")
        for i in range(1, len(parts)):
            test, ref = "-".join(parts[:i]), "-".join(parts[i:])
            if test in groups and ref in groups:
                return test, ref
        return None

    def _start_prep(self) -> None:
        if self._busy or not self.counts_path:
            return
        self._set_busy(True)
        self._worker = PrepWorker(self.counts_path, self.cfg, self)
        self._worker.log.connect(self._log)
        self._worker.error.connect(self._on_error)
        self._worker.done.connect(self._on_prep_done)
        self._worker.start()

    def _refresh_labels(self) -> None:
        if self.pp is None:
            return
        mp = self.cfg.mapping_file()
        if mp and os.path.exists(mp):
            try:
                from enrichment import load_id_mapping
                self.mapping = load_id_mapping(mp)
                self.labels = make_display_labels(self.pp.filtered.index, self.mapping)
                self._log(f"Отображаемый маппинг: {len(self.mapping)} пар.")
            except Exception as exc:
                self._log(f"Предупреждение: маппинг не читается ({exc}); подписи = ID.")
        else:
            self.mapping, self.labels = None, None

    def _on_prep_done(self, pp, groups) -> None:
        self.pp, self.groups = pp, groups
        names = sorted(groups.unique())
        for cmb in (self.cmb_test, self.cmb_ref):
            cmb.clear()
            cmb.addItems(names)
        if len(names) >= 2:
            self.cmb_test.setCurrentIndex(0)
            self.cmb_ref.setCurrentIndex(1)
        self._refresh_labels()
        # Результаты прежних этапов более не применимы к новым данным.
        self.deg, self.ora, self._deg_contrast = None, None, None
        for model, view in ((self.model_deg, self.view_deg),
                            (self.model_all, self.view_all),
                            (self.model_ora, self.view_ora)):
            model.set_dataframe(pd.DataFrame())
            self._clear_sort(view)
        if self.plot_win is not None:
            self.plot_win.hide()
        libs = pp.lib_sizes_raw
        self._log(f"Размеры библиотек: min {int(libs.min())}, max {int(libs.max())}.")
        self._set_busy(False)
        self.statusBar().showMessage("Этап 1 завершён: данные загружены.")

    # ------------------------------------------------------------- этап 2
    def _start_deg(self) -> None:
        if self._busy or self.pp is None:
            return
        test, ref = self.cmb_test.currentText(), self.cmb_ref.currentText()
        if not test or not ref or test == ref:
            QMessageBox.warning(self, "Параметры", "Группы test и reference должны различаться.")
            return
        self.cfg.fdr_cutoff = self.spin_fdr.value()
        self.cfg.min_fold_change = self.spin_fc.value()
        self._set_busy(True)
        self._worker = DegWorker(self.pp.filtered, self.groups, test, ref, self.cfg, self)
        self._worker.log.connect(self._log)
        self._worker.error.connect(self._on_error)
        self._worker.done.connect(self._on_deg_done)
        self._worker.start()

    def _on_deg_done(self, res) -> None:
        had_ora = self.ora is not None
        self.deg = res
        self._deg_contrast = (res.contrast[1], res.contrast[2])
        self.ora = None                      # ORA прежнего контраста недействительна
        self.model_ora.set_dataframe(pd.DataFrame())
        self._clear_sort(self.view_ora)
        if had_ora:
            self._log("Таблица ORA сброшена: рассчитана для другого контраста.")
        fdr = self.spin_fdr.value()
        self.model_deg.set_dataframe(res.deg, fdr)
        self._clear_sort(self.view_deg)
        self.model_all.set_dataframe(res.results, fdr)
        self._clear_sort(self.view_all)
        self.view_deg.resizeColumnsToContents()
        self.view_all.resizeColumnsToContents()
        self.setWindowTitle(f"RNA-seq DEG Analyzer — {res.contrast[1]} vs {res.contrast[2]}")
        self._set_busy(False)
        # Автопостроения графиков нет: окно появится только по команде.
        # Но если окно графиков открыто, его содержимое устарело - обновляем.
        if self.plot_win is not None and self.plot_win.isVisible():
            self._rebuild_plots()

    # ------------------------------------------------------------- этап 3
    def _start_ora(self) -> None:
        if self._busy or self.deg is None:
            return
        if not os.path.exists(self.cfg.gmt_file()):
            QMessageBox.warning(self, "Настройки",
                                "Не указан файл GMT базы путей. Открою настройки.")
            self._show_settings()
            if not os.path.exists(self.cfg.gmt_file()):
                return
        self._set_busy(True)
        self._worker = OraWorker(self.deg.deg, self.deg.results.index, self.cfg, self)
        self._worker.log.connect(self._log)
        self._worker.error.connect(self._on_error)
        self._worker.done.connect(self._on_ora_done)
        self._worker.start()

    def _on_ora_done(self, ora_df, mapping) -> None:
        self.ora = ora_df
        self.ora_mapping = mapping           # маппинг ORA; отображаемый self.mapping не трогает
        self.model_ora.set_dataframe(ora_df.reset_index(drop=True))
        self._clear_sort(self.view_ora)
        self.view_ora.resizeColumnsToContents()
        self._set_busy(False)
        if self.plot_win is not None and self.plot_win.isVisible():
            self._rebuild_plots()            # добавить dotplot-вкладки в открытое окно

    # ------------------------------------------------------------- графики
    def _rebuild_plots(self) -> None:
        """@brief Построить фигуры для ЗАВЕРШЁННОГО контраста и открыть окно графиков.
        Каждый график строится в собственном try/except: отказ одного
        не лишает пользователя остальных."""
        if self.deg is None or self.pp is None:
            return
        test, ref = self._deg_contrast
        if (self.cmb_test.currentText(), self.cmb_ref.currentText()) != (test, ref):
            return
        cfg = self.cfg
        fdr = self.spin_fdr.value()
        lfc_thr = math.log2(self.spin_fc.value())
        named = []

        try:
            named.append(("Volcano",
                          plot_volcano(self.deg.results, fdr_thr=fdr,
                                       lfc_thr=lfc_thr, top_n=cfg.top_annot,
                                       labels=self.labels,
                                       title=f"Volcano: {test} vs {ref}")))
        except Exception as exc:
            self._log(f"Volcano не построен: {type(exc).__name__}: {exc}")

        try:
            logcpm, groups = self.pp.logcpm, self.groups
            if self.chk_heat.isChecked():
                cols = [s for s in logcpm.columns if groups.get(s) in (test, ref)]
                logcpm_h, groups_h = logcpm.loc[:, cols], groups.reindex(cols)
            else:
                logcpm_h, groups_h = logcpm, groups
            named.append(("Heatmap",
                          plot_heatmap(logcpm_h, self.deg.deg, groups=groups_h,
                                       top_n=cfg.top_heat, labels=self.labels,
                                       title=f"Top-{cfg.top_heat} DEG: {test} vs {ref}")))
        except Exception as exc:
            self._log(f"Heatmap не построен: {type(exc).__name__}: {exc}")

        try:
            named.append(("PCA",
                          plot_pca(self.pp.logcpm, groups=self.groups,
                                   title="PCA (all samples)")))
        except Exception as exc:
            self._log(f"PCA не построен: {type(exc).__name__}: {exc}")

        if self.ora is not None:
            for d in ("Up", "Down"):
                try:
                    sub = self.ora[(self.ora["direction"] == d)
                                   & (self.ora["qvalue"] < fdr)]
                    if sub.empty:
                        self._log(f"[{d}] dotplot пропущен: нет значимых путей.")
                        continue
                    named.append((f"Dotplot {d}",
                                  plot_enrichment_dotplot(sub, top_n=cfg.top_dot,
                                                          title=f"Enrichment dotplot ({d})")))
                except Exception as exc:
                    self._log(f"Dotplot {d} не построен: {type(exc).__name__}: {exc}")

        if not named:
            QMessageBox.warning(self, "Графики",
                                "Ни один график не построен. Подробности в протоколе.")
            return

        if self.plot_win is None:
            self.plot_win = PlotsWindow(self)
        self.plot_win.set_plots(named, f"{test} vs {ref} "
                                f"(FDR {fdr:g}, minFC {self.spin_fc.value():g})")
        self.plot_win.show()
        self.plot_win.raise_()
        self._update_state()
        self.statusBar().showMessage("Графики построены в отдельном окне.")

    # ------------------------------------------------------------- экспорт
    def _export_table(self, kind: str) -> None:
        df = {"deg": self.deg.deg if self.deg else None,
              "all": self.deg.results if self.deg else None,
              "ora": self.ora}.get(kind)
        if df is None or df.empty:
            QMessageBox.warning(self, "Экспорт", "Таблица пуста: сначала выполните этап.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Сохранить таблицу", "",
                                              "CSV (*.csv);;Все файлы (*)")
        if not path:
            return
        try:
            df.to_csv(path, sep=self.cfg.csv_sep, index=(kind != "ora"))
            self._log(f"Экспортировано: {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Экспорт",
                                 f"Не удалось сохранить файл:\n{exc}")

    def _export_plot(self) -> None:
        canvas = self.plot_win.current_canvas() if self.plot_win is not None else None
        if canvas is None:
            QMessageBox.warning(self, "Экспорт", "Нет построенного графика.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Сохранить график", "",
                                              "PNG (*.png);;SVG (*.svg)")
        if not path:
            return
        try:
            canvas.figure.savefig(path, dpi=200, bbox_inches="tight")
            self._log(f"График сохранён: {path}")
        except Exception as exc:
            QMessageBox.critical(self, "Экспорт",
                                 f"Не удалось сохранить график:\n{exc}")

    # ------------------------------------------------------------- прочее
    def _show_settings(self) -> None:
        dlg = SettingsDialog(self.cfg, self)
        if dlg.exec_() == SettingsDialog.Accepted:
            self._log("Настройки обновлены и сохранены в settings.json.")
            self._refresh_labels()
            if self.plot_win is not None and self.plot_win.isVisible():
                self._rebuild_plots()

    def _about(self) -> None:
        QMessageBox.information(
            self, "О программе",
            "Анализ дифференциальной экспрессии RNA-seq (десктоп).\n"
            "Этап 1: фильтр низких счетов (min CPM / n libraries) и edgeR log-CPM.\n"
            "Этап 2: DESeq2 через PyDESeq2 (дизайн ~group, парный контраст, BH-поправка).\n"
            "Этап 3: ORA (односторонний тест Фишера) раздельно по up/down,\n"
            "фон - все протестированные гены, база путей - локальный GMT.\n"
            "Визуализация: volcano, heatmap, PCA, dotplot обогащения (отдельное окно).")

    def closeEvent(self, event) -> None:
        try:
            self.cfg.save()
        except Exception as exc:
            try:
                self._log(f"Не удалось сохранить settings.json: {exc}")
            except Exception:
                pass
        super().closeEvent(event)
