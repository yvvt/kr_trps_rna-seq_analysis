"""
@brief  Главное окно приложения: таблицы результатов (DEG, все гены, ORA),
вкладки графиков (volcano, heatmap, PCA, dotplot Up/Down), боковая панель параметров
сравнения, протокол выполнения и меню экспорта.
Вычисления вынесены в workers.py; окно только оркестрирует этапы и отрисовывает результаты.
Состояние интерфейса: НетДанных -> ДанныеЗагружены -> DEGРассчитаны -> OraРассчитаны.
"""
from __future__ import annotations

import math
import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from PyQt5.QtCore import Qt, QAbstractTableModel, QModelIndex,QSortFilterProxyModel
from PyQt5.QtGui import QColor
from PyQt5.QtWidgets import (QMainWindow, QTableView, QTabWidget, QDockWidget, QWidget,
                             QVBoxLayout, QFormLayout, QComboBox, QDoubleSpinBox, QCheckBox,
                             QPushButton, QFileDialog, QMessageBox, QPlainTextEdit, QLabel,
                             QSplitter, QAction,QScrollArea, QSizePolicy)
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT

from config import AppConfig
from workers import PrepWorker, DegWorker, OraWorker
from plotter import (make_display_labels, plot_volcano, plot_heatmap, plot_pca,
                     plot_enrichment_dotplot)
from ui_settings_dialog import SettingsDialog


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
        col = self._df.columns[index.column()]
        val = self._df.iat[index.row(), index.column()]
        if role == Qt.UserRole:              # сырое значение для сортировки прокси
            return val.item() if isinstance(val, (np.floating, np.integer)) else val
        if role == Qt.DisplayRole:
            return _fmt(val)
        if role == Qt.ForegroundRole and col == "log2FC" and "padj" in self._df.columns:
            padj = self._df["padj"].iat[index.row()]
            if pd.notna(padj) and padj < self._fdr:
                return QColor("#D62728") if val > 0 else QColor("#1F77B4")
        return None

    def headerData(self, section: int, orientation, role: int = Qt.DisplayRole):
        if role != Qt.DisplayRole or self._df.empty:
            return None
        if orientation == Qt.Horizontal:
            return str(self._df.columns[section])
        return str(self._df.index[section])   # вертикаль = ID генов / пути

class _SortProxy(QSortFilterProxyModel):
    """@brief Сортировка по сырым значениям (UserRole): числа (int и float) как числа,
    NaN всегда в конец, разнотипные значения - через строковое представление.
    Тело обёрнуто в try/except: исключение из lessThan, вызванного из C++ std::sort,
    иначе аварийно завершает процесс без диагностики."""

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
    
class PlotTab(QWidget):
    """@brief Вкладка графика: тулбар + полотно; фигуры с флагом _embed_scroll
    (clustermap) встраиваются в QScrollArea в натуральном размере, остальные
    масштабируются под виджет (их поля пересчитывает constrained-движок)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._lay = QVBoxLayout(self)
        self._lay.setContentsMargins(0, 0, 0, 0)
        self.canvas = None
        self.toolbar = None
        self._scroll = None
        self._placeholder = QLabel("График ещё не построен")
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._lay.addWidget(self._placeholder)

    def _draw_safe(self, fig) -> None:
        """@brief Отрисовка с деградацией layout-движка: страховка от дефектов
        matplotlib (ZeroDivisionError constrained-движка на фигурах с colorbar).
        Порядок: текущий движок -> tight -> none."""
        last = None
        for eng in (None, "tight", "none"):
            try:
                if eng is not None:
                    fig.set_layout_engine(eng)
                self.canvas.draw()
                return
            except Exception as exc:
                last = exc
        raise last

    def set_figure(self, fig) -> None:
        if self.canvas is not None:
            old_fig = self.canvas.figure
            for w in (self.toolbar, self._scroll or self.canvas):
                self._lay.removeWidget(w)
                w.deleteLater()
            plt.close(old_fig)
        self._placeholder.hide()
        self.canvas = FigureCanvasQTAgg(fig)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self._lay.addWidget(self.toolbar)
        if getattr(fig, "_embed_scroll", False):
            self.canvas.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
            self._scroll = QScrollArea()
            self._scroll.setWidget(self.canvas)
            self._scroll.setWidgetResizable(False)
            self._lay.addWidget(self._scroll)
        else:
            self._scroll = None
            self._lay.addWidget(self.canvas)
        self._draw_safe(fig)


class MainWindow(QMainWindow):
    """@brief Главное окно; оркестрация этапов 1-3 и визуализации."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.cfg = AppConfig.load()
        self.counts_path = None
        self.pp = None            # PreprocessedData
        self.groups = None        # Series: образец -> группа
        self.deg = None           # DegResult
        self.ora = None           # DataFrame ORA
        self.mapping = None       # dict: id матрицы -> ключ GMT
        self.labels = None        # Series отображаемых имён генов
        self._worker = None
        self._busy = False
        self._sort_state = {}      # {view: (индекс столбца, порядок)}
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

        self.plot_tabs = QTabWidget()
        split = QSplitter(Qt.Horizontal)
        split.addWidget(self.tables_tabs)
        split.addWidget(self.plot_tabs)
        split.setStretchFactor(0, 1)
        split.setStretchFactor(1, 1)
        self.setCentralWidget(split)

        # Боковая панель параметров сравнения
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

        # Протокол
        self.log_dock = QDockWidget("Протокол", self)
        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumBlockCount(5000)
        self.log_dock.setWidget(self.log_view)
        self.addDockWidget(Qt.BottomDockWidgetArea, self.log_dock)

        # Меню
        self.act_open = QAction("Открыть матрицу счетов...", self)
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
        m_file.addActions([self.act_open, self.act_settings])
        m_file.addSeparator()
        m_file.addAction(self.act_exit)
        m_analysis = self.menuBar().addMenu("&Анализ")
        m_analysis.addActions([self.act_prep, self.act_deg, self.act_ora, self.act_plots])
        m_export = self.menuBar().addMenu("&Экспорт")
        m_export.addActions([self.act_exp_deg, self.act_exp_all,
                             self.act_exp_ora, self.act_exp_plot])
        m_help = self.menuBar().addMenu("&Справка")
        m_help.addAction(self.act_about)

        self.act_open.triggered.connect(self._open_counts)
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

        self.statusBar().showMessage("Готов: откройте матрицу счетов (Файл -> Открыть).")

    def _make_table(self, model: GeneTableModel) -> QTableView:
        view = QTableView()
        proxy = _SortProxy(self)
        proxy.setSourceModel(model)
        view.setModel(proxy)
        view.setAlternatingRowColors(True)
        view.verticalHeader().setDefaultSectionSize(20)
        # Индикатор сортировки НЕ показываем до первого клика: он не должен
        # утверждать порядок, которого в данных ещё нет.
        view.horizontalHeader().sectionClicked.connect(
            lambda i, v=view: self._on_header_clicked(v, i))
        return view

    def _on_header_clicked(self, view: QTableView, idx: int) -> None:
        """@brief Первый клик по столбцу - убывание, повторный клик по тому же
        столбцу - переключение порядка. Порядок хранится в self._sort_state,
        а не читается из заголовка; применённый порядок пишется в протокол
        (диагностика на защите и при отладке)."""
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
        self.act_open.setEnabled(not busy)
        self.act_prep.setEnabled(has_path and not busy)
        for a in (self.act_deg, self.btn_deg):
            a.setEnabled(has_pp and not busy)
        for a in (self.act_ora, self.btn_ora):
            a.setEnabled(has_deg and not busy)
        for a in (self.act_plots, self.btn_plots):
            a.setEnabled(has_deg and not busy)
        self.act_exp_deg.setEnabled(has_deg)
        self.act_exp_all.setEnabled(has_deg)
        self.act_exp_ora.setEnabled(has_ora)
        self.act_exp_plot.setEnabled(self.plot_tabs.count() > 0)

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
        if self.cfg.mapping_path and os.path.exists(self.cfg.mapping_path):
            try:
                from enrichment import load_id_mapping
                self.mapping = load_id_mapping(self.cfg.mapping_path)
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
        self.deg = res
        fdr = self.spin_fdr.value()
        self.model_deg.set_dataframe(res.deg, fdr)
        self._clear_sort(self.view_deg)
        self.model_all.set_dataframe(res.results, fdr)
        self._clear_sort(self.view_all)
        self.view_deg.resizeColumnsToContents()
        self.view_all.resizeColumnsToContents()
        tag = f"{res.contrast[1]} vs {res.contrast[2]}"
        self.setWindowTitle(f"RNA-seq DEG Analyzer — {tag}")
        self._set_busy(False)
        self._rebuild_plots()

    # ------------------------------------------------------------- этап 3
    def _start_ora(self) -> None:
        if self._busy or self.deg is None:
            return
        if not self.cfg.gmt_path or not os.path.exists(self.cfg.gmt_path):
            QMessageBox.warning(self, "Настройки",
                                "Не указан файл GMT базы путей. Открою настройки.")
            self._show_settings()
            if not self.cfg.gmt_path:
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
        self._rebuild_plots()

    # ------------------------------------------------------------- графики
    def _clear_plots(self) -> None:
        while self.plot_tabs.count():
            w = self.plot_tabs.widget(0)
            if getattr(w, "canvas", None) is not None:
                plt.close(w.canvas.figure)
            self.plot_tabs.removeTab(0)
            w.deleteLater()

    def _set_plot(self, name: str, fig) -> None:
        idx = -1
        for i in range(self.plot_tabs.count()):
            if self.plot_tabs.tabText(i) == name:
                idx = i
                break
        if idx == -1:
            tab = PlotTab()
            idx = self.plot_tabs.addTab(tab, name)
        self.plot_tabs.widget(idx).set_figure(fig)

    def _rebuild_plots(self) -> None:
        if self.deg is None or self.pp is None:
            return
        cfg = self.cfg
        test, ref = self.cmb_test.currentText(), self.cmb_ref.currentText()
        self._clear_plots()
        lfc_thr = math.log2(cfg.min_fold_change)
        fig_v = plot_volcano(self.deg.results, fdr_thr=self.spin_fdr.value(),
                             lfc_thr=lfc_thr, top_n=cfg.top_annot,
                             labels=self.labels, title=f"Volcano: {test} vs {ref}")
        self._set_plot("Volcano", fig_v)

        logcpm, groups = self.pp.logcpm, self.groups
        if self.chk_heat.isChecked():
            cols = [s for s in logcpm.columns if groups.get(s) in (test, ref)]
            logcpm_h, groups_h = logcpm.loc[:, cols], groups.reindex(cols)
        else:
            logcpm_h, groups_h = logcpm, groups
        fig_h = plot_heatmap(logcpm_h, self.deg.deg, groups=groups_h,
                             top_n=cfg.top_heat, labels=self.labels,
                             title=f"Top-{cfg.top_heat} DEG: {test} vs {ref}")
        self._set_plot("Heatmap", fig_h)
        self._set_plot("PCA", plot_pca(self.pp.logcpm, groups=self.groups,
                                       title="PCA (all samples)"))

        if self.ora is not None:
            for d in ("Up", "Down"):
                sub = self.ora[(self.ora["direction"] == d)
                               & (self.ora["qvalue"] < self.spin_fdr.value())]
                if sub.empty:
                    self._log(f"[{d}] dotplot пропущен: нет значимых путей.")
                    continue
                fig_d = plot_enrichment_dotplot(sub, top_n=cfg.top_dot,
                                                title=f"Enrichment dotplot ({d})")
                self._set_plot(f"Dotplot {d}", fig_d)
        self._update_state()
        self.statusBar().showMessage("Графики построены.")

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
        df.to_csv(path, sep=self.cfg.csv_sep, index=(kind != "ora"))
        self._log(f"Экспортировано: {path}")

    def _export_plot(self) -> None:
        tab = self.plot_tabs.currentWidget()
        if tab is None or getattr(tab, "canvas", None) is None:
            QMessageBox.warning(self, "Экспорт", "Нет активного графика.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Сохранить график", "",
                                              "PNG (*.png);;SVG (*.svg)")
        if not path:
            return
        tab.canvas.figure.savefig(path, dpi=200, bbox_inches="tight")
        self._log(f"График сохранён: {path}")

    # ------------------------------------------------------------- прочее
    def _show_settings(self) -> None:
        dlg = SettingsDialog(self.cfg, self)
        if dlg.exec_() == SettingsDialog.Accepted:
            self._log("Настройки обновлены и сохранены в settings.json.")
            self._refresh_labels()
            if self.deg is not None:
                self._rebuild_plots()

    def _about(self) -> None:
        QMessageBox.information(
            self, "О программе",
            "Анализ дифференциальной экспрессии RNA-seq (десктоп).\n"
            "Этап 1: фильтр низких счетов (min CPM / n libraries) и edgeR log-CPM.\n"
            "Этап 2: DESeq2 через PyDESeq2 (дизайн ~group, парный контраст, BH-поправка).\n"
            "Этап 3: ORA (односторонний тест Фишера) раздельно по up/down,\n"
            "фон - все протестированные гены, база путей - локальный GMT.\n"
            "Визуализация: volcano, heatmap, PCA, dotplot обогащения.")

    def closeEvent(self, event) -> None:
        self.cfg.fdr_cutoff = self.spin_fdr.value()
        self.cfg.min_fold_change = self.spin_fc.value()
        self.cfg.save()
        super().closeEvent(event)
