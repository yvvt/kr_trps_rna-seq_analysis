"""
@brief  Диалог настроек: параметры этапа 1, файлы баз этапа 3, пределы графиков и экспорт.
FDR и min fold-change здесь НЕ дублируются: они живут в боковой панели главного окна
как рабочие параметры текущего сравнения (единый источник истины).
"""
from __future__ import annotations

from PyQt5.QtWidgets import (QDialog, QTabWidget, QWidget, QFormLayout, QVBoxLayout,
                             QHBoxLayout, QLineEdit, QDoubleSpinBox, QSpinBox, QCheckBox,
                             QPushButton, QDialogButtonBox, QFileDialog)

from config import AppConfig, APP_DIR, resolve_path, relativize_path

import os

class _PathRow(QWidget):
    """@brief Строка 'путь + кнопка обзора' для файловых настроек."""

    def __init__(self, value: str = "", caption: str = "Выбор файла",
                 filt: str = "Все файлы (*)", parent=None):
        super().__init__(parent)
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.edit = QLineEdit(value)
        btn = QPushButton("...")
        btn.setFixedWidth(28)
        btn.clicked.connect(lambda: self._browse(caption, filt))
        lay.addWidget(self.edit)
        lay.addWidget(btn)

    def _browse(self, caption: str, filt: str) -> None:
        start = resolve_path(self.edit.text())
        if not os.path.isdir(os.path.dirname(start)):
            start = APP_DIR
        path, _ = QFileDialog.getOpenFileName(self, caption, start, filt)
        if path:
            self.edit.setText(path)

    def text(self) -> str:
        return self.edit.text().strip()


class SettingsDialog(QDialog):
    """@brief Редактор AppConfig; запись в конфиг и на диск только при Ok."""

    def __init__(self, cfg: AppConfig, parent=None):
        super().__init__(parent)
        self._cfg = cfg
        self.setWindowTitle("Настройки")
        self.resize(560, 420)

        tabs = QTabWidget()

        w1 = QWidget(); f1 = QFormLayout(w1)
        self.sheet = QLineEdit(cfg.sheet)
        self.min_cpm = QDoubleSpinBox(); self.min_cpm.setRange(0.0, 100.0)
        self.min_cpm.setDecimals(2); self.min_cpm.setValue(cfg.min_cpm)
        self.min_lib = QSpinBox(); self.min_lib.setRange(1, 100)
        self.min_lib.setValue(cfg.min_libraries)
        self.prior = QDoubleSpinBox(); self.prior.setRange(0.0, 100.0)
        self.prior.setDecimals(1); self.prior.setValue(cfg.prior_count)
        self.cache = QCheckBox("Держать CSV-кэш прочитанной матрицы")
        self.cache.setChecked(cfg.use_cache)
        f1.addRow("Имя листа xlsx:", self.sheet)
        f1.addRow("Min CPM (фильтр низких счетов):", self.min_cpm)
        f1.addRow("n libraries (фильтр):", self.min_lib)
        f1.addRow("prior count (edgeR log-CPM):", self.prior)
        f1.addRow(self.cache)
        tabs.addTab(w1, "Данные (этап 1)")

        w2 = QWidget(); f2 = QFormLayout(w2)
        self.gmt = _PathRow(cfg.gmt_path, "База путей (GMT)", "GMT (*.gmt);;Все файлы (*)")
        self.mapping = _PathRow(cfg.mapping_path, "Маппинг Ensembl -> symbol",
                                "Таблицы (*.tsv *.csv *.txt);;Все файлы (*)")
        self.min_set = QSpinBox(); self.min_set.setRange(1, 100)
        self.min_set.setValue(cfg.min_set_size)
        self.max_set = QSpinBox(); self.max_set.setRange(2, 100000)
        self.max_set.setValue(cfg.max_set_size)
        f2.addRow("Файл GMT (пути):", self.gmt)
        f2.addRow("Файл маппинга ID:", self.mapping)
        f2.addRow("Мин. размер пути (в фоне):", self.min_set)
        f2.addRow("Макс. размер пути:", self.max_set)
        tabs.addTab(w2, "Обогащение (этап 3)")

        w3 = QWidget(); f3 = QFormLayout(w3)
        self.top_annot = QSpinBox(); self.top_annot.setRange(0, 100)
        self.top_annot.setValue(cfg.top_annot)
        self.top_heat = QSpinBox(); self.top_heat.setRange(2, 500)
        self.top_heat.setValue(cfg.top_heat)
        self.top_dot = QSpinBox(); self.top_dot.setRange(1, 100)
        self.top_dot.setValue(cfg.top_dot)
        self.sep = QLineEdit(cfg.csv_sep)
        f3.addRow("Аннотаций на volcano (топ по padj):", self.top_annot)
        f3.addRow("Генов на heatmap:", self.top_heat)
        f3.addRow("Путей на dotplot:", self.top_dot)
        f3.addRow("Разделитель CSV при экспорте:", self.sep)
        tabs.addTab(w3, "Графики и экспорт")

        buttons = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        root = QVBoxLayout(self)
        root.addWidget(tabs)
        root.addWidget(buttons)

    def accept(self) -> None:
        c = self._cfg
        c.sheet = self.sheet.text().strip() or "gene_count"
        c.min_cpm = self.min_cpm.value()
        c.min_libraries = self.min_lib.value()
        c.prior_count = self.prior.value()
        c.use_cache = self.cache.isChecked()
        c.gmt_path = relativize_path(self.gmt.text())
        c.mapping_path = relativize_path(self.mapping.text())
        c.min_set_size = self.min_set.value()
        c.max_set_size = self.max_set.value()
        c.top_annot = self.top_annot.value()
        c.top_heat = self.top_heat.value()
        c.top_dot = self.top_dot.value()
        c.csv_sep = self.sep.text() or ";"
        c.save()
        super().accept()
