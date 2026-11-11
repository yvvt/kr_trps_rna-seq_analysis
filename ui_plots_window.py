"""
@brief  Отдельное окно графиков: создаётся и показывается только по команде
«Построить графики» главного окна. Содержит вкладки с фигурами (Volcano,
Heatmap, PCA, Dotplot Up/Down), каждая со своим тулбаром навигации/сохранения.
Вынесено из главного окна, чтобы таблицы и графики не конкурировали за место;
фигуры строит MainWindow из завершённых результатов этапов 2-3 и ТЕКУЩИХ
порогов панели параметров, но строго для контраста последнего завершённого DEG.
"""
from __future__ import annotations

import matplotlib.pyplot as plt
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (QMainWindow, QTabWidget, QWidget, QVBoxLayout,
                             QLabel)
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg, NavigationToolbar2QT


class _ResizingCanvas(FigureCanvasQTAgg):
    """@brief Полотно, вызывающее замыкание пересчёта полей фигуры при ресайзе.
    Нужно фигурам с ручным размещением осей (clustermap): движки разметки их
    не обслуживают, поэтому поля поддерживаются замыканием fig._relayout."""

    def resizeEvent(self, event):
        super().resizeEvent(event)
        relayout = getattr(self.figure, "_relayout", None)
        if relayout is not None:
            relayout(self.figure)


class PlotTab(QWidget):
    """@brief Вкладка графика: тулбар + полотно. Все фигуры, включая heatmap,
    растягиваются под размер виджета единообразно; поля heatmap поддерживает
    _ResizingCanvas через fig._relayout."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self._lay = QVBoxLayout(self)
        self._lay.setContentsMargins(0, 0, 0, 0)
        self.canvas = None
        self.toolbar = None
        self._placeholder = QLabel("График ещё не построен")
        self._placeholder.setAlignment(Qt.AlignCenter)
        self._lay.addWidget(self._placeholder)

    def _draw_safe(self, fig) -> None:
        """@brief Отрисовка с деградацией layout-движка.
        Если все движки отказали, последняя попытка без движка;
        исключение не пробрасывается в событийный цикл."""
        has_manual = getattr(fig, "_relayout", None) is not None
        engines = (None,) if has_manual else (None, "tight", "none")
        for eng in engines:
            try:
                if eng is not None:
                    fig.set_layout_engine(eng)
                self.canvas.draw()
                return
            except Exception:
                continue
        # Все варианты отказали: последняя попытка без движка.
        try:
            fig.set_layout_engine(None)
            self.canvas.draw()
        except Exception:
            pass  # Полотно останется пустым; причина видна в crash.log.
        
    def set_figure(self, fig) -> None:
        if self.canvas is not None:
            old_fig = self.canvas.figure
            for w in (self.toolbar, self.canvas):
                self._lay.removeWidget(w)
                w.deleteLater()
            plt.close(old_fig)
        self._placeholder.hide()
        self.canvas = _ResizingCanvas(fig)
        self.toolbar = NavigationToolbar2QT(self.canvas, self)
        self._lay.addWidget(self.toolbar)
        self._lay.addWidget(self.canvas)
        self._draw_safe(fig)


class PlotsWindow(QMainWindow):
    """@brief Окно графиков; содержимое полностью заменяется вызовом set_plots().
    Закрытие окна не уничтожает объект: главное окно проверяет isVisible(),
    чтобы решать, обновлять ли открытое окно после новых результатов."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Графики")
        self.resize(950, 720)
        self.tabs = QTabWidget()
        self.setCentralWidget(self.tabs)

    def set_plots(self, named_figs: list, subtitle: str) -> None:
        """@brief Заменить все вкладки новыми фигурами.
        @param named_figs  список пар (имя вкладки, matplotlib Figure);
        @param subtitle    контраст и пороги для заголовка окна."""
        self._clear()
        for name, fig in named_figs:
            tab = PlotTab()
            tab.set_figure(fig)
            self.tabs.addTab(tab, name)
        self.setWindowTitle(f"Графики — {subtitle}")

    def _clear(self) -> None:
        while self.tabs.count():
            w = self.tabs.widget(0)
            if getattr(w, "canvas", None) is not None:
                plt.close(w.canvas.figure)
            self.tabs.removeTab(0)
            w.deleteLater()

    def has_plots(self) -> bool:
        return self.tabs.count() > 0

    def current_canvas(self):
        """@brief Полотно активной вкладки или None (для экспорта)."""
        w = self.tabs.currentWidget()
        return getattr(w, "canvas", None) if w is not None else None
