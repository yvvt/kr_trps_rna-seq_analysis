import sys
import faulthandler
import traceback

import matplotlib
matplotlib.use("Qt5Agg")


def _excepthook(exc_type, exc, tb) -> None:
    """@brief Перехват необработанных исключений: дамп в crash.log и диалог.
    Без этого PyQt5 завершает процесс молча (исключение в слоте или в
    виртуальном методе, вызванном из C++)."""
    msg = "".join(traceback.format_exception(exc_type, exc, tb))
    sys.__excepthook__(exc_type, exc, tb)
    with open("crash.log", "a", encoding="utf-8") as fh:
        fh.write(msg + "\n")
    try:
        from PyQt5.QtWidgets import QMessageBox
        QMessageBox.critical(None, "Необработанное исключение", msg[-2000:])
    except Exception:
        pass


##sys.excepthook = _excepthook
##faulthandler.enable()          # дамп Python-трейса при segfault/abort в stderr

from PyQt5.QtWidgets import QApplication
from ui_main_window import MainWindow


def main() -> None:
    app = QApplication(sys.argv)
    app.setApplicationName("RNA-seq DEG Analyzer")
    win = MainWindow()
    win.show()
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
