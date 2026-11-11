import sys
import faulthandler
import traceback
import matplotlib
matplotlib.use("Qt5Agg")

import os
from config import APP_DIR
_CRASH_LOG = os.path.join(APP_DIR, "crash.log")
try:
    _crash_fh = open(_CRASH_LOG, "a", encoding="utf-8")
except OSError:                      # папка только для чтения: не блокировать запуск
    _crash_fh = open(os.devnull, "a", encoding="utf-8")


def _excepthook(exc_type, exc, tb) -> None:
    """@brief Перехват необработанных исключений: дамп в crash.log и диалог.
    Без этого PyQt5 завершает процесс молча (исключение в слоте или в
    виртуальном методе, вызванном из C++)."""
    msg = "".join(traceback.format_exception(exc_type, exc, tb))
    sys.__excepthook__(exc_type, exc, tb)
    _crash_fh.write(msg + "\n")
    _crash_fh.flush()
    try:
        from PyQt5.QtWidgets import QMessageBox
        QMessageBox.critical(None, "Необработанное исключение", msg[-2000:])
    except Exception:
        pass


sys.excepthook = _excepthook
# Segfault/abort -> crash.log, а не в невидимый stderr.
faulthandler.enable(file=_crash_fh)

from PyQt5.QtWidgets import QApplication
from ui_main_window import MainWindow


def main() -> None:
    app = QApplication(sys.argv)
    app.setApplicationName("RNA-seq DEG Analyzer")
    win = MainWindow()
    win.show()
    try:
        sys.exit(app.exec_())
    except Exception:
        # Последний рубеж: исключение, прошедшее сквозь событийный цикл.
        # SystemExit сюда не попадает (BaseException), штатный выход не ломается.
        msg = traceback.format_exc()
        _crash_fh.write(msg + "\n")
        _crash_fh.flush()
        try:
            from PyQt5.QtWidgets import QMessageBox
            QMessageBox.critical(None, "Критическая ошибка", msg[-2000:])
        except Exception:
            pass
        sys.exit(1)


if __name__ == "__main__":
    main()
