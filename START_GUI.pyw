"""Запуск графического окна с записью причины сбоя."""
import os
from pathlib import Path
import sys
import tempfile
import traceback


def error_dialog(message):
    if os.name == "nt":
        import ctypes

        box = ctypes.windll.user32.MessageBoxW
        box.argtypes = [ctypes.c_void_p, ctypes.c_wchar_p, ctypes.c_wchar_p, ctypes.c_uint]
        box.restype = ctypes.c_int
        box(0, message, "Plasma kinetics — ошибка запуска", 0x10)
    elif sys.stderr is not None:
        print(message, file=sys.stderr)


if __name__ == "__main__":
    try:
        if sys.version_info < (3, 11):
            raise RuntimeError("Этот файл открыт старой версией Python. Запустите START_WINDOWS.bat, чтобы выбрать Python 3.11 или новее.")
        root = Path(__file__).resolve().parent
        if not (root/'run.py').is_file():
            raise RuntimeError(f'Не найден {root/"run.py"}. Распакуйте полный ZIP в отдельную папку.')
        sys.path.insert(0,str(root))
        try:
            from run import load_launcher
        except ImportError as exc:
            raise RuntimeError(f'Файл run.py в {root} не подходит к этому запуску. '
                               'Распакуйте полный ZIP в отдельную папку.') from exc
        load_launcher().main()
    except Exception as error:
        details = traceback.format_exc()
        message = str(error)
        for path in (
            Path(__file__).resolve().parent / "gui_error.log",
            Path(tempfile.gettempdir()) / "plasma_kinetics_gui_error.log",
        ):
            try:
                path.write_text(details, encoding="utf-8")
            except OSError:
                continue
            message += "\n\nЖурнал ошибки\n" + str(path)
            break
        error_dialog(message)
        sys.exit(1)
