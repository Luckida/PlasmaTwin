"""Bootstrap checks require only the standard library, not numerical packages."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import Mock, patch

import launch_probe


class StartupChecks(unittest.TestCase):
    def probe(self, version=(3, 11, 0), bits=64, implementation='CPython', tk_error=None):
        with patch.object(launch_probe.sys, 'version_info', version), \
             patch.object(launch_probe.struct, 'calcsize', return_value=bits // 8), \
             patch.object(launch_probe.platform, 'python_implementation', return_value=implementation), \
             patch.object(launch_probe, 'check_tk', **({'side_effect': tk_error} if tk_error else {'return_value': '8.6.13'})):
            return launch_probe.inspect_runtime()

    def test_python_311_64_with_tk_is_accepted(self):
        report = self.probe()
        self.assertTrue(report['ok']);self.assertEqual(report['problems'], [])

    def test_older_python_is_rejected_even_with_tk(self):
        self.assertFalse(self.probe(version=(3, 10, 12))['ok'])

    def test_32_bit_python_is_rejected(self):
        self.assertFalse(self.probe(bits=32)['ok'])

    def test_missing_tcl_resources_are_rejected(self):
        report = self.probe(tk_error=RuntimeError('Cannot find init.tcl'))
        self.assertFalse(report['ok']);self.assertFalse(report['tkinter'])
        self.assertIn('init.tcl', report['problems'][0])

    def test_gui_probe_rejects_working_tcl_when_tk_cannot_open(self):
        import tkinter

        interpreter = Mock()
        interpreter.eval.return_value = '8.6.13'
        interpreter.loadtk.side_effect = tkinter.TclError('cannot load tk.tcl')
        with patch.object(tkinter, 'Tcl', return_value=interpreter):
            self.assertTrue(launch_probe.inspect_runtime()['ok'])
            report = launch_probe.inspect_runtime(require_window=True)
        self.assertFalse(report['ok'])
        self.assertIn('cannot load tk.tcl', report['problems'][0])

    def test_non_cpython_runtime_is_rejected(self):
        self.assertFalse(self.probe(implementation='PyPy')['ok'])

    def test_paths_with_spaces_and_cyrillic_survive_json(self):
        executable = 'C:/Пользователи/Имя с пробелами/Python311/python.exe'
        with patch.object(launch_probe.sys, 'executable', executable):
            report = self.probe()
        self.assertEqual(json.loads(json.dumps(report, ensure_ascii=True))['executable'], report['executable'])

    def test_real_probe_protocol_and_exit_status(self):
        result = subprocess.run([sys.executable, '-I', str(Path(launch_probe.__file__))], capture_output=True, text=True)
        report = json.loads(result.stdout)
        self.assertEqual(result.returncode, 0 if report['ok'] else 1)
        self.assertTrue(Path(report['executable']).is_file())

    def test_complete_project_check_uses_its_own_launcher(self):
        root = Path(launch_probe.__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory(prefix='Старая кинетика ') as old:
            (Path(old)/'launcher.py').write_text("raise RuntimeError('wrong launcher')\n", encoding='utf-8')
            result = subprocess.run([sys.executable, '-X', 'utf8', str(root/'run.py'), '--check-startup'],
                                    cwd=old, capture_output=True, encoding='utf-8', timeout=20)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn((root/'VERSION.txt').read_text(encoding='utf-8').strip(), result.stdout)

    def test_incomplete_flat_folder_lists_missing_version_module(self):
        root = Path(launch_probe.__file__).resolve().parents[1]
        with tempfile.TemporaryDirectory(prefix='He-kinetics ') as old:
            path = Path(old)
            shutil.copyfile(root/'run.py', path/'run.py')
            (path/'launcher.py').write_text("raise RuntimeError('wrong launcher')\n", encoding='utf-8')
            result = subprocess.run([sys.executable, '-X', 'utf8', str(path/'run.py'), '--check-startup'],
                                    cwd=old, capture_output=True, encoding='utf-8', timeout=20)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('src/project_version.py', result.stderr)
        self.assertIn('START_WINDOWS.bat', result.stderr)
        self.assertNotIn('wrong launcher', result.stderr)


if __name__ == '__main__':
    unittest.main()
