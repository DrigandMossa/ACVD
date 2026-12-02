"""The two ways acvd starts, which are not the same way.

`python -m acvd` runs acvd/__main__.py with the package already set up.  The frozen
executable runs its entry script as a top-level module with no parent package.  The spec
used to name acvd/__main__.py, whose relative import cannot work that way, so every built
binary raised ImportError before doing anything -- and the smoke tests never noticed
because they all ran `python -m acvd`.  These tests run the entry script the way
PyInstaller runs it.
"""

import os
import re
import subprocess
import sys
import unittest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LAUNCHER = os.path.join(ROOT, "acvd_launch.py")
SPEC = os.path.join(ROOT, "acvd.spec")


def run(args, script=LAUNCHER):
    """Run a script the way PyInstaller does: as a top-level script, not with -m."""
    return subprocess.run([sys.executable, script] + args, cwd=ROOT, capture_output=True,
                          text=True, timeout=120)


class FrozenEntryScript(unittest.TestCase):
    def test_the_launcher_exists(self):
        self.assertTrue(os.path.isfile(LAUNCHER), "acvd_launch.py is the frozen entry point")

    def test_running_it_as_a_plain_script_works(self):
        # This is the exact mode that used to fail.
        done = run(["--version"])
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertNotIn("ImportError", done.stderr)
        self.assertNotIn("relative import", done.stderr)
        self.assertRegex(done.stdout.strip(), r"^acvd \d+\.\d+\.\d+$")

    def test_it_uses_an_absolute_import(self):
        source = open(LAUNCHER, encoding="utf-8").read()
        self.assertIn("from acvd.cli.run import main", source)
        self.assertFalse(re.search(r"^from \.", source, re.M),
                         "a relative import here is what broke the frozen build")

    def test_the_command_line_modes_work_through_it(self):
        self.assertEqual(run(["--list"]).returncode, 0)
        for species in ("dog", "cat", "horse"):
            done = run(["--species", species, "--list"])
            self.assertEqual(done.returncode, 0, done.stderr)

    def test_the_module_entry_point_still_works_too(self):
        done = subprocess.run([sys.executable, "-m", "acvd", "--version"], cwd=ROOT,
                              capture_output=True, text=True, timeout=120)
        self.assertEqual(done.returncode, 0, done.stderr)
        self.assertRegex(done.stdout.strip(), r"^acvd \d+\.\d+\.\d+$")


class TheSpecPointsAtTheLauncher(unittest.TestCase):
    def test_the_spec_names_the_launcher_and_not_a_package_module(self):
        spec = open(SPEC, encoding="utf-8").read()
        analysis = spec.split("Analysis(", 1)[1].split(")", 1)[0]
        self.assertIn("acvd_launch.py", analysis)
        self.assertNotIn('"acvd/__main__.py"', analysis)
        self.assertNotIn("'acvd/__main__.py'", analysis)

    def test_a_package_module_run_as_a_script_still_fails_as_it_must(self):
        # Not a quirk to fix: it is why the launcher has to exist. If this ever starts
        # passing, the comment in acvd_launch.py needs revisiting.
        done = run(["--version"], script=os.path.join(ROOT, "acvd", "__main__.py"))
        self.assertNotEqual(done.returncode, 0)
        self.assertIn("relative import", done.stderr)

    def test_the_gui_modules_stay_declared_as_hidden_imports(self):
        # They are imported inside launch_gui(), so the analysis cannot see them and a
        # built binary would open the window only to fail on the import.
        spec = open(SPEC, encoding="utf-8").read()
        for module in ("acvd.gui.app", "acvd.gui.aneuploidy"):
            self.assertIn(module, spec)


if __name__ == "__main__":
    unittest.main()
