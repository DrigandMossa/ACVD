"""Entry script for the frozen executable (PyInstaller).

`python -m acvd` goes through acvd/__main__.py, which may use a relative import because
Python has set the package up before running it.  PyInstaller does something different: it
runs its entry script as a top-level module with no parent package, so a relative import in
that script raises

    ImportError: attempted relative import with no known parent package

before anything else happens.  Pointing the spec at acvd/__main__.py did exactly that, and
the binary crashed on startup on every platform.  This script therefore uses an absolute
import and does nothing else.  Keep it that way: anything added here is code the frozen
build runs and `python -m acvd` does not, which is how the two paths drift apart.

To reproduce the original failure without building anything, run a package module as a
plain script, which is what PyInstaller effectively does:

    python acvd/__main__.py --version      # ImportError
    python acvd_launch.py --version        # works
"""

import sys

from acvd.cli.run import main

if __name__ == "__main__":
    sys.exit(main())
