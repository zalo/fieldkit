import os, sys
from pathlib import Path

# The checkout is tested, unless FIELDKIT_TEST_INSTALLED is set: then it is the installed package.
if not os.environ.get("FIELDKIT_TEST_INSTALLED"): sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
