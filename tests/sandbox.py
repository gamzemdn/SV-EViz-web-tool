"""Disposable filesystem for backend tests, configured before application imports."""

import os
import tempfile
from pathlib import Path


_STORAGE = tempfile.TemporaryDirectory(prefix="sveviz_backend_")
TEST_DATA_ROOT = Path(_STORAGE.name) / "uploaded_files"
os.environ["SV_EVIZ_DATA_DIR"] = str(TEST_DATA_ROOT)
