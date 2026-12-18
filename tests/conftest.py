import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))  # makes `import validation` work from anywhere

from validation.utils import load_nussinov  # noqa: E402


@pytest.fixture(scope="session")
def nussinov():
    """The notebook's nussinov(), loaded fresh from Nussinov.ipynb."""
    return load_nussinov()
