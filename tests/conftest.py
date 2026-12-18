"""Shared fixtures for the test suite."""

from pathlib import Path

import pytest

# On Linux, RDKit (used by xyzrender) crashes with a segmentation fault if Open Babel is loaded first.
# The test modules load both, so load RDKit here, before them.
try:
    from rdkit import Chem  # noqa: F401
except ImportError:  # xyzrender is not installed
    pass

DATA = Path(__file__).resolve().parents[1] / "data"


@pytest.fixture(scope="session")
def data_dir() -> Path:
    """Root of the benchmark dataset shipped in the repository."""
    return DATA


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    """Mark every test that is not a dataset test as a library test.

    Dataset tests (format and consistency of data/) carry the ``dataset`` marker explicitly;
    everything else tests the code of spectralib. Select with ``-m dataset`` or ``-m library``.
    """
    for item in items:
        if item.get_closest_marker("dataset") is None:
            item.add_marker(pytest.mark.library)
