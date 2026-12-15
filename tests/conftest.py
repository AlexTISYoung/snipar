"""Shared assertions for file-format integration tests."""

import sys
from pathlib import Path

import h5py
import pytest


# Make the source-only simulations available when CI tests an installed wheel.
# Adding the repository root here would hide the package under test.
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/wfadmix"))


@pytest.fixture
def hdf5_dataset_paths():
    def paths(file):
        datasets = []
        file.visititems(lambda key, obj: datasets.append(key) if isinstance(obj, h5py.Dataset) else None)
        return datasets
    return paths
