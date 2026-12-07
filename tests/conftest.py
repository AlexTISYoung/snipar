"""Shared assertions for file-format integration tests."""

import h5py
import pytest


@pytest.fixture
def hdf5_dataset_paths():
    def paths(file):
        datasets = []
        file.visititems(lambda key, obj: datasets.append(key) if isinstance(obj, h5py.Dataset) else None)
        return datasets
    return paths
