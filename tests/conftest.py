import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(ROOT), str(ROOT / "pipeline")]


@pytest.fixture(scope="session")
def data():
    return ROOT / "data"


@pytest.fixture(scope="session")
def neurons(data):
    return pd.read_csv(data / "cx_neurons.csv")


@pytest.fixture(scope="session")
def edges(data):
    return pd.read_csv(data / "cx_edges.csv.gz")


@pytest.fixture(scope="session")
def model():
    from simulate import Model
    return Model()
