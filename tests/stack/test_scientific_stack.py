"""Environment smoke tests for the conda-installed scientific stack.

These verify that the toolchain is installed and functional. They are deliberately trivial and
contain no scientific claims, no datasets and no pretrained models.
"""

import shutil
import subprocess
from pathlib import Path

import pytest

pytestmark = pytest.mark.stack


def test_rdkit_parses_and_canonicalises_a_trivial_molecule() -> None:
    chem = pytest.importorskip("rdkit.Chem")
    mol = chem.MolFromSmiles("OCC")
    assert mol is not None
    assert chem.MolToSmiles(mol) == "CCO"
    assert chem.MolFromSmiles("not-a-smiles") is None  # failure mode: parse errors return None


def test_numeric_stack_imports_and_runs() -> None:
    np = pytest.importorskip("numpy")
    pytest.importorskip("pandas")
    pytest.importorskip("pyarrow")
    linear_model = pytest.importorskip("sklearn.linear_model")
    xgboost = pytest.importorskip("xgboost")

    x = np.arange(10, dtype=float).reshape(-1, 1)
    y = 2.0 * x.ravel() + 1.0  # exact line: tool-chain check, not a model result
    ridge = linear_model.Ridge(alpha=1e-9).fit(x, y)
    assert ridge.predict(np.array([[10.0]]))[0] == pytest.approx(21.0, abs=1e-4)
    assert xgboost.__version__


def test_mmseqs2_binary_runs() -> None:
    path = shutil.which("mmseqs")
    if path is None:
        pytest.skip("mmseqs not on PATH (activate the conda environment)")
    out = subprocess.run([path, "version"], capture_output=True, text=True, check=True, timeout=30)
    assert out.stdout.strip()


def test_mlflow_local_sqlite_backend_is_writable(tmp_path: Path) -> None:
    mlflow = pytest.importorskip("mlflow")
    store = f"sqlite:///{tmp_path / 'mlflow.db'}"
    client = mlflow.MlflowClient(tracking_uri=store)
    experiment_id = client.create_experiment("environment-check")
    run = client.create_run(experiment_id)
    client.log_param(run.info.run_id, "purpose", "environment-check")
    client.set_terminated(run.info.run_id)
    fetched = client.get_run(run.info.run_id)
    assert fetched.data.params == {"purpose": "environment-check"}
