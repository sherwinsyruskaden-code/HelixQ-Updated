"""GPU visibility check. Runs only locally with the optional `ml` requirements installed.

It performs one tiny tensor operation to prove the CUDA runtime works. It loads no model,
no dataset and no pretrained weights.
"""

import pytest

pytestmark = pytest.mark.gpu


def test_cuda_tensor_roundtrip() -> None:
    torch = pytest.importorskip("torch")
    if not torch.cuda.is_available():
        pytest.skip("CUDA not available in this environment")
    x = torch.arange(4, dtype=torch.float32, device="cuda")
    assert (x * 2).sum().item() == 12.0


# No torch-geometric check here: PyG is deliberately not part of the ml layer in Phase 0
# (see requirements/ml.in for the torch 2.16 / PyG 2.8.1 incompatibility). Phase 7 adds it
# together with its own GPU check.
