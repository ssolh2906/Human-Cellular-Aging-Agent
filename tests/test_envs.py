#ST
"""Each environment imports the tools its stages use. Fails with that env's error, e.g. after a broken rebuild."""

import os

import pytest

pytestmark = pytest.mark.env


def test_main_env(run_in):
    out = run_in("main", """
        import anndata, scanpy, pydeseq2, palantir, igraph, leidenalg, skimage, pyarrow, requests, anthropic, dotenv
        print("scanpy", scanpy.__version__, "| anndata", anndata.__version__, "| pydeseq2", pydeseq2.__version__)
    """)
    print(out)


def test_scenic_env(run_in):
    out = run_in("scenic", """
        import numpy, pyscenic, ctxcore, dask
        from arboreto.algo import grnboost2
        assert numpy.__version__.startswith("1.23"), numpy.__version__  # pySCENIC breaks on numpy >= 1.24
        print("pyscenic", pyscenic.__version__, "| dask", dask.__version__)
    """)
    print(out)


def test_celloracle_env(run_in):
    out = run_in("celloracle", """
        import celloracle as co, velocyto
        assert co.__version__ == "0.18.0", co.__version__
        print("celloracle", co.__version__)
    """)
    print(out)


def test_scgpt_env(run_in):
    out = run_in("scgpt", """
        import scgpt, torch, anndata
        print("scgpt", scgpt.__version__, "| torch", torch.__version__, "| anndata", anndata.__version__)
    """)
    print(out)


PICK = """
    import sys, warnings
    sys.path.insert(0, "src/06_perturbation")
    from scgpt_model import pick_device
    warnings.simplefilter("ignore")
    device, note = pick_device()
    print(device.type, "|", note)
"""


def test_scgpt_device_defaults_to_cpu(run_in):
    assert run_in("scgpt", PICK, drop_env=("SCGPT_DEVICE",)).startswith("cpu")


@pytest.mark.parametrize("value", ["auto", "cuda", "gpu0"])
def test_scgpt_device_request_never_fails(run_in, value):
    """Asking for a GPU (or a typo) must give a usable device, not an error, whatever the machine."""
    out = run_in("scgpt", PICK, set_env={"SCGPT_DEVICE": value})
    assert out.split("|")[0].strip() in ("cpu", "cuda")
    if value == "gpu0":
        assert out.startswith("cpu")


@pytest.mark.skipif(os.environ.get("SCGPT_DEVICE") not in ("auto", "cuda"),
                    reason="GPU not requested (run with docker-compose.gpu.yml to check it)")
def test_gpu_used_when_requested(run_in):
    """Only with docker-compose.gpu.yml: the GPU was asked for, so it should be the one picked."""
    out = run_in("scgpt", PICK)
    assert out.startswith("cuda"), f"GPU requested but fell back: {out}"
