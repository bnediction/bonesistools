#!/usr/bin/env python

import os

import numpy as np
import pytest
from llvmlite import binding
from typing_extensions import Literal

from .._fingerprints import record_numerical_fingerprints
from ._umap_diagnostics import load_expected, run_umap_diagnostics

_RAW_SPECTRAL_CHECKPOINT = "raw_spectral_layout"
_CURVE_PARAMETER_CHECKPOINT = "curve_parameters"
_FINAL_EMBEDDING_CHECKPOINT = "final_embedding"
_OPTIMIZER_CHECKPOINT_PREFIX = "epoch_"
_PORTABLE_CURVE_PARAMETER_RTOL = 1e-9


@pytest.fixture(scope="module")
def umap_diagnostics(request):

    diagnostics = run_umap_diagnostics()
    record_numerical_fingerprints(
        request.config,
        "umap-diagnostics",
        diagnostics,
    )
    return diagnostics


def test_golden_umap_numerical_checkpoints(
    umap_diagnostics,
    golden_mode: Literal["strict", "portable"],
):
    expected = load_expected()
    assert tuple(umap_diagnostics) == tuple(expected)

    context = (
        f"host_cpu={binding.get_host_cpu_name()}, "
        f"host_fma={bool(binding.get_host_cpu_features().get('fma'))}, "
        f"NUMBA_CPU_NAME={os.environ.get('NUMBA_CPU_NAME')!r}, "
        f"NUMBA_CPU_FEATURES={os.environ.get('NUMBA_CPU_FEATURES')!r}"
    )
    for checkpoint, expected_values in expected.items():
        if (
            golden_mode == "portable"
            and checkpoint == _CURVE_PARAMETER_CHECKPOINT
        ):
            np.testing.assert_allclose(
                umap_diagnostics[checkpoint],
                expected_values,
                rtol=_PORTABLE_CURVE_PARAMETER_RTOL,
                atol=0.0,
                err_msg=(
                    f"first divergent UMAP checkpoint: {checkpoint!r} ({context})"
                ),
            )
            continue

        if (
            golden_mode == "portable"
            and checkpoint == _RAW_SPECTRAL_CHECKPOINT
        ):
            np.testing.assert_allclose(
                umap_diagnostics[checkpoint],
                expected_values,
                rtol=1e-12,
                atol=1e-13,
                err_msg=(
                    f"first divergent UMAP checkpoint: {checkpoint!r} ({context})"
                ),
            )
            continue

        if golden_mode == "portable" and (
            checkpoint.startswith(_OPTIMIZER_CHECKPOINT_PREFIX)
            or checkpoint == _FINAL_EMBEDDING_CHECKPOINT
        ):
            observed_values = umap_diagnostics[checkpoint]
            assert observed_values.shape == expected_values.shape
            assert observed_values.dtype == expected_values.dtype
            assert np.all(np.isfinite(observed_values))
            continue

        np.testing.assert_array_equal(
            umap_diagnostics[checkpoint],
            expected_values,
            err_msg=f"first divergent UMAP checkpoint: {checkpoint!r} ({context})",
        )
