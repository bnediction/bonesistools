#!/usr/bin/env python

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pytest
from PIL import Image

import bonesistools as bt


def test_set_default_params_and_axis_update_matplotlib_state():
    bt.omics.pl.set_default_params()

    assert mpl.rcParams["text.usetex"] is True
    assert mpl.rcParams["axes.spines.top"] is False
    assert mpl.rcParams["legend.fontsize"] == 12
    assert mpl.rcParams["legend.markerscale"] == 3

    bt.omics.pl.set_default_params(tex=False)

    assert mpl.rcParams["text.usetex"] is False
    assert mpl.rcParams["axes.spines.top"] is False
    assert mpl.rcParams["legend.fontsize"] == 12
    assert mpl.rcParams["legend.markerscale"] == 3

    fig, ax = plt.subplots()
    ax.set_title("temporary")

    result = bt.omics.pl.set_default_axis(ax)

    assert result is None
    assert ax.get_title() == ""
    assert ax.xaxis.get_major_formatter().format_data(1.5) == "1.5"
    assert ax.yaxis.get_major_formatter().format_data(1.5) == "1.5"
    plt.close(fig)


@pytest.mark.parametrize(
    ("extension", "image_format"), [("png", "PNG"), ("jpg", "JPEG")]
)
def test_embedding_bitmap_export_reopens_with_pillow(
    mini_adata, tmp_path, extension, image_format
):
    outfile = tmp_path / f"embedding.{extension}"
    with mpl.rc_context({"text.usetex": False}):
        result = bt.omics.pl.embedding(
            mini_adata,
            obs="cluster",
            representation="X_pca",
            outfile=outfile,
        )

    assert result is None
    with Image.open(outfile) as image:
        image.load()
        assert image.format == image_format
        assert image.width > 0 and image.height > 0
        assert np.ptp(np.asarray(image.convert("RGB"))) > 0
