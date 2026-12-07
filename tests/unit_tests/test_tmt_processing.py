import warnings
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import simsi_transfer.tmt_processing as tmt_processing


def _fake_spectra():
    mz = np.array([126.127726, 127.124761, 500.0])
    intensity = np.array([1000.0, 2000.0, 5.0])
    return [
        {"ms level": 1, "id": "scan=1"},
        {"ms level": 2, "id": "scan=36440", "m/z array": mz, "intensity array": intensity},
        {"ms level": 2, "id": "scan=36441", "m/z array": mz, "intensity array": intensity},
    ]


def test_extract_and_correct_reporters_no_warnings(tmp_path, monkeypatch):
    @contextmanager
    def fake_read(_):
        yield _fake_spectra()

    monkeypatch.setattr(tmt_processing.mzml, "read", fake_read)

    with warnings.catch_warnings():
        warnings.simplefilter("error")  # issue #32: FutureWarning per scan
        tmt_processing.extract_and_correct_reporters(
            Path("sample.mzML"), str(tmp_path), Path("missing_correction_file"), 2, 6
        )

    df = pd.read_csv(tmp_path / "ext_sample.mzML.txt", sep="\t")
    assert df["scanID"].tolist() == [36440, 36441]
    assert df["raw_TMT1"].tolist() == [1000.0, 1000.0]
    assert df["corr_TMT2"].tolist() == [2000.0, 2000.0]
    assert (df["raw_file"] == "sample.mzML").all()


def test_extract_and_correct_reporters_raises_without_ms3(tmp_path, monkeypatch):
    @contextmanager
    def fake_read(_):
        yield _fake_spectra()  # MS1 + MS2 only

    monkeypatch.setattr(tmt_processing.mzml, "read", fake_read)

    with pytest.raises(ValueError, match="No MS3 spectra"):  # issue #28
        tmt_processing.extract_and_correct_reporters(
            Path("sample.mzML"), str(tmp_path), Path("missing_correction_file"), 3, 6
        )
    assert not (tmp_path / "ext_sample.mzML.txt").exists()
