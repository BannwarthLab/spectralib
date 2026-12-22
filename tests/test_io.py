# =============================================================================
# test_io.py
# =============================================================================
import pytest
from conftest import DATA

from spectralib.dataset import (
    count_solvents,
    filter_records,
    get_solvents_by_molecule,
    load_dataset_metadata,
    summarize_dataset,
)
from spectralib.io import REQUIRED_FIELDS, _validate_header, read_spectrum

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _make_header(raw: str, file_tag: str = "1_CPL.csv") -> dict:
    parts = [p.strip() for p in raw.strip().split(",")]
    hdict = dict(zip(REQUIRED_FIELDS, parts))
    hdict["file"] = file_tag
    return hdict


# solv is now required — use a real solvent in the valid baseline
VALID_RAW    = "10.3390/molecules23102606,FL1-C1,0,0,meoh,0,di,0"
INVALID_DOI  = "0,FL1-C1,293.15,5e-5,meoh,255,di,0"
INVALID_SOLV = "10.3390/molecules23102606,FL1-C1,293.15,5e-5,abc,255,di,0"


@pytest.fixture
def valid_header():
    return _make_header(VALID_RAW)


# ---------------------------------------------------------------------------
# DOI
# ---------------------------------------------------------------------------

def test_missing_doi_raises():
    with pytest.raises(ValueError, match="DOI"):
        _validate_header(_make_header(INVALID_DOI))

def test_zero_doi_raises(valid_header):
    valid_header["DOI"] = "0"
    with pytest.raises(ValueError, match="DOI"):
        _validate_header(valid_header)

def test_malformed_doi_raises(valid_header):
    valid_header["DOI"] = "not-a-doi"
    with pytest.raises(ValueError, match="DOI"):
        _validate_header(valid_header)

# ---------------------------------------------------------------------------
# Sentinel fields (T, c, irrad are optional; solv is required)
# ---------------------------------------------------------------------------

def test_optional_sentinels_allowed(valid_header):
    """T, c, and irrad may be '0'; solv must always be a known solvent."""
    _validate_header(valid_header)
    assert valid_header["T"]     == "0"
    assert valid_header["c"]     == "0"
    assert valid_header["irrad"] == "0"

def test_zero_solvent_raises(valid_header):
    """'0' is not a valid solvent — solvent is always required."""
    valid_header["solv"] = "0"
    with pytest.raises(ValueError, match="[Ss]olvent"):
        _validate_header(valid_header)

def test_unknown_solvent_raises():
    with pytest.raises(ValueError, match="[Ss]olvent"):
        _validate_header(_make_header(INVALID_SOLV))

def test_negative_temperature_raises(valid_header):
    valid_header["T"] = "-10.0"
    with pytest.raises(ValueError, match="[Tt]emperature"):
        _validate_header(valid_header)

def test_zero_temperature_raises(valid_header):
    valid_header["T"] = "0.0"
    with pytest.raises(ValueError, match="[Tt]emperature"):
        _validate_header(valid_header)

def test_negative_concentration_raises(valid_header):
    valid_header["c"] = "-1e-5"
    with pytest.raises(ValueError, match="[Cc]oncentration"):
        _validate_header(valid_header)

def test_irrad_below_100_raises(valid_header):
    valid_header["irrad"] = "50"
    with pytest.raises(ValueError, match="[Ii]rrad"):
        _validate_header(valid_header)

@pytest.mark.parametrize("field, match", [("T", "[Tt]emperature"), ("c", "[Cc]oncentration"), ("irrad", "[Ii]rrad")])
@pytest.mark.parametrize("value", ["nan", "inf"])
def test_non_finite_header_values_raise(valid_header, field, match, value):
    valid_header[field] = value
    with pytest.raises(ValueError, match=match):
        _validate_header(valid_header)

# ---------------------------------------------------------------------------
# File-type / quantity / unit consistency
# ---------------------------------------------------------------------------

def test_invalid_cpl_quantity_raises(valid_header):
    valid_header["file"] = "33a_CPL.csv"
    valid_header["quant"] = "not_a_quantity"
    with pytest.raises(ValueError, match="[Qq]uant"):
        _validate_header(valid_header)

def test_invalid_lum_unit_raises(valid_header):
    valid_header["file"] = "33a_LUM.csv"
    valid_header["quant"] = "i"
    valid_header["unit"] = "not_a_unit"
    with pytest.raises(ValueError, match="[Uu]nit"):
        _validate_header(valid_header)

@pytest.mark.parametrize("fname", [
    "33a_CPL.csv",
    "33ab_CPL.csv",
    "1_CPL_1.csv",
    "1_CPL_2.csv",
])
def test_cpl_filename_variants_route_correctly(valid_header, fname):
    valid_header["file"] = fname
    valid_header["quant"] = "not_valid"
    with pytest.raises(ValueError, match="CPL"):
        _validate_header(valid_header)

@pytest.mark.parametrize("fname", [
    "33a_LUM.csv",
    "33ab_LUM.csv",
    "1_LUM_1.csv",
])
def test_lum_filename_variants_route_correctly(valid_header, fname):
    valid_header["file"] = fname
    valid_header["unit"] = "not_valid"
    with pytest.raises(ValueError, match="LUM"):
        _validate_header(valid_header)

def test_filename_without_type_raises(valid_header):
    valid_header["file"] = "test.csv"
    with pytest.raises(ValueError, match="CPL or LUM"):
        _validate_header(valid_header)

# ---------------------------------------------------------------------------
# Data block
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("rows, match", [
    ("400,1\n401,nan\n", "finite"),
    ("400,1\ninf,2\n", "finite"),
    ("-1,1\n401,2\n", "positive"),
    ("0,1\n401,2\n", "positive"),
])
def test_invalid_data_raises(tmp_path, rows, match):
    f = tmp_path / "1_CPL.csv"
    f.write_text(VALID_RAW + "\n" + rows)
    with pytest.raises(ValueError, match=match):
        read_spectrum(f)

def test_not_increasing_reports_file_line(tmp_path):
    f = tmp_path / "1_CPL.csv"
    f.write_text(VALID_RAW + "\n400,1\n401,2\n401,3\n")  # line 4 repeats the wavelength of line 3
    with pytest.raises(ValueError, match=r"wrong line\(s\): \[4\]"):
        read_spectrum(f)

# ---------------------------------------------------------------------------
# Integration: parse all real spectra
# ---------------------------------------------------------------------------

@pytest.mark.dataset
def test_all_spectra_parse():
    base = DATA / "spectra"
    csv_files = list(base.rglob("*.csv"))
    assert csv_files, f"No .csv files found under {base}"
    for file in csv_files:
        read_spectrum(str(file))

# ---------------------------------------------------------------------------
# summarize_dataset
# ---------------------------------------------------------------------------

def test_summary_contains_molecule_name(tmp_path, capsys):
    content = "10.3390/molecules23102606,mol,293.15,1e-5,meoh,250,di,0\n0,1\n1,2\n"
    d = tmp_path / "spectra"
    d.mkdir()
    (d / "a_LUM.csv").write_text(content)
    summarize_dataset(str(d))
    assert "mol" in capsys.readouterr().out

def test_summary_reports_errors_not_raises(tmp_path, capsys):
    (tmp_path / "bad.csv").write_text("this,is,not,a,valid,header,at,all\n")
    summarize_dataset(str(tmp_path))
    out = capsys.readouterr().out
    assert "ERROR" in out
    assert "bad.csv" in out

def test_summary_sentinel_displayed_as_dash(tmp_path, capsys):
    content = "10.3390/molecules23102606,mol,0,0,meoh,0,di,0\n0,1\n1,2\n"
    d = tmp_path / "spectra"
    d.mkdir()
    (d / "a_LUM.csv").write_text(content)
    summarize_dataset(str(d))
    assert "-" in capsys.readouterr().out

def test_summary_empty_directory(tmp_path, capsys):
    summarize_dataset(str(tmp_path))
    assert "0 records" in capsys.readouterr().out

# ---------------------------------------------------------------------------
# load_dataset_metadata and queries
# ---------------------------------------------------------------------------

@pytest.fixture
def records(tmp_path):
    """System 1 in toluene (alias tol) and methanol, system 2 in toluene."""
    for name, solv in [("1_LUM.csv", "tol"), ("1_CPL.csv", "meoh"), ("2_LUM.csv", "toluene")]:
        quant = "di" if "CPL" in name else "i"
        (tmp_path / name).write_text(f"10.1021/JA0123A,(P)-2,0,0,{solv},0,{quant},0\n400,1\n401,2\n")
    return load_dataset_metadata(tmp_path)

def test_metadata_keeps_case_of_name_and_doi(records):
    assert {r["mol"] for r in records} == {"(P)-2"}
    assert {r["doi"] for r in records} == {"10.1021/JA0123A"}

def test_solvents_are_canonical(records):
    assert count_solvents(records) == {"toluene": 2, "methanol": 1}
    assert len(filter_records(records, solv="toluene")) == 2

def test_solvents_by_molecule_lists_all(records):
    assert get_solvents_by_molecule(records) == {1: ["methanol", "toluene"], 2: ["toluene"]}

# ---------------------------------------------------------------------------
# write_spectrum
# ---------------------------------------------------------------------------

def test_write_spectrum_roundtrip_without_file_key(tmp_path):
    """A Spectrum built in memory (no 'file' in metadata) can be written and read back."""
    import numpy as np

    from spectralib import Spectrum, write_spectrum

    meta = dict(zip(REQUIRED_FIELDS, VALID_RAW.split(",")))
    spec = Spectrum(np.array([400.0, 450.0, 500.0]), np.array([0.1, -0.2, 0.05]), metadata=meta)
    out = tmp_path / "1_CPL.csv"
    write_spectrum(spec, out)
    back = read_spectrum(out)
    np.testing.assert_allclose(back.x, spec.x)
    np.testing.assert_allclose(back.y, spec.y)
    assert back.metadata["DOI"] == meta["DOI"]
