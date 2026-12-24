# =============================================================================
# test_browse_dataset.py  –  the browse_dataset command
# =============================================================================
import gzip
import json
import re
import threading
from urllib.error import HTTPError
from urllib.request import urlopen

import numpy as np
import pytest
from conftest import DATA

from spectralib.dataset import TRUNCATED
from spectralib.scripts.browse_dataset import PAGE, REFERENCES, Dataset, _formula, compare, make_server, render_structure


@pytest.fixture(scope="module")
def dataset():
    return Dataset(DATA)


@pytest.fixture(scope="module")
def get(dataset):
    """Request a path from a running server; returns the body."""
    server = make_server(dataset, port=0)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    yield lambda path: urlopen(f"http://127.0.0.1:{server.server_port}{path}").read().decode()
    server.shutdown()
    server.server_close()


def test_dataset_is_complete(dataset):
    assert not dataset.errors
    assert len(dataset.systems) == len([p for p in (DATA / "spectra").iterdir() if p.is_dir()])
    assert sum(len(s["spectra"]) for s in dataset.systems) == len(list(DATA.glob("spectra/*/*.csv")))
    by_id = {s["id"]: s for s in dataset.systems}
    assert [x["stem"] for x in by_id[41]["structures"]] == ["41a", "41b"]
    assert by_id[6]["charge"] == 2
    assert {str(i) for i, s in by_id.items() if s["truncated"]} == TRUNCATED
    for structure in (x for s in dataset.systems for x in s["structures"]):
        for kind in ("inchi", "molbar"):
            assert structure[kind] + "\n" == dataset.xyz[structure["stem"]].with_suffix(f".{kind}").read_text()


def test_citations(dataset):
    text = "".join((DATA.parent / "docs" / "source" / f).read_text() for f in ("lit.bib", "spectralib.bib"))
    assert len(dataset.bibtex) == len(re.findall(r"^@", text, re.MULTILINE))
    assert all(entry.count("{") == entry.count("}") for entry in dataset.bibtex.values())
    assert all(s["articles"] for s in dataset.systems)
    cited = [k for s in dataset.systems for k in s["articles"]] + [k for keys in REFERENCES.values() for k in keys]
    assert set(cited) <= set(dataset.bibtex)
    by_id = {s["id"]: s for s in dataset.systems}
    assert "islaCorrectionBis4aza6helicene2019" in by_id[6]["articles"]


def test_invalid_file_is_reported(tmp_path):
    (tmp_path / "spectra" / "1").mkdir(parents=True)
    (tmp_path / "spectra" / "1" / "1_LUM.csv").write_text("no header\n")
    dataset = Dataset(tmp_path)
    assert dataset.systems == []
    assert "1_LUM.csv" in dataset.errors[0]


def test_similarity(dataset):
    cpl = [s["file"] for system in dataset.systems for s in system["spectra"] if s["kind"] == "CPL"]
    lum = [s["file"] for system in dataset.systems for s in system["spectra"] if s["kind"] == "LUM"]
    assert len(dataset.similarity) == len(cpl) * (len(cpl) - 1) // 2 + len(lum) * (len(lum) - 1) // 2
    assert all(v is None or -1 <= v <= 1 for v in dataset.similarity.values())


def test_export(tmp_path):
    from spectralib.scripts.browse_dataset import export

    dataset = Dataset(DATA)
    dataset.xyz = {"12": dataset.xyz["12"]}  # one structure keeps the test fast
    export(dataset, tmp_path, frames=4)
    assert (tmp_path / "index.html").read_text() == PAGE.read_text()
    assert json.loads((tmp_path / "dataset.json").read_text())["frames"] == 4
    assert (tmp_path / "spectrum" / "12_CPL.csv").read_text() == (DATA / "spectra" / "12" / "12_CPL.csv").read_text()
    views = json.loads(gzip.decompress((tmp_path / "structure" / "12.json.gz").read_bytes()))
    assert len(views) == 4
    assert views[0] == (tmp_path / "structure" / "12.svg").read_text()
    assert views[0] != views[1]


def test_compare(dataset):
    """An uploaded spectrum, with or without its header line, compared with itself; a bad file is rejected."""
    text = dataset.csv["12_CPL.csv"].read_text()
    for body in (text, text.split("\n", 1)[1]):
        # the optimiser of benchmark stops about 1e-4 eV from the exact shift 0
        assert compare(dataset, "12_CPL.csv", body)["metrics"]["cosine"] == pytest.approx(1, abs=1e-3)
    with pytest.raises(ValueError, match="finite"):
        compare(dataset, "12_CPL.csv", "400,1\n401,nan\n")


def test_formula():
    assert _formula(np.array(["h", "c", "br", "h", "n"])) == "CH2BrN"
    assert _formula(np.array(["o", "h", "h"])) == "H2O"


def test_every_structure_is_drawn(dataset):
    for xyz in dataset.xyz.values():
        assert "<circle" in render_structure(xyz, np.eye(3)), xyz


def test_drawing_shows_the_right_enantiomer(tmp_path):
    """The drawing shows the enantiomer of the file, in every orientation.

    A reflection (e.g. a wrong flip of the SVG y axis) would turn (P) into (M) next to the CPL spectrum of (P).
    Axes: x to the right, y up, z towards the viewer.
    """
    from spectralib.scripts.browse_dataset import _structure

    # distinct elements, so that each atom can be found in the drawing by its colour
    xyz = tmp_path / "1.xyz"
    xyz.write_text("4\n\nN 0 0 1.5\nO 3 0 0\nF 0 2 0\nS -3 -2 -1.5\n")
    original = np.array([[0, 0, 1.5], [3, 0, 0], [0, 2, 0], [-3, -2, -1.5]])
    _, start, _ = _structure(xyz, False)

    def volume(c):  # its sign is the handedness of the four atoms
        return np.linalg.det(c[1:] - c[0])

    assert volume(start) == pytest.approx(volume(original))

    # turn by 90 degrees about y: z points to the right, and the drawing must follow
    turn = np.array([[0.0, 0, 1], [0, 1, 0], [-1, 0, 0]])
    for rotation in (np.eye(3), turn):
        circles = re.findall(r'<circle cx="([\d.]+)" cy="([\d.]+)"[^>]*url\(#\w*?g(\d)\)', render_structure(xyz, rotation))
        coords = start @ rotation.T
        assert [int(i) for *_, i in circles] == np.argsort(coords[:, 2]).tolist()  # drawn back to front
        drawn = np.array([[float(x), -float(y)] for x, y, _ in sorted(circles, key=lambda c: c[2])])
        drawn, expected = drawn - drawn.mean(0), coords[:, :2] - coords[:, :2].mean(0)
        scale = np.linalg.norm(drawn) / np.linalg.norm(expected)
        np.testing.assert_allclose(drawn / scale, expected, atol=0.02)


def test_favicon_is_the_one_of_the_docs():
    docs = DATA.parent / "docs" / "source" / "_static" / "favicon.png"
    assert PAGE.with_name("favicon.png").read_bytes() == docs.read_bytes()


def test_server(get):
    page = get("/")
    assert "<title>spectralib</title>" in page
    assert 'href="favicon.png"' in page
    assert len(json.loads(get("/dataset.json"))["systems"]) > 50
    assert get("/structure/12.svg?r=0,0,1,0,1,0,-1,0,0&h=1").startswith("<svg")
    assert get("/spectrum/12_CPL.csv").startswith("10.")


@pytest.mark.parametrize(
    ("path", "status"),
    [
        ("/structure/nope.svg", 404),
        ("/spectrum/../../pyproject.toml", 404),
        ("/spectrum/..%2F..%2F..%2Fpyproject.toml", 404),
        ("/structure/12.svg?r=1,2,3", 400),
        ("/structure/12.svg?r=nan,0,0,0,1,0,0,0,1", 400),
        ("/structure/12.svg?r=-1,0,0,0,1,0,0,0,1", 400),  # a reflection would show the other enantiomer
    ],
)
def test_server_rejects(get, path, status):
    with pytest.raises(HTTPError) as error:
        get(path)
    assert error.value.code == status
