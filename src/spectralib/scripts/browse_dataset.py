"""View the dataset in the browser with structures next to their LUM and CPL spectra.

The command starts a local server and opens the page. Every view of a molecule is drawn by xyzrender.

    browse_dataset                     # in the repository folder
    browse_dataset path/to/data
    browse_dataset --export site/      # static copy for a web server, molecules in 5 degree steps

In the local page, users can also upload a spectrum of their own, calculated or experimental, and compare it with
a spectrum of the dataset (POST /compare).
"""

from __future__ import annotations

import argparse
import copy
import gzip
import json
import logging
import math
import re
import shutil
import sys
import webbrowser
from collections import Counter
from functools import cache
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, unquote, urlsplit

import numpy as np

from spectralib import __version__
from spectralib.dataset import TRUNCATED
from spectralib.io import _read_data, read_charge_uhf, read_spectrum, read_xyz
from spectralib.metrics import benchmark, cosine
from spectralib.spectrum import Spectrum
from spectralib.utils import canonicalize_solvent

PAGE = Path(__file__).with_name("browse.html")

# shortcut: a fixed limit for an uploaded spectrum (a few thousand lines need about 100 kB); raise it if needed
MAX_UPLOAD = 2_000_000  # bytes

# Further references per system, e.g. corrections, as BibTeX keys of docs/source/spectralib.bib.
# The overview table of the documentation (docs/source/_ext/autotables.py) uses them as well.
EXTRA_REFERENCES: dict[str, list[str]] = {
    "5": ["islaCorrectionBis4aza6helicene2019"],
    "6": ["islaCorrectionBis4aza6helicene2019"],
    "7": ["islaCorrectionBis4aza6helicene2019"],
    "8": ["fujikiCorrectionFujikiQuestions2018"],
    "9": ["fujikiCorrectionFujikiQuestions2018"],
    "46": ["bossonCorrigendumPhysicochemicalElectronic2019"],
}

# What to cite besides the articles, as BibTeX keys of docs/source/lit.bib.
REFERENCES: dict[str, list[str]] = {
    "dataset": ["paulsSpectralib2026"],
    "structure": [
        "bannwarthGFN2xTB2019",
        "bannwarthExtendedTightbindingQuantum2021",
        "katbashevXtb2025",
        "grimmelabXtb",
    ],
    "tools": ["molbar2024", "hellerInChIIUPACInternational2015", "oboyleOpenBabelOpen2011", "goodfellowXyzgraph2026"],
}


def _formula(elements: np.ndarray) -> str:
    """Molecular formula in Hill order (C, H, then alphabetical)."""
    counts = Counter(str(e).capitalize() for e in elements)
    order = sorted(counts, key=lambda e: ("CH".find(e) if "C" in counts and e in ("C", "H") else 2, e))
    return "".join(e + (str(counts[e]) if counts[e] > 1 else "") for e in order)


def _read_bibtex(root: Path) -> dict[str, str]:
    """BibTeX entries by key, from the documentation next to the data folder; empty without it."""
    files = [root.resolve().parent / "docs" / "source" / name for name in ("spectralib.bib", "lit.bib")]
    if not all(f.is_file() for f in files):
        return {}
    text = "\n".join(f.read_text(encoding="utf-8") for f in files)
    return {m[1]: m[0] for m in re.finditer(r"^@\w+\{([^,]+),.*?^\}", text, re.MULTILINE | re.DOTALL)}


def _points(spec: Spectrum) -> list[list[float]]:
    return [[float(f"{v:.6g}") for v in axis] for axis in (spec.x, spec.y)]


class Dataset:
    """Everything the page shows, read once at start. Requests only look up files listed here."""

    def __init__(self, root: Path) -> None:
        self.systems: list[dict[str, Any]] = []
        self.errors: list[str] = []
        self.csv: dict[str, Path] = {}
        self.xyz: dict[str, Path] = {}
        self.ev: dict[str, Spectrum] = {}
        self.similarity: dict[str, float | None] = {}
        self.bibtex = _read_bibtex(root)
        doi_to_key = {
            m[1].lower(): key
            for key, entry in self.bibtex.items()
            if (m := re.search(r"^\s*doi\s*=\s*[{\"]([^}\"]+)", entry, re.IGNORECASE | re.MULTILINE))
        }

        folders = [p for p in (root / "spectra").iterdir() if p.is_dir() and p.name.isdigit()]
        for folder in sorted(folders, key=lambda p: int(p.name)):
            spectra = []
            for file in sorted(folder.glob("*.csv")):
                try:
                    spectra.append(self._spectrum(file))
                except (ValueError, OSError) as exc:
                    self.errors.append(f"{file.name}: {exc}")

            structures = []
            charge = 0
            for file in sorted((root / "structures" / folder.name).glob("*.xyz")):
                try:
                    charge, _ = read_charge_uhf(file.parent)
                    elements, _ = read_xyz(str(file))
                except (ValueError, OSError) as exc:
                    self.errors.append(f"{file.name}: {exc}")
                    continue
                self.xyz[file.stem] = file
                # only the newline is removed: a MolBar ends with a space
                fingerprints = {
                    kind: file.with_suffix(f".{kind}").read_text().removesuffix("\n")
                    for kind in ("inchi", "molbar")
                    if file.with_suffix(f".{kind}").is_file()
                }
                structures.append(
                    {"stem": file.stem, "formula": _formula(elements), "atoms": len(elements), **fingerprints}
                )

            if spectra:
                # CPL first: its header names the enantiomer that was measured
                spectra.sort(key=lambda s: s["kind"])
                dois = dict.fromkeys(s["doi"].lower() for s in spectra)
                if self.bibtex:
                    self.errors += [f"{folder.name}: no BibTeX entry for {d}" for d in dois if d not in doi_to_key]
                self.systems.append(
                    {
                        "id": int(folder.name),
                        "name": spectra[0]["mol"],
                        "charge": charge,
                        "truncated": folder.name in TRUNCATED,
                        "structures": structures,
                        "spectra": spectra,
                        "articles": [doi_to_key[d] for d in dois if d in doi_to_key]
                        + EXTRA_REFERENCES.get(folder.name, []),
                    }
                )

        # signed cosine of every pair of the same type, "<file>|<file>" in the order of the list
        for kind in ("CPL", "LUM"):
            files = [s["file"] for system in self.systems for s in system["spectra"] if s["kind"] == kind]
            for i, ref in enumerate(files):
                for other in files[i + 1 :]:
                    value = cosine(self.ev[ref], self.ev[other], window="union")  # symmetric for this window
                    self.similarity[f"{ref}|{other}"] = None if math.isnan(value) else round(value, 4)

    def _spectrum(self, file: Path) -> dict[str, Any]:
        spec = read_spectrum(file)
        m = spec.metadata
        # g_lum is a ratio, not a density per wavelength interval: no Jacobian
        ev = spec.convert_x("ev", jacobian=m["quant"].lower() != "glum")
        record = {
            "file": file.name,
            "kind": "CPL" if "_CPL" in file.stem else "LUM",
            "mol": m["molname"],
            "doi": m["DOI"],
            "T": float(m["T"]) or None,
            "c": float(m["c"]) or None,
            "irrad": float(m["irrad"]) or None,
            "solvent": canonicalize_solvent(m["solv"]),
            "quant": m["quant"].lower(),
            "unit": m["unit"],
            "nm": _points(spec),
            "ev": _points(ev),
        }
        self.csv[file.name] = file
        self.ev[file.name] = ev
        return record

    def page_data(self) -> dict[str, Any]:
        return {
            "version": __version__,
            "systems": self.systems,
            "errors": self.errors,
            "similarity": self.similarity,
            "bibtex": self.bibtex,
            "references": REFERENCES,
            "max_upload": MAX_UPLOAD,
        }


@cache
def _structure(xyz: Path, hydrogens: bool) -> tuple[Any, np.ndarray, Any]:
    """(molecule, centred coordinates, render settings) with one fixed scale for all orientations."""
    import xyzrender

    charge, _ = read_charge_uhf(xyz.parent)
    mol = xyzrender.load(xyz, charge=charge)
    mol.orient()  # widest extent in the page plane; a proper rotation, so the enantiomer is kept
    coords = np.array([mol.graph.nodes[i]["position"] for i in mol.graph.nodes()])
    config = xyzrender.build_config("default", hy=hydrogens or None, transparent=True)
    config.fixed_span = 2 * (float(np.linalg.norm(coords, axis=1).max()) + 1.0)  # 1 Angstrom for the atom radius
    config.fixed_center = (0.0, 0.0)
    return mol, coords, config


def render_structure(xyz: Path, rotation: np.ndarray, hydrogens: bool = False) -> str:
    """SVG of a structure, seen along -z after ``rotation`` (3x3) of its start orientation.

    Raises:
        ValueError: If ``rotation`` is not a proper rotation. A reflection would show the wrong enantiomer.
    """
    import xyzrender

    if not np.allclose(rotation @ rotation.T, np.eye(3), atol=1e-3) or np.linalg.det(rotation) < 0:
        raise ValueError("not a rotation matrix")
    mol, coords, config = _structure(xyz, hydrogens)
    view = mol.copy()
    for node, position in zip(view.graph.nodes(), coords @ rotation.T):
        view.graph.nodes[node]["position"] = tuple(position.tolist())
    return str(xyzrender.render(view, config=copy.copy(config), orient=False))


def compare(dataset: Dataset, ref: str, text: str) -> dict[str, Any]:
    """Compare an uploaded spectrum (calculated or experimental) with the spectrum ``ref`` of the dataset.

    Args:
        dataset: The dataset of the page.
        ref: File name of the dataset spectrum, e.g. ``12_CPL.csv``. A CPL spectrum is compared signed.
        text: CSV with wavelength in nm and intensity. The header line is optional.

    Returns:
        ``metrics`` (the result of ``benchmark``, nan as None) and the uploaded spectrum as ``nm`` and ``ev`` points.

    Raises:
        KeyError: If ``ref`` is not a spectrum of the dataset.
        ValueError: If the CSV fails the data checks of ``read_spectrum``.
    """
    exp = dataset.ev[ref]
    lines = text.splitlines()
    try:
        float(lines[0].split(",")[0])
        header = 0
    except (IndexError, ValueError):
        header = 1
    spec = Spectrum(*_read_data(lines, skiprows=header, name="the uploaded spectrum"))
    # converted to the energy axis like the dataset spectrum: with the Jacobian, except g_lum
    ev = spec.convert_x("ev", jacobian=exp.metadata["quant"].lower() != "glum")
    metrics = benchmark(exp, ev, signed="_CPL" in ref)
    return {
        "metrics": {k: None if isinstance(v, float) and math.isnan(v) else v for k, v in metrics.items()},
        "nm": _points(spec),
        "ev": _points(ev),
    }


def make_server(dataset: Dataset, port: int) -> ThreadingHTTPServer:
    """Server for the page on localhost only."""
    page_data = json.dumps(dataset.page_data()).encode()

    def respond(path: str, query: dict[str, str]) -> tuple[str, bytes]:
        """(content type, body). KeyError: unknown address, ValueError: invalid query."""
        folder, _, name = path.lstrip("/").rpartition("/")
        if path == "/":
            return "text/html; charset=utf-8", PAGE.read_bytes()
        if path == "/favicon.png":
            return "image/png", PAGE.with_name("favicon.png").read_bytes()
        if path == "/dataset.json":
            return "application/json", page_data
        if folder == "structure":
            rotation = np.array([float(v) for v in query.get("r", "1,0,0,0,1,0,0,0,1").split(",")]).reshape(3, 3)
            svg = render_structure(dataset.xyz[name.removesuffix(".svg")], rotation, query.get("h") == "1")
            return "image/svg+xml", svg.encode()
        if folder == "spectrum":
            return "text/plain; charset=utf-8", dataset.csv[name].read_bytes()
        raise KeyError(path)

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self) -> None:
            url = urlsplit(self.path)
            try:
                content_type, body = respond(unquote(url.path), {k: v[0] for k, v in parse_qs(url.query).items()})
            except KeyError:
                self.send_error(404)
                return
            except ValueError:
                self.send_error(400)
                return
            self._send(200, content_type, body)

        def do_POST(self) -> None:
            """Compare an uploaded spectrum; nothing is written to disk."""
            url = urlsplit(self.path)
            if url.path != "/compare":
                self.send_error(404)
                return
            try:
                length = int(self.headers["Content-Length"])
            except (TypeError, ValueError):
                self.send_error(411)
                return
            if not 0 <= length <= MAX_UPLOAD:
                self._error(413, f"The file is larger than {MAX_UPLOAD // 1_000_000} MB.")
                return
            text = self.rfile.read(length)
            try:
                result = compare(dataset, parse_qs(url.query).get("ref", [""])[0], text.decode("utf-8"))
            except KeyError:
                self._error(404, "Unknown dataset spectrum.")
                return
            except ValueError as exc:  # includes UnicodeDecodeError
                self._error(400, str(exc))
                return
            self._send(200, "application/json", json.dumps(result).encode())

        def _error(self, status: int, message: str) -> None:
            self._send(status, "application/json", json.dumps({"error": message}).encode())

        def _send(self, status: int, content_type: str, body: bytes) -> None:
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.end_headers()
            self.wfile.write(body)

        def log_message(self, format: str, *args: Any) -> None:
            """No line per request: a rotation sends many."""

    return ThreadingHTTPServer(("127.0.0.1", port), Handler)


def export(dataset: Dataset, out: Path, frames: int = 72) -> None:
    """Write the page as static files: each structure as ``frames`` views about the vertical axis.

    The views of one structure are one gzip file (JSON list of SVGs); the page unpacks it.
    """
    out.mkdir(parents=True, exist_ok=True)
    for name in ("browse.html", "favicon.png"):
        shutil.copyfile(PAGE.with_name(name), out / ("index.html" if name == "browse.html" else name))
    (out / "dataset.json").write_text(json.dumps({**dataset.page_data(), "frames": frames}))
    (out / "spectrum").mkdir(exist_ok=True)
    for name, file in dataset.csv.items():
        shutil.copyfile(file, out / "spectrum" / name)
    (out / "structure").mkdir(exist_ok=True)
    for stem, xyz in dataset.xyz.items():
        views = []
        for k in range(frames):
            a = 2 * math.pi * k / frames
            views.append(
                render_structure(
                    xyz, np.array([[math.cos(a), 0, math.sin(a)], [0, 1, 0], [-math.sin(a), 0, math.cos(a)]])
                )
            )
        (out / "structure" / f"{stem}.svg").write_text(views[0])  # for the list
        (out / "structure" / f"{stem}.json.gz").write_bytes(gzip.compress(json.dumps(views).encode(), mtime=0))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data", nargs="?", type=Path, default=Path("data"), help="dataset folder (default: data)")
    parser.add_argument("-p", "--port", type=int, default=8050, help="port on localhost (default: 8050, 0: any free)")
    parser.add_argument("--no-browser", action="store_true", help="do not open the web browser")
    parser.add_argument("--export", type=Path, metavar="DIR", help="write a static copy of the page to DIR and stop")
    args = parser.parse_args(argv)

    if not (args.data / "spectra").is_dir():
        parser.error(
            f"{args.data / 'spectra'} does not exist; run the command in the repository or pass the data folder"
        )
    try:
        import xyzrender  # noqa: F401
    except ImportError:
        parser.error('xyzrender is missing; install it with: pip install -e ".[browse]"')

    logging.getLogger("xyzgraph").setLevel(logging.ERROR)  # its notes on bond orders are of no use here
    dataset = Dataset(args.data)
    for error in dataset.errors:
        print(f"skipped {error}", file=sys.stderr)
    if args.export:
        export(dataset, args.export)
        print(f"{len(dataset.systems)} systems written to {args.export}")
        return 1 if dataset.errors else 0
    try:
        server = make_server(dataset, args.port)
    except OSError as exc:
        parser.error(f"port {args.port}: {exc.strerror}; choose another one with --port")

    url = f"http://127.0.0.1:{server.server_port}/"
    print(f"{len(dataset.systems)} systems at {url} (stop with Ctrl+C)", flush=True)
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
