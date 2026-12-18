"""View the dataset in the browser with structures next to their LUM and CPL spectra.

The command starts a local server and opens the page. Every view of a molecule is drawn by xyzrender.

    browse_dataset                     # in the repository folder
    browse_dataset path/to/data
    browse_dataset --export site/      # static copy for a web server, molecules in 5 degree steps
"""

from __future__ import annotations

import argparse
import copy
import gzip
import json
import logging
import math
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
from spectralib.io import read_charge_uhf, read_spectrum, read_xyz
from spectralib.metrics import cosine
from spectralib.spectrum import Spectrum
from spectralib.utils import canonicalize_solvent

PAGE = Path(__file__).with_name("browse.html")


def _formula(elements: np.ndarray) -> str:
    """Molecular formula in Hill order (C, H, then alphabetical)."""
    counts = Counter(str(e).capitalize() for e in elements)
    order = sorted(counts, key=lambda e: ("CH".find(e) if "C" in counts and e in ("C", "H") else 2, e))
    return "".join(e + (str(counts[e]) if counts[e] > 1 else "") for e in order)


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
                structures.append({"stem": file.stem, "formula": _formula(elements), "atoms": len(elements)})

            if spectra:
                # CPL first: its header names the enantiomer that was measured
                spectra.sort(key=lambda s: s["kind"])
                self.systems.append(
                    {
                        "id": int(folder.name),
                        "name": spectra[0]["mol"],
                        "charge": charge,
                        "structures": structures,
                        "spectra": spectra,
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
        return {"version": __version__, "systems": self.systems, "errors": self.errors, "similarity": self.similarity}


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
            self.send_response(200)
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
