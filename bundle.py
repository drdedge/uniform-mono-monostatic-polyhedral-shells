"""Build the v1.0.0 verification ZIP and optional three-file LaTeX archive."""

import argparse
import gzip
import io
import tarfile
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

ROOT = Path(__file__).resolve().parent
MANIFEST = "SHA256SUMS.txt"
TEX = ("manuscript.tex", "refinements.tex", "views.tex")
# Enumerate each input explicitly. Build outputs, local notes and symlinks
# must never extend the archive implicitly.
FILES = {
    "": """.gitattributes .zenodo.json LICENSE NOTICE README.md REPLAY.txt
        START.txt THIRD_PARTY_LICENSES.md TOLERANCE.md bundle.py replay.sh zenodo.json""",
    "paper": "manuscript.pdf " + " ".join(TEX),
    "proof": """.gitattributes CC-BY-4.0.txt HISTORY.md LICENSE-seed LICENSE-seeds
        README.md REPLAY.txt control.xyz draw.py tests.py verify.py""",
    "data": """geometry260.xyz geometry269.xyz geometry331.xyz granaria112.tri
        granaria112.txt mono331.xyz oceanswave188.tri oceanswave188.txt poly375.tri
        poly375.xyz poly376.tri poly376.xyz robust269.xyz robust331.xyz seed269.xyz
        shell.xz small259.xyz small260.xyz small264.xyz""",
    "scripts": """DISCOVERY.md bounds.py continuation.py discover.py fit_geometry.py
        independent.py merge.py polygon.py polygon_tests.py polygons.py replay.py sq.py""",
    "transfer": """OFFSETS.md README.md REPLAY.txt TRUNCATIONS.md homotopy.py joint.txt
        mixture.py models.py offsets.py polar.py second.py supports.txt""",
}


def inputs():
    data = {}
    for directory, names in FILES.items():
        for name in names.split():
            path = ROOT / directory / name
            if path.resolve(strict=True) != path or not path.is_file():
                raise ValueError(path)
            data[path.relative_to(ROOT).as_posix()] = path.read_bytes()
    if data["zenodo.json"] != data[".zenodo.json"]:
        raise ValueError("inconsistent release metadata")
    return data


def manifest(data):
    return "".join(
        f"{sha256(data[name]).hexdigest()}  {name}\n" for name in sorted(data)
    ).encode("ascii")


def export(destination, arxiv):
    data = inputs()
    checksums = manifest(data)
    if (ROOT / MANIFEST).read_bytes() != checksums:
        raise ValueError("checksum mismatch")
    data[MANIFEST] = checksums
    with ZipFile(destination, "x") as archive:
        for name in sorted(data):
            info = ZipInfo(name, (2026, 12, 12, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data[name], compress_type=ZIP_DEFLATED)
    if arxiv:
        with (
            Path(arxiv).open("xb") as raw,
            gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as stream,
            tarfile.open(fileobj=stream, mode="w") as archive,
        ):
            for name in TEX:
                info = tarfile.TarInfo(name)
                content = data["paper/" + name]
                info.size = len(content)
                archive.addfile(info, io.BytesIO(content))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination")
    parser.add_argument("--arxiv")
    args = parser.parse_args()
    export(args.destination, args.arxiv)
