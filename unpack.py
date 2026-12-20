#!/usr/bin/env python3
"""Restore the fixed certificates and reference data from the original ZIP.

Research direction: Steve Altes and Remy Altes.
Research and implementation: Perplexity Computer.
"""
from collections import Counter
from hashlib import sha256
from io import BytesIO
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
PACKAGE = BASE / "Equal-Cap-Sphere-Coverings-Review.zip"
DIGEST = "dd8cfe719f11735f449c029d5bd1b07f4a6bf41e4ea37fc93539c5ffdf784949"
PREFIX = "sky-coverings/"
SIZES = {"cases": 59, "rotations": 149, "previous": 169}
EDITED = {"README.md", "manuscript.md", "referee-report.md"}


def require(ok, error):
    if not ok:
        raise SystemExit(error)


def prepare():
    buf = PACKAGE.read_bytes()
    require(sha256(buf).hexdigest() == DIGEST, "Unexpected proof package SHA-256.")
    counts = Counter()
    pending = []
    with ZipFile(BytesIO(buf)) as archive:
        files = [m.filename for m in archive.infolist() if not m.is_dir()]
        require(len(files) == len(set(files)) == 402, "Unexpected archive inventory.")
        for name in files:
            require(name.startswith(PREFIX), "Wrong archive prefix.")
            key = PurePosixPath(name[len(PREFIX):])
            require(not key.is_absolute() and ".." not in key.parts, "Invalid member path.")
            path = BASE.joinpath(*key.parts)
            require(path.resolve() == path and path.is_relative_to(BASE),
                    f"Refusing a redirected path: {key}")
            raw = archive.read(name)
            if len(key.parts) == 1:
                # The web editions have GitHub math delimiters and navigation.
                if key.name not in EDITED:
                    require(path.is_file() and path.read_bytes() == raw,
                            f"Repository copy missing or changed: {key}")
                continue
            require(key.parts[0] in SIZES, f"Unrecognized directory: {key}")
            counts[key.parts[0]] += 1
            if path.exists():
                require(path.is_file() and path.read_bytes() == raw,
                        f"Local data differs; will not replace it: {key}")
            else:
                pending.append((path, raw))
    require(counts == SIZES, "Data counts do not match the release.")
    # Finish all comparisons before writing. 'xb' never replaces an existing file.
    for path, raw in pending:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(raw)
    print(f"PASS original ZIP, 402 members. Data: {sum(counts.values())} files, "
          f"{len(pending)} newly extracted.")


if __name__ == "__main__":
    prepare()
