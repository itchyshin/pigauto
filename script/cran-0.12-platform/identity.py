"""Verify a frozen Pigauto archive before dependency setup or checks."""

import hashlib
import json
import os
import re
import sys
import tarfile
from pathlib import Path


def verify(manifest, archive):
    expected = manifest["sha256"]
    if not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("Invalid manifest SHA-256")
    actual = hashlib.sha256(archive.read_bytes()).hexdigest()
    if actual != expected or archive.stat().st_size != manifest["size_bytes"]:
        raise ValueError("Archive SHA-256 or size mismatch")
    with tarfile.open(archive, "r:gz") as tar:
        description = tar.extractfile("pigauto/DESCRIPTION").read()
    for field, value in (("Package", "pigauto"), ("Version", manifest["version"])):
        if not re.search(rf"^{field}:[ \t]*{re.escape(value)}[ \t]*$",
                         description.decode(), re.MULTILINE):
            raise ValueError(f"Unexpected archive {field}")
    if not re.fullmatch(r"[0-9a-f]{40}", manifest["commit"]):
        raise ValueError("Invalid manifest source commit")
    checkout = os.getenv("GITHUB_SHA")
    if checkout and manifest["commit"] != checkout:
        raise ValueError("Manifest commit does not match the workflow checkout")
    return description


if __name__ == "__main__":
    manifest = json.loads(Path(sys.argv[1]).read_text())
    archive = Path(sys.argv[2])
    description = verify(manifest, archive)
    try:
        verify(dict(manifest, sha256="0" * 64), archive)
    except ValueError as error:
        if str(error) != "Archive SHA-256 or size mismatch":
            raise
    else:
        raise AssertionError("Wrong-checksum control passed")
    if len(sys.argv) == 4:
        deps = Path(sys.argv[3])
        deps.mkdir(parents=True, exist_ok=True)
        (deps / "DESCRIPTION").write_bytes(description)
    print("FROZEN_IDENTITY_PASS", manifest["sha256"])
