"""Validate immutable source digests for current and historical evidence."""
from functools import lru_cache
import hashlib
from pathlib import PurePosixPath
import re
import subprocess


def git(root, *args, **kwargs):
    return subprocess.check_output(["git", "-C", str(root), *args], **kwargs)


@lru_cache(maxsize=None)
def ensure_revision(root, revision):
    try:
        git(root, "cat-file", "-e", f"{revision}^{{commit}}", stderr=subprocess.DEVNULL)
    except subprocess.CalledProcessError:
        if git(root, "rev-parse", "--is-shallow-repository").strip() != b"true":
            raise
        # Hosted documentation uses a shallow checkout. Fetch only the pinned commit.
        git(root, "fetch", "--no-tags", "--depth=1", "origin", revision)
        git(root, "cat-file", "-e", f"{revision}^{{commit}}")


@lru_cache(maxsize=None)
def file_at_revision(root, revision, name):
    ensure_revision(root, revision)
    return git(root, "show", f"{revision}:{name}")


def check_sources(root, record, *, revision=None):
    """Check every digest against its recorded revision or the current source tree."""
    # Recovery records the earliest commit matching every original SHA-256.
    if revision is None:
        revision = record.get("source_revision")
    if "source_revision_recovered" in record:
        assert record["source_revision_recovered"] is True and revision is not None
    if revision is not None:
        assert re.fullmatch(r"[a-f0-9]{40}", revision), revision
    for name, digest in record["source_sha256_lf"].items():
        path = PurePosixPath(name)
        assert not path.is_absolute() and ":" not in name and "\\" not in name and ".." not in path.parts, name
        raw = file_at_revision(root, revision, name) if revision else (root / name).read_bytes()
        text = raw.decode("utf-8-sig").replace("\r\n", "\n").replace("\r", "\n")
        assert hashlib.sha256(text.encode("utf-8")).hexdigest() == digest, (revision, name)


# Last pre-consolidation source shared by the archived field records.
_GENERAL_SHAPE_REVISION = "fbb0dc31e8f4c093c0f6d56e395458f14289e1e3"
_GENERAL_SHAPE_SOURCES = frozenset({
    "validation/cln3d/general_shape.py",
    "validation/cln3d/general_shape_air.py",
})


def matches_source(root, name, digest):
    """Check live bytes or the exact source of the archived general-shape records."""
    if hashlib.sha256((root / name).read_bytes()).hexdigest() == digest:
        return True
    if name not in _GENERAL_SHAPE_SOURCES:
        return False
    old = file_at_revision(root, _GENERAL_SHAPE_REVISION, name)
    return hashlib.sha256(old).hexdigest() == digest
