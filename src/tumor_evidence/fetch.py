"""Download pinned cBioPortal datahub files and record what was downloaded.

Large datahub files are stored with Git LFS and served from media.githubusercontent.com;
small ones are plain git blobs on raw.githubusercontent.com. We try the LFS URL first and
fall back to the raw URL when it comes back empty.
"""

from __future__ import annotations

import hashlib
import json
import time
import urllib.error
import urllib.request
from datetime import UTC, datetime
from pathlib import Path

import yaml

from tumor_evidence import paths

MEDIA_URL = "https://media.githubusercontent.com/media/cBioPortal/datahub/{ref}/public/{study}/{file}"
RAW_URL = "https://raw.githubusercontent.com/cBioPortal/datahub/{ref}/public/{study}/{file}"
LFS_POINTER_PREFIX = b"version https://git-lfs"
USER_AGENT = "tumor-evidence-fetch/0.1"


def load_config() -> dict:
    with (paths.CONFIG_DIR / "datasets.yaml").open() as fh:
        return yaml.safe_load(fh)


def fetch(studies: list[str] | None = None, *, force: bool = False) -> None:
    config = load_config()
    ref = config["datahub_ref"]
    available = config["studies"]
    for study in studies or list(available):
        if study not in available:
            raise SystemExit(f"Unknown study {study!r}. Known: {', '.join(available)}")
        print(f"{study}  (datahub @ {ref[:10]})")
        fetch_study(study, available[study]["files"], ref, paths.raw_dir(study), force=force)


def fetch_study(study: str, files: list[str], ref: str, dest: Path, *, force: bool) -> None:
    dest.mkdir(parents=True, exist_ok=True)
    manifest_path = dest / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    for name in files:
        out = dest / name
        entry = manifest.get(name)
        if (
            not force
            and out.exists()
            and entry
            and entry["ref"] == ref
            and entry["bytes"] == out.stat().st_size
        ):
            print(f"  ok     {name}")
            continue

        tmp = out.with_suffix(out.suffix + ".part")
        url = MEDIA_URL.format(ref=ref, study=study, file=name)
        started = time.monotonic()
        _download(url, tmp)
        if tmp.stat().st_size == 0:
            url = RAW_URL.format(ref=ref, study=study, file=name)
            _download(url, tmp)
        with tmp.open("rb") as fh:
            if fh.read(len(LFS_POINTER_PREFIX)) == LFS_POINTER_PREFIX:
                tmp.unlink()
                raise RuntimeError(f"{url} returned a Git LFS pointer, not the file")

        size = tmp.stat().st_size
        tmp.replace(out)
        manifest[name] = {
            "url": url,
            "ref": ref,
            "bytes": size,
            "sha256": _sha256(out),
            "downloaded_at": datetime.now(UTC).isoformat(timespec="seconds"),
        }
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
        print(f"  fetch  {name}  {size / 1e6:.1f} MB in {time.monotonic() - started:.1f}s")


def _download(url: str, out: Path, attempts: int = 3) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(1, attempts + 1):
        try:
            with urllib.request.urlopen(request, timeout=120) as resp, out.open("wb") as fh:
                while chunk := resp.read(1 << 20):
                    fh.write(chunk)
            return
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            if attempt == attempts:
                raise RuntimeError(f"download failed after {attempts} attempts: {url}") from exc
            time.sleep(2**attempt)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()
