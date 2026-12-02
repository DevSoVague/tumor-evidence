"""Download pinned input files and record what was downloaded.

Two kinds of source, both listed in configs/datasets.yaml:

* `studies`: cBioPortal datahub studies, pinned to one git commit (`datahub_ref`, or a
  per-study `ref` when a file's newest version is missing from GitHub's LFS store). Large datahub files are
  stored with Git LFS and served from media.githubusercontent.com; small ones are plain git
  blobs on raw.githubusercontent.com. We try the LFS URL first and fall back to the raw URL
  when it comes back empty.
* `downloads`: files at a fixed URL (UCSC Xena hubs). The URL carries no version, so each
  file is pinned by its sha256 instead: a download whose hash differs from the pin is
  rejected, so a silently updated upstream file can never slip in.

Every entry belongs to a project (`her2` or `origin`). `te fetch` with no arguments fetches
the her2 project only; `te fetch origin` fetches the tissue-of-origin inputs (several GB).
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


DEFAULT_PROJECT = "her2"


def resolve(names: list[str] | None, config: dict) -> list[str]:
    """Expand project names ("her2", "origin") into source names; keep source names as is."""
    sources = {**config["studies"], **config.get("downloads", {})}
    projects = {spec.get("project", DEFAULT_PROJECT) for spec in sources.values()}
    out: list[str] = []
    for name in names or [DEFAULT_PROJECT]:
        if name in projects:
            out += [s for s, spec in sources.items() if spec.get("project", DEFAULT_PROJECT) == name]
        elif name in sources:
            out.append(name)
        else:
            raise SystemExit(
                f"Unknown source {name!r}. Projects: {', '.join(sorted(projects))}; "
                f"sources: {', '.join(sources)}"
            )
    return list(dict.fromkeys(out))


def fetch(names: list[str] | None = None, *, force: bool = False) -> None:
    config = load_config()
    ref = config["datahub_ref"]
    downloads = config.get("downloads", {})
    for name in resolve(names, config):
        if name in downloads:
            print(f"{name}  (pinned URLs)")
            fetch_urls(downloads[name]["files"], paths.raw_dir(name), force=force)
        else:
            spec = config["studies"][name]
            study_ref = spec.get("ref", ref)  # per-study override, see datasets.yaml
            print(f"{name}  (datahub @ {study_ref[:10]})")
            fetch_study(name, spec["files"], study_ref, paths.raw_dir(name), force=force)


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
        try:
            _download(url, tmp)
        except RuntimeError:  # media 404: not an LFS file, or its LFS object is gone
            tmp.write_bytes(b"")
        if tmp.stat().st_size == 0:
            url = RAW_URL.format(ref=ref, study=study, file=name)
            _download(url, tmp)
        with tmp.open("rb") as fh:
            if fh.read(len(LFS_POINTER_PREFIX)) == LFS_POINTER_PREFIX:
                tmp.unlink()
                raise RuntimeError(
                    f"{url} returned a Git LFS pointer, not the file: its LFS object is "
                    "missing upstream at this ref. Pin the study to an older `ref`."
                )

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


def fetch_urls(files: list[dict], dest: Path, *, force: bool) -> None:
    """Download {name, url, sha256} entries into dest; a set sha256 must match exactly."""
    dest.mkdir(parents=True, exist_ok=True)
    manifest_path = dest / "MANIFEST.json"
    manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else {}

    for spec in files:
        name, url, pinned = spec["name"], spec["url"], spec.get("sha256")
        out = dest / name
        entry = manifest.get(name)
        if (
            not force
            and out.exists()
            and entry
            and entry["url"] == url
            and entry["bytes"] == out.stat().st_size
            and (pinned is None or entry["sha256"] == pinned)
        ):
            print(f"  ok     {name}")
            continue

        tmp = out.with_suffix(out.suffix + ".part")
        started = time.monotonic()
        _download(url, tmp)
        digest = _sha256(tmp)
        if pinned is not None and digest != pinned:
            tmp.unlink()
            raise RuntimeError(
                f"{url}: sha256 {digest} does not match the pin {pinned} in datasets.yaml. "
                "The upstream file changed; check it before updating the pin."
            )
        size = tmp.stat().st_size
        tmp.replace(out)
        manifest[name] = {
            "url": url,
            "ref": None,
            "bytes": size,
            "sha256": digest,
            "pinned": pinned is not None,
            "downloaded_at": datetime.now(UTC).isoformat(timespec="seconds"),
        }
        manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
        note = "" if pinned else "  (no sha256 pin yet: add it to datasets.yaml)"
        print(f"  fetch  {name}  {size / 1e6:.1f} MB in {time.monotonic() - started:.1f}s{note}")


def _download(url: str, out: Path, attempts: int = 3) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    for attempt in range(1, attempts + 1):
        try:
            with urllib.request.urlopen(request, timeout=300) as resp, out.open("wb") as fh:
                while chunk := resp.read(1 << 20):
                    fh.write(chunk)
            return
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            if attempt == attempts or getattr(exc, "code", None) == 404:
                raise RuntimeError(f"download failed after {attempts} attempts: {url}") from exc
            time.sleep(2**attempt)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1 << 20):
            digest.update(chunk)
    return digest.hexdigest()
