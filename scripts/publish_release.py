#!/usr/bin/env python3
"""Publish exact-commit desktop artifacts only after both required CI runs pass."""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import subprocess
import time
import tomllib
import zipfile

REPOSITORY = "henriksson-lab/collagene2"
API = "repos/" + REPOSITORY
MAX_PLATFORM_BYTES = 2 * 1024 * 1024 * 1024


def api(path):
    return json.loads(subprocess.check_output(["gh", "api", API + path], timeout=120))


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def source_commit(tag):
    value = api("/git/ref/tags/" + tag)["object"]
    if value["type"] == "tag":
        value = api("/git/tags/" + value["sha"])["object"]
    if value["type"] != "commit":
        raise ValueError("release tag does not identify a commit")
    return value["sha"]


def successful_runs(commit, wait_seconds):
    deadline = time.monotonic() + wait_seconds
    while True:
        runs = api("/actions/runs?head_sha=" + commit + "&per_page=100")["workflow_runs"]
        selected = {}
        for name in ("Check", "Desktop build"):
            candidates = [r for r in runs if r["name"] == name and r["head_sha"] == commit
                          and r["event"] in ("push", "workflow_dispatch")]
            # Reuse an already successful exact-source run rather than a duplicate
            # cancelled branch/tag run. Pull-request runs are never release authority.
            success = [r for r in candidates if r["conclusion"] == "success"]
            if success:
                selected[name] = max(success, key=lambda r: r["id"])
                continue
            if candidates and all(r["status"] == "completed" for r in candidates):
                raise ValueError(name + " did not pass for " + commit)
        if len(selected) == 2:
            return selected
        if time.monotonic() >= deadline:
            raise TimeoutError("required exact-source checks have not passed")
        print("Waiting for exact-source Check and Desktop build", flush=True)
        time.sleep(30)


def extract_verified_artifact(artifact, directory):
    if artifact["expired"] or artifact["size_in_bytes"] > MAX_PLATFORM_BYTES:
        raise ValueError("artifact expired or too large")
    archive = directory / (str(artifact["id"]) + ".zip")
    with archive.open("xb") as stream:
        subprocess.run(["gh", "api", API + "/actions/artifacts/" + str(artifact["id"]) + "/zip"],
                       stdout=stream, check=True, timeout=600)
    if artifact.get("digest") != "sha256:" + sha256(archive):
        raise ValueError("artifact download checksum mismatch")
    output = directory / str(artifact["id"])
    output.mkdir()
    with zipfile.ZipFile(archive) as source:
        members = source.infolist()
        if (len(members) > 32 or len({m.filename for m in members}) != len(members)
                or sum(m.file_size for m in members) > MAX_PLATFORM_BYTES + 1024 * 1024):
            raise ValueError("artifact layout or expanded size limit")
        for member in members:
            path = PurePosixPath(member.filename)
            if (path.is_absolute() or ".." in path.parts
                    or any(":" in part or "\\" in part for part in path.parts)
                    or stat.S_ISLNK(member.external_attr >> 16)):
                raise ValueError("unsafe artifact path")
            target = output.joinpath(*path.parts)
            if member.is_dir():
                target.mkdir(parents=True, exist_ok=True)
            else:
                target.parent.mkdir(parents=True, exist_ok=True)
                with source.open(member) as src, target.open("xb") as dst:
                    shutil.copyfileobj(src, dst, 1024 * 1024)
    return output


def stage_packages(run, commit, version, directory):
    artifacts = api("/actions/runs/" + str(run["id"]) + "/artifacts?per_page=100")["artifacts"]
    packages = [a for a in artifacts if a["name"].startswith("desktop-packages-unsigned-")
                and a["name"].endswith("-" + commit)]
    if len(packages) != 3:
        raise ValueError("release needs three platform package artifacts")
    assets = directory / "assets"
    assets.mkdir()
    platforms = set()
    checksums = {}
    for artifact in packages:
        if artifact["workflow_run"]["head_sha"] != commit:
            raise ValueError("foreign artifact source")
        output = extract_verified_artifact(artifact, directory)
        manifests = list(output.rglob("BUILD.json"))
        if len(manifests) != 1:
            raise ValueError("missing or ambiguous build manifest")
        manifest = manifests[0]
        if manifest.stat().st_size > 64 * 1024:
            raise ValueError("build manifest too large")
        metadata = json.loads(manifest.read_text())
        if (metadata["source_revision"] != commit or not metadata["gui_packaging_checked"]
                or metadata["signed"] or metadata["profile"] not in ("development", "release")
                or metadata["frontend_artifact"] != "desktop-frontend-" + commit):
            raise ValueError("build metadata does not match release")
        system = {"Linux": "linux", "Windows": "windows", "Darwin": "macos"}[metadata["os"]]
        arch = {"AMD64": "x86_64", "x86_64": "x86_64", "arm64": "aarch64", "aarch64": "aarch64"}[metadata["architecture"]]
        if system in platforms:
            raise ValueError("duplicate platform")
        platforms.add(system)
        expected = 2 if system == "macos" else 1
        if len(metadata["sha256"]) != expected:
            raise ValueError("unexpected package count")
        actual = {p.name for p in manifest.parent.iterdir() if p.is_file()}
        if actual != set(metadata["sha256"]) | {"BUILD.json"}:
            raise ValueError("unexpected package contents")
        for name, digest in metadata["sha256"].items():
            if Path(name).name != name or not re.fullmatch(r"[0-9a-f]{64}", digest):
                raise ValueError("invalid package identity")
            payload = manifest.parent / name
            if sha256(payload) != digest:
                raise ValueError("package checksum mismatch")
            suffix = next((suffix for suffix in (".app.tar.gz", ".dmg", ".deb", ".exe") if name.endswith(suffix)), None)
            allowed = {"linux": {".deb"}, "windows": {".exe"}, "macos": {".dmg", ".app.tar.gz"}}
            if suffix not in allowed[system]:
                raise ValueError("package type does not match platform")
            if suffix in (".deb", ".dmg") and version not in name:
                raise ValueError("package version does not match tag")
            dest = assets / f"Collagene-{version}-{system}-{arch}{suffix}"
            if dest.exists():
                raise ValueError("duplicate release filename")
            shutil.copyfile(payload, dest)
            checksums[dest.name] = digest
    if platforms != {"linux", "windows", "macos"}:
        raise ValueError("missing platform")
    (assets / "SHA256SUMS").write_text("".join(f"{digest}  {name}\n" for name, digest in sorted(checksums.items())))
    return assets


def publish(tag, commit, runs, assets, directory):
    releases = api("/releases?per_page=100")
    existing = next((r for r in releases if r["tag_name"] == tag), None)
    if existing:
        raise ValueError("release already exists; inspect it rather than overwriting")
    notes = directory / "notes.md"
    notes.write_text(
        f"Collagene {tag[1:]} desktop GUI.\n\n"
        "Windows: open the portable executable. macOS: open the DMG and copy Collagene to Applications. "
        "Linux: install the Debian package and open Collagene from the applications menu.\n\n"
        "Downloads are unsigned. Windows requires WebView2 Runtime. Checksums are in `SHA256SUMS`. "
        "For a shared lab server, build from source and follow the server installation guide.\n\n"
        + " · ".join(f"[{name}]({run['html_url']})" for name, run in runs.items()) + "\n")
    files = sorted(assets.iterdir())
    expected = {p.name: (p.stat().st_size, "sha256:" + sha256(p)) for p in files}
    subprocess.run(["gh", "release", "create", tag, *map(str, files), "--repo", REPOSITORY,
                    "--draft", "--target", commit, "--title", "Collagene " + tag[1:],
                    "--notes-file", str(notes)], check=True)
    release = next(r for r in api("/releases?per_page=100") if r["tag_name"] == tag)
    uploaded = api("/releases/" + str(release["id"]) + "/assets?per_page=100")
    if not release["draft"] or {a["name"] for a in uploaded} != set(expected):
        raise ValueError("draft upload roster mismatch")
    for asset in uploaded:
        size, digest = expected[asset["name"]]
        if asset["state"] != "uploaded" or asset["size"] != size or asset.get("digest") != digest:
            raise ValueError("draft upload verification failed")
    if source_commit(tag) != commit:
        raise ValueError("release tag moved during upload")
    patch = directory / "publish.json"
    patch.write_text('{"draft":false}\n')
    subprocess.run(["gh", "api", "--method", "PATCH", API + "/releases/" + str(release["id"]),
                    "--input", str(patch)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tag", required=True)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--wait-seconds", type=int, default=0)
    args = parser.parse_args()
    if not re.fullmatch(r"v\d+\.\d+\.\d+", args.tag) or not 0 <= args.wait_seconds <= 9600:
        raise ValueError("release needs a version tag and bounded wait")
    commit = source_commit(args.tag)
    local = subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip()
    version = tomllib.loads(Path("Cargo.toml").read_text())["workspace"]["package"]["version"]
    if local != commit or version != args.tag[1:] or json.loads(Path("crates/desktop/tauri.conf.json").read_text())["version"] != version:
        raise ValueError("checkout and application versions must match the release tag")
    runs = successful_runs(commit, args.wait_seconds)
    args.directory.mkdir(parents=True, exist_ok=False)
    assets = stage_packages(runs["Desktop build"], commit, version, args.directory)
    publish(args.tag, commit, runs, assets, args.directory)


if __name__ == "__main__":
    main()
