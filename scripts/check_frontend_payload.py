#!/usr/bin/env python3
"""Reject native reference packs and export fonts embedded in browser WASM."""
import argparse
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def native_payloads():
    paths = list((ROOT / "crates/antibody-numbering/data").rglob("*.json"))
    paths.append(ROOT / "crates/enzyme-catalog/data/catalog.json")
    paths.extend((ROOT / "data/pryor2020").glob("*.xlsx"))
    paths.extend((ROOT / "crates/core/assets/fonts").glob("*.ttf"))
    for path in sorted(paths):
        data = path.read_bytes()
        if len(data) >= 1024:
            yield path.relative_to(ROOT).as_posix(), data


def verify(assets):
    """Inspect bytes only; no browser, HTTP, or application execution."""
    wasm = [(name, asset[0]) for name, asset in assets.items() if name.endswith(".wasm")]
    failures = []
    for source, payload in native_payloads():
        for name, data in wasm:
            if payload in data:
                failures.append(f"{name}: {source} ({len(payload)} bytes)")
    if failures:
        raise ValueError("Native payload embedded in frontend:\n" + "\n".join(failures))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    assets = {path.name: (path.read_bytes(),) for path in args.root.glob("*.wasm")}
    if not assets:
        parser.error("No WebAssembly assets found")
    verify(assets)
    print("Frontend contains no native reference packs or export fonts.")


if __name__ == "__main__":
    main()
