#!/usr/bin/env python3
"""Explicit workspace-file QA for an isolated development lab/profile.

Uses the running Chrome CDP target and COLLAGENE_QA_ORIGIN from browser_qa.
This changes the demonstration document and can create saved library revisions.
It does not clear storage, inspect automatic recovery slots or claim to test the
per-record pending-save queue. Run only after the implementation batch is complete.
"""
import io
import json
import os
import time
import zipfile
from pathlib import Path

from browser_qa import QA_ORIGIN, Browser

DIRECTORY = Path(os.environ.get("COLLAGENE_QA_OUTPUT", "/big/temp/collagene2-workspace-qa"))
ARCHIVE_NAME = "collagene-workspace.cg2workspace"
TITLE = ".editor-document-name h1"


def wait_file(path):
    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        if path.exists() and not path.with_suffix(path.suffix + ".crdownload").exists():
            return path.read_bytes()
        time.sleep(0.1)
    raise AssertionError(f"Download did not finish: {path}")


def manifest(data):
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        return json.loads(archive.read("manifest.json"))


def tamper_blob(data):
    # Valid ZIP CRC, stale native content hash: the native loader must refuse it.
    output = io.BytesIO()
    with zipfile.ZipFile(io.BytesIO(data)) as original, zipfile.ZipFile(output, "w", compression=zipfile.ZIP_STORED) as changed:
        damaged = False
        for entry in original.infolist():
            value = original.read(entry.filename)
            if not damaged and entry.filename.startswith("blobs/") and value:
                value = bytes([value[0] ^ 1]) + value[1:]
                damaged = True
            changed.writestr(entry.filename, value)
    assert damaged
    return output.getvalue()


def main():
    browser = Browser()
    DIRECTORY.mkdir(parents=True, exist_ok=True)
    browser.call("Browser.setDownloadBehavior", {"behavior": "allow", "downloadPath": str(DIRECTORY)})
    browser.call("Emulation.setDeviceMetricsOverride", {"width": 1600, "height": 1000, "deviceScaleFactor": 1, "mobile": False})
    browser.call("Page.navigate", {"url": QA_ORIGIN})
    browser.wait(f"!!document.querySelector({json.dumps(TITLE)})")

    def title(name):
        browser.wait(f"document.querySelector({json.dumps(TITLE)})?.textContent==={json.dumps(name)}")

    def close_dialog():
        browser.pointer_click("document.querySelector('button[aria-label=\"Close dialog\"]')")
        browser.wait("!document.querySelector('[role=dialog]')")

    def file_menu(action):
        browser.pointer_click("document.querySelector('.document-file-menu > summary')")
        browser.click(action)

    def workspace_dialog():
        file_menu("Workspace files…")
        browser.wait("!!document.querySelector('[role=dialog] input[accept*=cg2workspace]')")

    def export_workspace():
        path = DIRECTORY / ARCHIVE_NAME
        path.unlink(missing_ok=True)
        workspace_dialog()
        browser.click("Save workspace file")
        data = wait_file(path)
        close_dialog()
        return data

    def open_workspace(path, expected_name=None):
        workspace_dialog()
        browser.call("DOM.enable")
        root = browser.call("DOM.getDocument")["root"]["nodeId"]
        node = browser.call("DOM.querySelector", {"nodeId": root, "selector": "[role=dialog] input[accept*=cg2workspace]"})["nodeId"]
        assert node, "Workspace file input is missing"
        browser.call("DOM.setFileInputFiles", {"nodeId": node, "files": [str(path)]})
        if expected_name is not None:
            title(expected_name)
            browser.wait("!document.querySelector('[role=dialog]')")
        else:
            browser.wait("(()=>{const s=document.querySelector('[role=dialog] p[role=status]');return s&&s.textContent.trim()&&s.textContent!=='Opening workspace…'})()")

    def rename(name):
        file_menu("Document settings…")
        browser.evaluate("(()=>{const input=document.querySelector('input[aria-label=\"Document name\"]');input.value=" + json.dumps(name) + ";input.dispatchEvent(new Event('input',{bubbles:true}));})()")
        browser.click("Apply")
        title(name)
        browser.wait("!document.querySelector('[role=dialog]')")

    # Branches and undo remain document history, independent of session recovery.
    rename("workspace_qa_A")
    rename("workspace_qa_B")
    browser.pointer_click("document.querySelector('button[title=\"Undo\"]')")
    title("workspace_qa_A")
    rename("workspace_qa_C")
    archive = export_workspace()
    expected = manifest(archive)
    active = expected["active_document"]
    assert len([event for event in expected["history"] if event["document_id"] == active]) >= 4
    original_path = DIRECTORY / "original.cg2workspace"
    original_path.write_bytes(archive)

    rename("workspace_qa_replacement")
    open_workspace(original_path, "workspace_qa_C")
    restored = manifest(export_workspace())
    for key in ("documents", "history", "active_document", "candidates", "active_candidate"):
        assert restored[key] == expected[key], f"Explicit import changed {key}"

    corrupt_path = DIRECTORY / "tampered.cg2workspace"
    corrupt_path.write_bytes(tamper_blob(archive))
    open_workspace(corrupt_path)
    title("workspace_qa_C")
    close_dialog()
    after_rejection = manifest(export_workspace())
    for key in ("documents", "history", "active_document", "candidates", "active_candidate"):
        assert after_rejection[key] == restored[key], f"Rejected import changed {key}"

    assert not browser.exceptions, json.dumps(browser.exceptions)
    assert not browser.console_errors, json.dumps(browser.console_errors)
    print("Workspace-file QA passed: retained branches, explicit export/import and atomic tamper rejection.")


if __name__ == "__main__":
    main()
