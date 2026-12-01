# Browser asset cleanup

The Trunk post-build hook runs `strip_debug_names` on the generated staging
directory. It removes only optional WebAssembly `name` sections and updates the
matching WASM preload integrity value. Executable sections, other custom sections,
JavaScript and stylesheet integrity remain unchanged.

Input paths, file counts and byte sizes are bounded; symlinks are rejected and
replacement uses temporary files. `scripts/stage_preview.py` then validates the
current native-execution declaration and immutable asset references. Scientific
jobs use native HTTP/Tauri execution; no scientific WASM worker is packaged.
