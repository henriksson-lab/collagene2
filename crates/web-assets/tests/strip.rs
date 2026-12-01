use std::{
    fs,
    path::PathBuf,
    sync::atomic::{AtomicU64, Ordering},
};
struct Temp(PathBuf);
impl Temp {
    fn new() -> Self {
        static NEXT: AtomicU64 = AtomicU64::new(0);
        let path = std::env::temp_dir().join(format!(
            "collagene-assets-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
#[test]
fn stripping_preserves_executable_sections_and_updates_only_matching_integrity() {
    use base64::Engine;
    use sha2::{Digest, Sha384};
    let t = Temp::new();
    let mut before = b"\0asm\x01\0\0\0".to_vec();
    before.extend([1, 1, 0]);
    let mut expected = before.clone();
    before.extend([0, 5, 4, b'n', b'a', b'm', b'e']);
    let other = [0, 6, 5, b'o', b't', b'h', b'e', b'r'];
    before.extend(other);
    expected.extend(other);
    fs::write(t.0.join("app.wasm"), &before).unwrap();
    fs::write(t.0.join("index.html"),r#"<link rel="preload" href="/app.wasm" integrity="sha384-old"><link rel="stylesheet" href="/app.css" integrity="sha384-preserve">"#).unwrap();
    let changed = collagene_web_assets::strip_debug_names(&t.0).unwrap();
    assert_eq!(
        changed,
        vec![(
            "app.wasm".into(),
            before.len() as u64,
            expected.len() as u64
        )]
    );
    assert_eq!(fs::read(t.0.join("app.wasm")).unwrap(), expected);
    let html = fs::read_to_string(t.0.join("index.html")).unwrap();
    let digest = base64::engine::general_purpose::STANDARD.encode(Sha384::digest(&expected));
    assert!(html.contains(&format!("sha384-{digest}")));
    assert!(html.contains("sha384-preserve"));
}
#[test]
fn malformed_sections_are_rejected_without_replacing_the_asset() {
    let t = Temp::new();
    let mut bytes = b"\0asm\x01\0\0\0".to_vec();
    bytes.extend([0, 128]);
    fs::write(t.0.join("app.wasm"), &bytes).unwrap();
    assert!(collagene_web_assets::strip_debug_names(&t.0).is_err());
    assert_eq!(fs::read(t.0.join("app.wasm")).unwrap(), bytes);
}
