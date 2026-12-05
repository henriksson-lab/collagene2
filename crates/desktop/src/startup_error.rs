//! Native GUI startup diagnostics, independent of the WebView and MCP transport.
pub fn show(error: &dyn std::fmt::Display) {
    let detail = error.to_string();
    let detail: String = detail.chars().take(2000).collect();
    let message = format!(
        "Collagene could not open.\n\n{detail}\n\nCheck that your application data folder is available and writable."
    );
    platform(&message);
}

#[cfg(target_os = "windows")]
fn platform(message: &str) {
    #[link(name = "user32")]
    unsafe extern "system" {
        fn MessageBoxW(
            window: *mut std::ffi::c_void,
            text: *const u16,
            caption: *const u16,
            flags: u32,
        ) -> i32;
    }
    let text: Vec<u16> = message
        .replace('\0', " ")
        .encode_utf16()
        .chain(Some(0))
        .collect();
    let title: Vec<u16> = "Collagene".encode_utf16().chain(Some(0)).collect();
    // Strings are null-terminated and live throughout the blocking native call.
    unsafe {
        MessageBoxW(std::ptr::null_mut(), text.as_ptr(), title.as_ptr(), 0x10);
    }
}

#[cfg(target_os = "macos")]
fn platform(message: &str) {
    use core_foundation::{base::TCFType, string::CFString};
    use core_foundation_sys::user_notification::{
        CFUserNotificationDisplayAlert, kCFUserNotificationStopAlertLevel,
    };
    let title = CFString::new("Collagene");
    let text = CFString::new(message);
    let button = CFString::new("Close");
    let mut response = 0;
    // All Core Foundation strings remain owned until the alert returns.
    unsafe {
        CFUserNotificationDisplayAlert(
            0.0,
            kCFUserNotificationStopAlertLevel,
            std::ptr::null(),
            std::ptr::null(),
            std::ptr::null(),
            title.as_concrete_TypeRef(),
            text.as_concrete_TypeRef(),
            button.as_concrete_TypeRef(),
            std::ptr::null(),
            std::ptr::null(),
            &mut response,
        );
    }
}

#[cfg(target_os = "linux")]
fn platform(message: &str) {
    use gtk::prelude::*;
    if gtk::init().is_err() {
        // A missing graphical session cannot display a native dialog either.
        eprintln!("{message}");
        return;
    }
    let dialog = gtk::MessageDialog::new(
        None::<&gtk::Window>,
        gtk::DialogFlags::MODAL,
        gtk::MessageType::Error,
        gtk::ButtonsType::Close,
        message,
    );
    dialog.set_title("Collagene");
    dialog.run();
    dialog.close();
}
