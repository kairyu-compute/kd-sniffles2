use std::env;

fn main() {
    println!("cargo:rerun-if-env-changed=LAGOTTOSV_CPU_TARGET");
    println!("cargo:rerun-if-env-changed=LAGOTTOSV_MARCH_NATIVE");

    let arch = env::var("CARGO_CFG_TARGET_ARCH").unwrap_or_else(|_| "unknown".to_string());
    let target_os = env::var("CARGO_CFG_TARGET_OS").unwrap_or_else(|_| "unknown".to_string());
    let default_target = if arch == "aarch64" && target_os == "macos" {
        "apple-m1"
    } else {
        "generic"
    };
    let cpu_target = if let Ok(explicit) = env::var("LAGOTTOSV_CPU_TARGET") {
        let trimmed = explicit.trim();
        if !trimmed.is_empty() {
            trimmed.to_string()
        } else {
            default_target.to_string()
        }
    } else if env::var("LAGOTTOSV_MARCH_NATIVE").ok().as_deref() == Some("1") {
        "native".to_string()
    } else {
        default_target.to_string()
    };

    println!("cargo:rustc-env=LAGOTTOSV_RUST_CPU_TARGET={cpu_target}");
}
