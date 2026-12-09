use std::{env, path::PathBuf, process::Command};

fn pkg_directory(name: &str) -> PathBuf {
    let exe = env::var_os("PKG_CONFIG").unwrap_or_else(|| "pkg-config".into());
    let out = Command::new(exe)
        .args([format!("--variable={name}"), "gmp".to_owned()])
        .output()
        .expect("pkg-config is required to locate GMP");
    assert!(
        out.status.success(),
        "cannot locate GMP with pkg-config: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let dir = String::from_utf8(out.stdout).expect("pkg-config returned an invalid path");
    assert!(!dir.trim().is_empty(), "GMP {name} is missing");
    PathBuf::from(dir.trim())
}

fn run(cmd: &mut Command) {
    let status = cmd
        .status()
        .unwrap_or_else(|err| panic!("cannot run {cmd:?}: {err}"));
    assert!(status.success(), "command failed: {cmd:?}");
}

fn main() {
    println!("cargo:rerun-if-changed=native/prime.c");
    for key in [
        "CC",
        "AR",
        "PKG_CONFIG",
        "PKG_CONFIG_PATH",
        "PKG_CONFIG_LIBDIR",
        "PKG_CONFIG_SYSROOT_DIR",
    ] {
        println!("cargo:rerun-if-env-changed={key}");
    }
    let out = PathBuf::from(env::var_os("OUT_DIR").unwrap());
    let object = out.join("prime.o");
    let library = out.join("libgaussprime.a");
    let compiler = env::var_os("CC").unwrap_or_else(|| "cc".into());
    let archiver = env::var_os("AR").unwrap_or_else(|| "ar".into());
    run(Command::new(compiler)
        .args(["-std=c11", "-O3", "-fPIC", "-I"])
        .arg(pkg_directory("includedir"))
        .arg("-c")
        .arg("native/prime.c")
        .arg("-o")
        .arg(&object));
    run(Command::new(archiver).arg("crs").arg(library).arg(object));
    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=gaussprime");
    println!(
        "cargo:rustc-link-search=native={}",
        pkg_directory("libdir").display()
    );
    println!("cargo:rustc-link-lib=gmp");
}
