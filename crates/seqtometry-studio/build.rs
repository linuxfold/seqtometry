fn main() {
    println!("cargo:rerun-if-changed=src/reference_rank.cpp");
    let mut build = cc::Build::new();
    build.cpp(true).file("src/reference_rank.cpp");
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        assert!(
            std::env::var("TARGET").as_deref() == Ok("x86_64-pc-windows-gnu")
                && build.get_compiler().is_like_gnu(),
            "Windows x64 scoring requires Rtools GCC and x86_64-pc-windows-gnu for R-compatible tied ranks. See INSTALL.md."
        );
    }
    build.compile("reference_rank");
}
