fn main() {
    println!("cargo:rerun-if-changed=src/reference_rank.cpp");
    cc::Build::new()
        .cpp(true)
        .file("src/reference_rank.cpp")
        .compile("reference_rank");
}
