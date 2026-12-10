"""Package a native Linux release built from a separate Studio checkout."""

import argparse
import json
from pathlib import Path
import platform
import shutil
import subprocess
import tarfile
import tempfile


def run(source, *command):
    return subprocess.check_output(command, cwd=source, text=True).strip()


def copy(source, destination):
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


def stage_notices(source, destination, packages):
    copy(source / "LICENSE", destination / "LICENSE.txt")
    copy(source / "crates/seqtometry-studio/assets/NOTICE.txt", destination / "DATA-NOTICES.txt")
    notices = destination / "licenses"
    toolchain = Path(run(source, "rustc", "+stable", "--print", "sysroot"))
    rust_docs = toolchain / "share/doc/rust"
    copy(rust_docs / "COPYRIGHT-library.html", notices / "rust/COPYRIGHT-library.html")
    shutil.copytree(rust_docs / "licenses", notices / "rust/licenses")
    index = []
    for crate in packages:
        if not crate["source"]:
            continue
        name = f"{crate['name']}-{crate['version']}"
        index.append("\n".join([name, crate["license"] or "", ", ".join(crate["authors"]),
                                crate["repository"] or ""]))
        crate_dir = Path(crate["manifest_path"]).parent
        for item in crate_dir.rglob("*"):
            if not item.is_file():
                continue
            notice = any(word in item.name.lower() for word in ("licen", "copying", "copyright", "notice"))
            font = crate["name"] == "epaint_default_fonts" and item.parent.name == "fonts" and item.suffix == ".txt"
            if notice or font:
                copy(item, notices / "crates" / name / item.relative_to(crate_dir))
    (notices / "Rust-dependencies.txt").write_text("\n\n".join(sorted(index)), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source = args.source.resolve()
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=True)
    arch = platform.machine()
    if platform.system() != "Linux" or arch not in ("x86_64", "aarch64"):
        parser.error("build on native x86_64 or aarch64 Linux")
    target = f"{arch}-unknown-linux-gnu"
    metadata = json.loads(run(source, "cargo", "+stable", "metadata", "--format-version=1",
                              "--locked", "--filter-platform", target))
    version = next(p["version"] for p in metadata["packages"] if p["name"] == "seqtometry-studio")
    binary = Path(metadata["target_directory"]) / "release/seqtometry-studio"
    if run(source, binary, "--version") != f"Seqtometry Studio {version}":
        raise RuntimeError("release binary version differs from the package version")
    with tempfile.TemporaryDirectory(dir=out) as work:
        root = Path(work) / "seqtometry-studio"
        copy(binary, root / "seqtometry-studio")
        subprocess.run(["strip", "--strip-unneeded", root / "seqtometry-studio"], check=True)
        copy(source / "scripts/check_native_studio.py", root / "check_native_studio.py")
        stage_notices(source, root, metadata["packages"])
        (root / "SOURCE_REVISION").write_text(run(source, "git", "rev-parse", "HEAD") + "\n")
        filename = f"seqtometry-studio-{version}-linux-{arch}.tar.gz"
        archive = Path(work) / filename
        with tarfile.open(archive, "w:gz") as tar:
            tar.add(root, arcname=root.name)
        archive.replace(out / filename)
    print(out / filename)


if __name__ == "__main__":
    main()
