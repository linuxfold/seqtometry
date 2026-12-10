"""Stage the tested Windows GNU release and its redistributable notices."""

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


ROOT = Path(__file__).resolve().parents[1]
TARGET = "x86_64-pc-windows-gnu"
TOOLCHAIN = f"+stable-{TARGET}"


def output(*args):
    return subprocess.check_output(args, cwd=ROOT, text=True, errors="replace")


def copy(source, dest):
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(source, dest)


def stage_runtime(executable, dest, compiler, sysroot):
    rust_bin = sysroot / "lib/rustlib" / TARGET / "bin"
    directories = [rust_bin / "self-contained", rust_bin, sysroot / "bin", compiler.parent]
    pending = [executable]
    seen = set()
    while pending:
        binary = pending.pop()
        copy(binary, dest / binary.name)
        imports = output(compiler.with_name("objdump.exe"), "-p", binary)
        for name in re.findall(r"DLL Name:\s*(\S+)", imports, re.IGNORECASE):
            name = name.lower()
            if name in seen or name.startswith(("api-ms-", "ext-ms-")):
                continue
            seen.add(name)
            if (Path(os.environ["SystemRoot"]) / "System32" / name).is_file():
                continue
            if not re.fullmatch(r"lib(gcc_s_seh-1|stdc\+\+-6|winpthread-1)\.dll", name):
                raise RuntimeError(f"Unexpected runtime dependency {name} in {binary.name}")
            source = next((d / name for d in directories if (d / name).is_file()), None)
            if source is None:
                raise FileNotFoundError(f"Could not locate runtime dependency {name}")
            pending.append(source)
    print("Windows imports:", ", ".join(sorted(seen)))


def stage_notices(dest, compiler, sysroot):
    copy(ROOT / "LICENSE", dest / "LICENSE.txt")
    copy(ROOT / "crates/seqtometry-studio/assets/NOTICE.txt", dest / "DATA-NOTICES.txt")
    notices = dest / "licenses"
    rust_docs = sysroot / "share/doc/rust"
    for source in (rust_docs / "licenses").glob("*.txt"):
        copy(source, notices / "rust/licenses" / source.name)
    copy(rust_docs / "COPYRIGHT-library.html", notices / "rust/COPYRIGHT-library.html")
    prefix = compiler.parent.parent
    for source in prefix.rglob("COPYING*"):
        if source.is_file() and ("mingw" in source.name.lower()
                                 or source.name in {"COPYING.RUNTIME", "COPYING3", "COPYING.winpthreads.txt"}):
            copy(source, notices / "rtools" / source.name)
    packages = json.loads(output("cargo", TOOLCHAIN, "metadata", "--format-version=1",
                                 "--locked", "--filter-platform", TARGET))["packages"]
    index = []
    for package in packages:
        if not package["source"]:
            continue
        name = f"{package['name']}-{package['version']}"
        index.append("\n".join([name, package["license"] or "", ", ".join(package["authors"]),
                                package["repository"] or ""]))
        root = Path(package["manifest_path"]).parent
        for source in root.rglob("*"):
            if not source.is_file():
                continue
            license_file = any(word in source.name.lower() for word in ("licen", "copying", "copyright", "notice"))
            font_notice = package["name"] == "epaint_default_fonts" and source.parent.name == "fonts" and source.suffix == ".txt"
            if license_file or font_notice:
                copy(source, notices / "crates" / name / source.relative_to(root))
    (notices / "Rust-dependencies.txt").write_text("\n\n".join(index), encoding="utf-8")


def main():
    compiler = Path(os.environ["CXX_x86_64_pc_windows_gnu"]).resolve(strict=True)
    sysroot = Path(output("rustc", TOOLCHAIN, "--print", "sysroot").strip())
    binary = ROOT / "target" / TARGET / "release/seqtometry-studio.exe"
    destination = ROOT / "dist/windows-x64"
    if destination.exists():
        raise FileExistsError(f"Choose a clean distribution directory: {destination}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        stage = Path(temp) / "package"
        stage_runtime(binary, stage, compiler, sysroot)
        stage_notices(stage, compiler, sysroot)
        stage.rename(destination)
    print(f"Staged Windows x64 release in {destination}")


if __name__ == "__main__":
    main()
