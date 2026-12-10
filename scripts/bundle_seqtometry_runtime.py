#!/usr/bin/env python3
"""Bundle the active macOS R interpreter and the installed MAGIC dependency closure."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

MAGIC_PACKAGES = ["Matrix", "RSpectra", "RcppHNSW", "MatrixGenerics", "sparseMatrixStats"]
MANIFEST = "studio-r-runtime.json"

# Rscript uses RHOME to locate bin/R. bin/R in an installed CRAN framework
# normally hardcodes /Library/Frameworks, so provide a relocatable launcher.
ENVIRONMENT = """#!/bin/sh
set -eu
R_HOME="$(CDPATH= cd -P "$(dirname "$0")/.." && pwd)"
export R_HOME RHOME="$R_HOME" R_SHARE_DIR="$R_HOME/share" R_DOC_DIR="$R_HOME/doc" R_INCLUDE_DIR="$R_HOME/include"
export R_LIBS="$R_HOME/library" R_LIBS_USER="$R_HOME/library" R_LIBS_SITE="$R_HOME/library"
export R_DEFAULT_PACKAGES=utils,stats
"""

def output(cmd, **kwargs):
    return subprocess.check_output(cmd, text=True, **kwargs).strip()

def copy(src, dst):
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)

def metadata(rscript, env):
    expression = """
    packages <- c(commandArgs(TRUE), "base", "compiler", "codetools", "stats", "utils", "tools", "methods")
    installed <- installed.packages(noCache=TRUE)
    missing <- setdiff(packages, rownames(installed))
    if (length(missing)) stop("Missing R build dependencies: ", paste(missing, collapse=", "))
    deps <- tools::package_dependencies(packages, db=installed,
        which=c("Depends", "Imports"), recursive=TRUE)
    packages <- unique(c(packages, unlist(deps, use.names=FALSE)))
    cat(R.home(), "\\n", R.version.string, "\\n", R.version$platform, "\\n", sep="")
    for (p in sort(packages)) {
        d <- packageDescription(p)
        cat("runtime", p, find.package(p), d$Version, gsub("[\\r\\n\\t]+", " ", d$License), sep="\\t")
        cat("\\n")
    }
    headers <- setdiff(unlist(tools::package_dependencies(packages, db=installed,
        which="LinkingTo", recursive=TRUE), use.names=FALSE), packages)
    for (p in sort(headers)) {
        d <- packageDescription(p)
        cat("header", p, find.package(p), d$Version, gsub("[\\r\\n\\t]+", " ", d$License), sep="\\t")
        cat("\\n")
    }
    """
    lines = output([rscript, "--vanilla", "-e", expression, *MAGIC_PACKAGES], env=env).splitlines()
    paths, packages, headers = {}, {}, {}
    for line in lines[3:]:
        kind, name, path, version, license_name = line.split("\t")
        (headers if kind == "header" else paths)[name] = Path(path)
        packages[name] = {"version": version, "license": license_name, "use": kind}
    return Path(lines[0]).resolve(), paths, headers, {"r": lines[1], "platform": lines[2], "packages": packages}

def make_launcher(path, binary):
    path.write_text(ENVIRONMENT + 'exec "$R_HOME/bin/exec/' + binary + '" "$@"\n')
    path.chmod(0o755)

def relocate(runtime, home):
    pending = [runtime/"bin/exec/R", runtime/"bin/exec/Rscript", *runtime.rglob("*.so")]
    seen = set()
    while pending:
        binary = pending.pop()
        if binary in seen:
            continue
        seen.add(binary)
        # otool prints the library's own install ID alongside its dependencies.
        id_lines = output(["/usr/bin/otool", "-D", binary]).splitlines()
        install_id = id_lines[1].strip() if len(id_lines) > 1 else ""
        changes = []
        if binary.suffix == ".dylib" and install_id:
            changes.extend(["-id", "@loader_path/" + binary.name])
        lines = output(["/usr/bin/otool", "-L", binary]).splitlines()[1:]
        for line in lines:
            linked = line.split(" (compatibility version", 1)[0].strip()
            if linked == install_id or linked.startswith(("/usr/lib/", "/System/Library/")):
                continue
            source = Path(linked)
            if linked.startswith("@loader_path/"):
                # Installed packages from a previous bundle already point at the
                # private library directory. Recover originals from the build R.
                target = (binary.parent / linked.removeprefix("@loader_path/")).resolve()
                if target.parent != (runtime/"lib").resolve():
                    raise RuntimeError(f"Unexpected loader-relative dependency {linked}")
                source = home/"lib"/target.name
            if not source.is_absolute() or not source.is_file():
                raise RuntimeError(f"Unsupported dynamic dependency {linked} in {binary.name}")
            # Refuse host-specific libraries outside the R framework. The worker
            # must be usable on a machine without Homebrew or XQuartz.
            if not source.resolve().is_relative_to(home):
                raise RuntimeError(f"External dynamic dependency {source} in {binary.name}")
            local = runtime/"lib"/source.name
            if not local.exists():
                copy(source, local)
            pending.append(local)
            target = "@loader_path/" + os.path.relpath(local, binary.parent)
            if linked != target:
                changes.extend(["-change", linked, target])
        if changes:
            subprocess.run(["/usr/bin/install_name_tool", *changes, binary], check=True,
                           stderr=subprocess.PIPE)
        subprocess.run(["/usr/bin/codesign", "--force", "--sign", "-", "--timestamp=none", binary],
                       check=True, stderr=subprocess.PIPE)

def verify(runtime):
    expression = """
    stopifnot(length(.libPaths()) == 1L,
              normalizePath(.libPaths()) == normalizePath(file.path(R.home(), "library")))
    for (p in commandArgs(TRUE)) loadNamespace(p)
    A <- Matrix::sparseMatrix(i=c(1,2,3), j=c(1,2,3), x=c(1,3,2))
    stopifnot(length(MatrixGenerics::colSds(A)) == 3L, length(RSpectra::svds(A, 1)$d) == 1L)
    H <- RcppHNSW::hnsw_knn(matrix(seq_len(24L), ncol=3), 2L)
    stopifnot(nrow(H$idx) == 8L)
    dylibs <- vapply(getLoadedDLLs(), function(x) x[["path"]], "")
    stopifnot(all(startsWith(dylibs[nzchar(dylibs) & dylibs != "base"], R.home())))
    """
    env = {"PATH": "/usr/bin:/bin", "HOME": str(runtime), "LC_ALL": "C"}
    subprocess.run([runtime/"bin/Rscript", "--vanilla", "-e", expression, *MAGIC_PACKAGES],
                   env=env, check=True)

def build(runtime, rscript, env):
    home, packages, headers, info = metadata(rscript, env)
    if sys.platform != "darwin":
        raise RuntimeError("This bundler requires a macOS R framework")
    runtime.mkdir()
    copy(home/"bin/exec/R", runtime/"bin/exec/R")
    copy(home/"bin/Rscript", runtime/"bin/exec/Rscript")
    make_launcher(runtime/"bin/Rscript", "Rscript")
    make_launcher(runtime/"bin/R", "R")
    shutil.copytree(home/"share", runtime/"share")
    shutil.copytree(home/"etc", runtime/"etc")
    copy(home/"modules/lapack.so", runtime/"modules/lapack.so")
    for file in ("COPYING", "COPYRIGHTS", "AUTHORS", "THANKS"):
        copy(home/"doc"/file, runtime/"doc"/file)
    assets = Path(__file__).resolve().parents[1]/"crates/seqtometry-studio/assets"
    copy(assets/"GCC-Runtime-Library-Exception.txt", runtime/"share/licenses/GCC-Runtime-Library-Exception.txt")
    ignore = shutil.ignore_patterns("*.dSYM", "cairo.so")
    for name, src in packages.items():
        shutil.copytree(src, runtime/"library"/name, ignore=ignore)
    for name, src in headers.items():
        # Headers compiled into the shipped extensions carry their own notices.
        notices = runtime/"share/licenses"/name
        for file in src.iterdir():
            if file.is_file() and file.name.startswith(("DESCRIPTION", "COPY", "LICEN", "AUTHORS", "NOTICE")):
                copy(file, notices/file.name)
    relocate(runtime, home)
    verify(runtime)
    (runtime/MANIFEST).write_text(json.dumps(info, indent=2) + "\n")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--rscript", default=os.environ.get("SEQTOMETRY_BUILD_RSCRIPT") or shutil.which("Rscript") or "/usr/local/bin/Rscript")
    args = parser.parse_args()
    dest = args.destination.resolve()
    if dest.exists() and not (dest/MANIFEST).is_file():
        parser.error(f"Refusing to replace an unrelated directory: {dest}")
    dest.parent.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    if dest.exists():
        # The existing release can supply a matching package when rebuilding
        # offline. Preserve packages explicitly selected by the build first.
        env["R_LIBS"] = os.pathsep.join(filter(None, [env.get("R_LIBS"), str(dest/"library")]))
    with tempfile.TemporaryDirectory(prefix=".studio-runtime-", dir=dest.parent) as temp:
        runtime = Path(temp)/"new"
        build(runtime, args.rscript, env)
        old = Path(temp)/"previous"
        if dest.exists():
            dest.rename(old)
        try:
            runtime.rename(dest)
        except OSError:
            if old.exists():
                old.rename(dest)
            raise
    print(f"Verified bundled R runtime at {dest}")

if __name__ == "__main__":
    main()
