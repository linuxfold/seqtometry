# Install Seqtometry Studio on macOS

## Give this prompt to your agent

```text
Install Seqtometry Studio for my macOS account. Clone main from https://github.com/linuxfold/seqtometry.git into a new directory and follow INSTALL.md at that revision. Build the signed application with its bundled R runtime. Preserve any existing installations. Verify the installed app's signature, source revision, CLI version, agent schema and bundled R packages. Report the application path, executable path, commit and verification results.
```

## Check the build tools

Use a native macOS shell and a CRAN R framework for your Mac's architecture. Install Apple's Command Line Tools with `xcode-select --install` if needed, then finish the macOS installer. Install Rust stable with rustup and the full CRAN macOS installer for R. The packaging script uses Apple's Python 3.9 or later at `/usr/bin/python3`. [Rust installation](https://www.rust-lang.org/tools/install) · [CRAN R for macOS](https://cran.r-project.org/bin/macosx/)

Run the following blocks in the same Bash session. If using zsh, enter `/bin/bash` first.

```bash
set -euo pipefail
export PATH="$HOME/.cargo/bin:$PATH"
export RUSTUP_TOOLCHAIN=stable
export SEQTOMETRY_BUILD_RSCRIPT="/Library/Frameworks/R.framework/Resources/bin/Rscript"

xcode-select -p
xcrun --find clang++
git --version
rustc --version
cargo --version
/usr/bin/python3 -c 'import sys; assert sys.version_info >= (3, 9), sys.version'
"$SEQTOMETRY_BUILD_RSCRIPT" --vanilla -e 'cat(R.version.string, R.version$platform, R.home(), sep="\n")'
```

## Clone and prepare R

Keep the checkout clean so the application records the exact commit. The commands create a fresh build directory and put newly installed R packages beside the checkout.

```bash
mkdir -p "$HOME/Developer"
build_dir="$(mktemp -d "$HOME/Developer/seqtometry-build.XXXXXXXX")"
git clone --branch main --single-branch https://github.com/linuxfold/seqtometry.git "$build_dir/source"
cd "$build_dir/source"
revision="$(git rev-parse HEAD)"
test -z "$(git status --porcelain)"

export R_LIBS_USER="$build_dir/r-library"
mkdir -p "$R_LIBS_USER"
"$SEQTOMETRY_BUILD_RSCRIPT" --vanilla - <<'RSCRIPT'
options(repos = c(CRAN = "https://cloud.r-project.org"))
available <- function(pkgs) vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)
cran <- c("Matrix", "RSpectra", "RcppHNSW", "BiocManager")
bioc <- c("MatrixGenerics", "sparseMatrixStats")
missing <- cran[!available(cran)]
if (length(missing)) install.packages(missing, type = "binary")
missing <- bioc[!available(bioc)]
if (length(missing)) BiocManager::install(missing, type = "binary", ask = FALSE, update = FALSE)
stopifnot(all(available(c(cran, bioc))))
RSCRIPT
```

## Build and install

The script builds the locked Rust release, bundles the R runtime, runs its numerical checks, and applies an ad hoc macOS code signature. The resulting `dist/Seqtometry Studio.app` can run directly. These commands also install it in your Applications folder. If that name is taken, they create a separate directory for the new build.

```bash
./scripts/package_seqtometry_macos.sh
built_app="$build_dir/source/dist/Seqtometry Studio.app"
install_dir="$HOME/Applications"
mkdir -p "$install_dir"
app="$install_dir/Seqtometry Studio.app"
if [[ -e "$app" || -L "$app" ]]; then
    install_dir="$(mktemp -d "$install_dir/Seqtometry-$(git rev-parse --short HEAD).XXXXXXXX")"
    app="$install_dir/Seqtometry Studio.app"
fi
/usr/bin/ditto "$built_app" "$app"
```

## Verify the installed copy

```bash
studio="$app/Contents/MacOS/seqtometry-studio"
runtime="$app/Contents/Resources/R"
/usr/bin/codesign --verify --strict --verbose=2 "$app"
installed_revision="$(/usr/libexec/PlistBuddy -c 'Print :StudioSourceRevision' "$app/Contents/Info.plist")"
test "$installed_revision" = "$revision"
"$studio" --version
"$studio" agent schema | /usr/bin/python3 -c '
import json, sys
schema = json.load(sys.stdin)
assert schema["properties"]["api_version"]["const"] == 1
print("Agent API version 1 verified")
'
test -s "$runtime/studio-r-runtime.json"
"$runtime/bin/Rscript" --vanilla -e '
runtime <- normalizePath(commandArgs(TRUE)[1L])
stopifnot(normalizePath(R.home()) == runtime,
          identical(normalizePath(.libPaths()), file.path(runtime, "library")))
pkgs <- c("Matrix", "RSpectra", "RcppHNSW", "MatrixGenerics", "sparseMatrixStats")
stopifnot(all(vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)))
A <- Matrix::sparseMatrix(i = 1:3, j = 1:3, x = c(1, 3, 2))
stopifnot(length(MatrixGenerics::colSds(A)) == 3L, length(RSpectra::svds(A, 1)$d) == 1L)
cat("Bundled R verified in", runtime, "\n")
' "$runtime"
printf 'Application: %s\nExecutable: %s\nSource commit: %s\n' "$app" "$studio" "$installed_revision"
```

Open the verified application with `open "$app"`. Use the printed executable path for headless commands or an agent connection.
