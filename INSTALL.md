# Install Seqtometry Studio

## Give this prompt to your agent

```text
Install Seqtometry Studio for my operating system. Clone main from https://github.com/linuxfold/seqtometry.git into a new directory and follow INSTALL.md at that revision. Build the native desktop application for my platform. Preserve any existing installations. Verify the source revision, CLI version, agent interface, and desktop launch. Verify MAGIC if I need it. Report the application path, executable path, commit and verification results.
```

Choose your platform below. The desktop application, CLI and MCP server share one executable. Windows and Linux source builds use a local R installation for MAGIC. Scoring, manual gating, QC and normalization run in the native executable.

- [Windows x64](#windows-x64)
- [Linux](#linux)
- [macOS](#macos)

## Windows x64

Install Git for Windows, rustup, and x64 Rtools45. Rtools provides the GNU C++ compiler used by Windows R 4.6. Studio preserves input order for equal gene ranks to match the released Windows Seqtometry 1.2.0 package. The desktop plot uses a graphics driver that supports Direct3D 12 or Vulkan. [Rust installation](https://rust-lang.org/tools/install/) · [Rtools45](https://cran.r-project.org/bin/windows/Rtools/rtools45/rtools.html)

Run these commands in PowerShell. The setup script uses `RTOOLS45_HOME` or the standard `C:\rtools45` location. For a custom installation pass `-RtoolsHome 'D:\path\to\rtools45'` when loading the script.

```powershell
git clone --branch main --single-branch https://github.com/linuxfold/seqtometry.git
Set-Location seqtometry
rustup toolchain install stable-x86_64-pc-windows-gnu --profile minimal --component rust-mingw
if ($LASTEXITCODE -ne 0) { throw "Rust installation failed" }
. .\scripts\use_windows_rtools.ps1
cargo +stable-x86_64-pc-windows-gnu build --locked --release --target x86_64-pc-windows-gnu -p seqtometry-studio
if ($LASTEXITCODE -ne 0) { throw "Studio build failed" }
$studio = (Resolve-Path .\target\x86_64-pc-windows-gnu\release\seqtometry-studio.exe).Path
& $studio --version
& $studio agent schema
& $studio
```

Successful Windows CI runs provide a tested `seqtometry-studio-windows-x64` artifact. Extract it and run `seqtometry-studio.exe`. [Windows and Linux builds](https://github.com/linuxfold/seqtometry/actions/workflows/native-platforms.yml)

For MAGIC, install 64-bit R and its packages. In an R console, run:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("Matrix", "RSpectra", "RcppHNSW", "BiocManager"))
BiocManager::install(c("MatrixGenerics", "sparseMatrixStats"), ask = FALSE, update = FALSE)
file.path(R.home("bin"), "Rscript.exe")
```

If `Rscript.exe` is outside your PATH, set `SEQTOMETRY_RSCRIPT` to the full path printed above. Set it in your Windows **user environment variables** for launches from Explorer, or in PowerShell for the current session before launching Studio. [R for Windows](https://cran.r-project.org/bin/windows/base/) · [Bioconductor installation](https://bioconductor.org/install/)

## Linux

Use stable Rust and a C++ compiler. The desktop interface runs in an X11 or Wayland session with a working graphics driver. The file picker uses the desktop's XDG portal. On Ubuntu 24.04 or Debian 12, install the build dependencies and the portal backend for your desktop. For example:

```bash
sudo apt-get update
sudo apt-get install build-essential git pkg-config libwayland-dev libxkbcommon-dev libxcb-render0-dev libxcb-shape0-dev libxcb-xfixes0-dev libxi6 libxcursor1 libx11-xcb1 libxkbcommon-x11-0 libvulkan1 xdg-desktop-portal xdg-desktop-portal-gtk
git clone --branch main --single-branch https://github.com/linuxfold/seqtometry.git
cd seqtometry
cargo +stable build --locked --release -p seqtometry-studio
./target/release/seqtometry-studio --version
./target/release/seqtometry-studio agent schema
./target/release/seqtometry-studio
```

The headless CLI and MCP server can also run without a desktop session. For an Ubuntu 24.04 installation that uses MAGIC, install the distro's R packages:

```bash
sudo apt-get install r-base r-cran-matrix r-cran-rspectra r-cran-rcpphnsw r-bioc-matrixgenerics r-bioc-sparsematrixstats
```

You can select a specific R installation by setting `SEQTOMETRY_RSCRIPT` to its Rscript executable. To verify scoring, saved gates, the desktop renderer, and a full MAGIC preprocessing round trip, run `python3 scripts/check_native_studio.py ./target/release/seqtometry-studio --gui --magic` from a desktop session. The same check runs on Windows with `py -3` and the path to the `.exe`. [Rust installation](https://www.rust-lang.org/tools/install) · [Desktop framework dependencies](https://docs.rs/eframe/0.31.1/eframe/)

## macOS

### Check the build tools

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

### Clone and prepare R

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

### Build and install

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

### Verify the installed copy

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
