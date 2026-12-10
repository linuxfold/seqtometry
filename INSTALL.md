# Install Seqtometry Studio

## Install a published build

Copy the [agent prompt in the README](README.md#install-with-your-agent), or follow the steps below. All release downloads are public. The desktop, CLI and agent interface are in the same archive. [Latest stable release](https://github.com/linuxfold/seqtometry/releases/latest)

### Choose the archive

Open the latest stable release and keep its tag for every download. If the tag is `v0.1.0`, the archive names below use `0.1.0` as the version. Use the CPU architecture of the machine that will run Studio. On macOS, **About This Mac** shows the chip even when a terminal is running under Rosetta. On Linux, run `uname -m`. On Windows, check **Settings → System → About → System type**.

| Platform and CPU | Release archive suffix | Installed executable |
| --- | --- | --- |
| macOS 11+, Apple Silicon | `-macos-arm64.zip` | `Seqtometry Studio.app/Contents/MacOS/seqtometry-studio` |
| Windows, Intel or AMD x64 | `-windows-x86_64.zip` | `seqtometry-studio.exe` |
| Linux, Intel or AMD x64 | `-linux-x86_64.tar.gz` | `seqtometry-studio/seqtometry-studio` |
| Linux, 64-bit ARM | `-linux-aarch64.tar.gz` | `seqtometry-studio/seqtometry-studio` |

The Linux archives target glibc 2.35 or later, as supplied by Ubuntu 22.04 and Debian 12. The desktop needs an X11 or Wayland session and a graphics driver. Check the libc version with `getconf GNU_LIBC_VERSION`.

Intel Mac builds of 0.1.0 differed from the R reference on tied gene expression. The macOS download supports Apple Silicon only.

### Verify and install

1. Download the matching archive, `check_native_studio.py`, and `SHA256SUMS` from the **same release**. Compute the SHA-256 of both the archive and the script. Compare each full hash with the line for its exact filename in `SHA256SUMS`. On macOS use `shasum -a 256 FILE`, on Linux use `sha256sum FILE`, and in PowerShell use `Get-FileHash -Algorithm SHA256 -LiteralPath FILE`. If either hash differs, stop before extraction or execution.
2. Extract to a new, version-specific location in your account. On macOS, use Archive Utility or `ditto -x -k ARCHIVE DESTINATION` to preserve the app bundle, then place the app in a versioned folder under `~/Applications`. On Windows, use **Extract All** or `Expand-Archive` to install under `%LOCALAPPDATA%\Programs\Seqtometry Studio\VERSION`. On Linux, use `tar -xzf ARCHIVE -C DESTINATION` in a versioned directory under `~/.local/opt`. Keep the extracted files together.
3. Run the installed executable with `--version` and check that its version matches the release. Run `agent schema` and check that the JSON contains `properties.api_version.const` equal to `1` for Studio 0.1.0.
4. Run the downloaded verification script with Python 3 and the **absolute path to the installed executable**. In a desktop session, include `--gui` to render and check a screenshot. On a headless machine, omit that flag and report that desktop rendering was skipped.

```sh
python3 check_native_studio.py "/absolute/path/to/seqtometry-studio" --gui
```

```powershell
py -3 check_native_studio.py "C:\path\to\seqtometry-studio.exe" --gui
```

The check uses temporary data. It scores six cells, creates an interval gate, reopens the saved project, and verifies that the selected barcodes are `003, 004, 005, 006`. It exits with an error if verification fails. To test MAGIC too, add `--magic`. The macOS app bundles R. For Windows and Linux, install R and the [Windows](#windows-x64) or [Linux](#linux) MAGIC dependencies below first. Ordinary scoring, gating, QC and normalization run in the executable.

The macOS 0.1.0 app is ad hoc signed and has not been notarized. If macOS requests approval after your first launch, review the alert in **System Settings → Privacy & Security**. For a restricted machine, follow the local software approval process.

## Build from source

For a source build, use the platform instructions below. To reproduce a published release, substitute its tag for `main` in the clone command.

### Windows x64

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

#### MAGIC on Windows

For MAGIC, install 64-bit R and its packages. In an R console, run:

```r
options(repos = c(CRAN = "https://cloud.r-project.org"))
install.packages(c("Matrix", "RSpectra", "RcppHNSW", "BiocManager"))
BiocManager::install(c("MatrixGenerics", "sparseMatrixStats"), ask = FALSE, update = FALSE)
file.path(R.home("bin"), "Rscript.exe")
```

If `Rscript.exe` is outside your PATH, set `SEQTOMETRY_RSCRIPT` to the full path printed above. Set it in your Windows **user environment variables** for launches from Explorer, or in PowerShell for the current session before launching Studio. [R for Windows](https://cran.r-project.org/bin/windows/base/) · [Bioconductor installation](https://bioconductor.org/install/)

### Linux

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

The headless CLI and MCP server can also run without a desktop session.

#### MAGIC on Linux

For an Ubuntu 24.04 installation that uses MAGIC, install the distro's R packages.

```bash
sudo apt-get install r-base r-cran-matrix r-cran-rspectra r-cran-rcpphnsw r-bioc-matrixgenerics r-bioc-sparsematrixstats
```

You can select a specific R installation by setting `SEQTOMETRY_RSCRIPT` to its Rscript executable. To verify scoring, saved gates, the desktop renderer, and a full MAGIC preprocessing round trip, run `python3 scripts/check_native_studio.py ./target/release/seqtometry-studio --gui --magic` from a desktop session. The same check runs on Windows with `py -3` and the path to the `.exe`. [Rust installation](https://www.rust-lang.org/tools/install) · [Desktop framework dependencies](https://docs.rs/eframe/0.31.1/eframe/)

### macOS

#### Check the build tools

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

#### Clone and prepare R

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

#### Build and install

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

#### Verify the installed copy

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
