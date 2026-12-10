# Seqtometry Studio

A standalone desktop app for scoring gene signatures and gating single cells in expression data. Start with raw 10x counts, a cell-by-gene CSV or TSV, or a saved Studio project. The desktop app, command line and MCP server use the same scoring engine.

## Watch Seqtometry In Depth

https://github.com/user-attachments/assets/c085edbb-8384-4463-b647-671a59b704d7

A 2-minute, 55-second narrated walkthrough of quality control, imputation, signature scoring, and sequential gating.

## Install with your agent

Copy this prompt into an agent that can install software on your computer.

> Install the latest stable Seqtometry Studio release from https://github.com/linuxfold/seqtometry/releases/latest for my operating system and CPU. Use the prebuilt download and the installation guide at https://github.com/linuxfold/seqtometry/blob/main/INSTALL.md. Verify the archive and the release’s test script against SHA256SUMS before using either. Install in my user account, preserve any existing versions, and test the installed copy: check its version and agent schema, score the example cells, save and reopen a gate, and verify its members. Run the desktop check if a display is available. Tell me the installed path, version, and which checks passed.

Version 0.1.0 has downloads for **macOS on Apple Silicon**, **Windows x64**, and **Linux x64 and ARM64**. The same executable runs the desktop app, CLI, and agent interface. For manual installation, follow the [Windows](#windows-x64) or [Linux](#linux-x64-or-arm64) steps below. [Latest release](https://github.com/linuxfold/seqtometry/releases/latest) · [Installation guide](INSTALL.md) · [Desktop workflows](crates/seqtometry-studio/README.md) · [Agent and MCP interface](crates/seqtometry-studio/AGENT_API.md)

## Install on Windows or Linux

### Windows x64

1. Check **Settings → System → About → System type** for an x64-based processor. Download the [Windows ZIP](https://github.com/linuxfold/seqtometry/releases/download/v0.1.0/seqtometry-studio-0.1.0-windows-x86_64.zip), [SHA256SUMS](https://github.com/linuxfold/seqtometry/releases/download/v0.1.0/SHA256SUMS), and [verification script](https://github.com/linuxfold/seqtometry/releases/download/v0.1.0/check_native_studio.py) into the same new folder.
2. Open PowerShell in that folder and run this block. It verifies both files and installs Studio under your user account. If this version is already installed, it keeps the existing copy.

```powershell
$ErrorActionPreference = 'Stop'
$archive = 'seqtometry-studio-0.1.0-windows-x86_64.zip'
$sums = Get-Content -LiteralPath 'SHA256SUMS'
foreach ($name in @($archive, 'check_native_studio.py')) {
    $hash = (Get-FileHash -Algorithm SHA256 -LiteralPath $name).Hash
    if ($sums -notcontains "$hash  $name") { throw "Checksum mismatch for $name" }
}
$dest = Join-Path $env:LOCALAPPDATA 'Programs\Seqtometry Studio\0.1.0'
if (!(Test-Path -LiteralPath $dest)) {
    Expand-Archive -LiteralPath $archive -DestinationPath $dest
}
$studio = Join-Path $dest 'seqtometry-studio.exe'
& $studio --version
& $studio agent schema
py -3 .\check_native_studio.py "$studio" --gui
```

The test uses Python 3. If your Python command is `python`, use it in place of `py -3`. On a headless machine, omit `--gui`. After the checks pass, run `& $studio` in the same PowerShell window or open `seqtometry-studio.exe` in Explorer.

### Linux x64 or ARM64

1. Run `uname -m` to choose the [x86_64 archive](https://github.com/linuxfold/seqtometry/releases/download/v0.1.0/seqtometry-studio-0.1.0-linux-x86_64.tar.gz) or [aarch64 archive](https://github.com/linuxfold/seqtometry/releases/download/v0.1.0/seqtometry-studio-0.1.0-linux-aarch64.tar.gz). Download it and [SHA256SUMS](https://github.com/linuxfold/seqtometry/releases/download/v0.1.0/SHA256SUMS) into the same new folder. Both builds require glibc 2.35 or later. Check with `getconf GNU_LIBC_VERSION`.
2. Open a terminal in that folder and run this block. The verified archive includes the Python 3 verification script. The block uses a version-specific install directory and keeps an existing copy.

```bash
(
  set -eu
  archive="seqtometry-studio-0.1.0-linux-$(uname -m).tar.gz"
  actual=$(sha256sum "$archive")
  grep -Fqx -- "$actual" SHA256SUMS || { echo "Checksum mismatch for $archive" >&2; exit 1; }
  dest="$HOME/.local/opt/seqtometry-studio/0.1.0"
  if [ ! -e "$dest" ]; then
    mkdir -p "$dest"
    tar -xzf "$archive" --strip-components=1 -C "$dest"
  fi
  "$dest/seqtometry-studio" --version
  "$dest/seqtometry-studio" agent schema
  python3 "$dest/check_native_studio.py" "$dest/seqtometry-studio" --gui
)
```

Launch the desktop with `"$HOME/.local/opt/seqtometry-studio/0.1.0/seqtometry-studio"`. On a headless system, omit `--gui` from the check. The CLI and agent interface work without a display.

On both platforms, a successful check verifies six scores and confirms that the reopened gate contains cells `003, 004, 005, 006`. For optional MAGIC preprocessing, install the platform’s R dependencies and add `--magic` to the check. [Windows MAGIC setup](INSTALL.md#magic-on-windows) · [Linux MAGIC setup](INSTALL.md#magic-on-linux)

## Work with a sample

1. Use **File → Open samples…** for prepared matrices and projects, or **File → Open 10x folder…** to configure QC, normalization and MAGIC. **Help → Open example cells** opens a sample immediately.
2. Select signatures on the graph axes. Draw a gate, name it, and select it in the sample tree to analyze its cells. The tree reports cell counts and the percentage of the immediate parent.
3. Choose **3D** beside the population name to rotate three signature scores. Draw a rectangle or polygon directly on the cloud, optionally limit its depth, then name and save the gate. Switch back to **2D** to see the original axes. Save a self-contained `.seqstudio` project to return to the population later or share it with an agent.

The included signature bank carries its own source and licensing information. [Data and software notices](crates/seqtometry-studio/assets/NOTICE.txt)
