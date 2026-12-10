# Dot-source this script before compiling Studio on Windows x64.
param([string]$RtoolsHome = $env:RTOOLS45_HOME)

if (!$RtoolsHome) { $RtoolsHome = 'C:\rtools45' }
$compilerDir = Join-Path $RtoolsHome 'x86_64-w64-mingw32.static.posix\bin'
$env:CXX_x86_64_pc_windows_gnu = (Get-Item (Join-Path $compilerDir 'g++.exe') -ErrorAction Stop).FullName
$env:CC_x86_64_pc_windows_gnu = (Get-Item (Join-Path $compilerDir 'gcc.exe') -ErrorAction Stop).FullName
$env:AR_x86_64_pc_windows_gnu = (Get-Item (Join-Path $compilerDir 'ar.exe') -ErrorAction Stop).FullName
# Compile the scoring object with R's C++ compiler. Link Rust with the matching
# startup objects and unwind libraries distributed in its rust-mingw component.
$rustRoot = rustc +stable-x86_64-pc-windows-gnu --print sysroot
if ($LASTEXITCODE -ne 0) { throw "Install stable-x86_64-pc-windows-gnu with the rust-mingw component first" }
$rustBin = Join-Path $rustRoot 'lib\rustlib\x86_64-pc-windows-gnu\bin\self-contained'
$env:CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER = (Get-Item (Join-Path $rustBin 'x86_64-w64-mingw32-gcc.exe') -ErrorAction Stop).FullName
$env:CARGO_TARGET_X86_64_PC_WINDOWS_GNU_RUSTFLAGS = '-C link-self-contained=yes -C target-feature=+crt-static'
& $env:CXX_x86_64_pc_windows_gnu --version
