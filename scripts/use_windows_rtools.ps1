# Dot-source this script before compiling Studio on Windows x64.
param([string]$RtoolsHome = $env:RTOOLS45_HOME)

if (!$RtoolsHome) { $RtoolsHome = 'C:\rtools45' }
$compilerDir = Join-Path $RtoolsHome 'x86_64-w64-mingw32.static.posix\bin'
$env:CXX_x86_64_pc_windows_gnu = (Get-Item (Join-Path $compilerDir 'g++.exe') -ErrorAction Stop).FullName
$env:CC_x86_64_pc_windows_gnu = (Get-Item (Join-Path $compilerDir 'gcc.exe') -ErrorAction Stop).FullName
$env:AR_x86_64_pc_windows_gnu = (Get-Item (Join-Path $compilerDir 'ar.exe') -ErrorAction Stop).FullName
$env:CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER = $env:CC_x86_64_pc_windows_gnu
$env:CARGO_TARGET_X86_64_PC_WINDOWS_GNU_RUSTFLAGS = '-C target-feature=+crt-static'
$env:PATH = "$compilerDir;$env:PATH"
& $env:CXX_x86_64_pc_windows_gnu --version
