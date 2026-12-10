#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
cd "$root"
export PATH="$HOME/.cargo/bin:$PATH"
cargo build --release --locked -p seqtometry-studio --bin seqtometry-studio
bundle="$root/dist/Seqtometry Studio.app"
mkdir -p "$bundle/Contents/MacOS" "$bundle/Contents/Resources"
install -m 755 "${CARGO_TARGET_DIR:-$root/target}/release/seqtometry-studio" "$bundle/Contents/MacOS/seqtometry-studio"
install -m 644 crates/seqtometry-studio/assets/Studio.icns crates/seqtometry-studio/assets/NOTICE.txt "$bundle/Contents/Resources/"
/usr/bin/python3 scripts/bundle_seqtometry_runtime.py "$bundle/Contents/Resources/R"
cat > "$bundle/Contents/Info.plist" <<'PLIST'
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleName</key><string>Seqtometry Studio</string>
<key>CFBundleDisplayName</key><string>Seqtometry Studio</string>
<key>CFBundleIdentifier</key><string>io.github.linuxfold.seqtometry-studio</string>
<key>CFBundleExecutable</key><string>seqtometry-studio</string>
<key>CFBundlePackageType</key><string>APPL</string>
<key>CFBundleIconFile</key><string>Studio.icns</string>
<key>CFBundleVersion</key><string>1</string>
<key>CFBundleShortVersionString</key><string>0.1.0</string>
<key>NSHighResolutionCapable</key><true/>
</dict></plist>
PLIST
revision="$(git rev-parse HEAD)"
if [[ -n "$(git status --porcelain)" ]]; then revision="$revision-dirty"; fi
plutil -insert StudioSourceRevision -string "$revision" "$bundle/Contents/Info.plist"
codesign --force --sign - "$bundle"
codesign --verify --strict "$bundle"
ln -sfn "Seqtometry Studio.app/Contents/MacOS/seqtometry-studio" "$root/dist/seqtometry-studio"
printf '%s\n' "$bundle"
