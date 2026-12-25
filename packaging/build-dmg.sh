#!/usr/bin/env bash
# .dmg universal (arrastrar a Applications) en dist/. Solo en macOS.
set -euo pipefail

cd "$(dirname "$0")/.."
VERSION=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
APP=$WORK/dmg/Salas.app

for target in aarch64-apple-darwin x86_64-apple-darwin; do
    cargo build --release --locked -p salas --target "$target"
done

mkdir -p "$APP/Contents/MacOS" "$APP/Contents/Resources" "$WORK/icon.iconset" dist
lipo -create -output "$APP/Contents/MacOS/salas" \
    target/{aarch64,x86_64}-apple-darwin/release/salas

for size in 16 32 128 256; do
    sips -z $size $size assets/logo/salas-256.png --out "$WORK/icon.iconset/icon_${size}x$size.png" >/dev/null
done
cp "$WORK/icon.iconset/icon_32x32.png" "$WORK/icon.iconset/icon_16x16@2x.png"
cp "$WORK/icon.iconset/icon_256x256.png" "$WORK/icon.iconset/icon_128x128@2x.png"
iconutil -c icns "$WORK/icon.iconset" -o "$APP/Contents/Resources/salas.icns"

cat > "$APP/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key><string>Salas</string>
    <key>CFBundleDisplayName</key><string>Salas</string>
    <key>CFBundleIdentifier</key><string>io.github.ykantguillecode.salas</string>
    <key>CFBundleExecutable</key><string>salas</string>
    <key>CFBundleIconFile</key><string>salas</string>
    <key>CFBundlePackageType</key><string>APPL</string>
    <key>CFBundleShortVersionString</key><string>${VERSION%%-*}</string>
    <key>CFBundleVersion</key><string>${VERSION%%-*}</string>
    <key>NSHighResolutionCapable</key><true/>
</dict>
</plist>
PLIST

# shortcut: firma ad hoc sin notarizar (Gatekeeper avisa); firmar de verdad si hay cuenta de Apple Developer.
codesign --force --deep --sign - "$APP"
ln -s /Applications "$WORK/dmg/Applications"
hdiutil create -volname Salas -srcfolder "$WORK/dmg" -ov -format UDZO "dist/Salas-$VERSION-universal.dmg"
