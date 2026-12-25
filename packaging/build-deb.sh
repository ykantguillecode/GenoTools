#!/usr/bin/env bash
# Empaqueta Salas como .deb en dist/. Uso: packaging/build-deb.sh [--no-build]
# Necesita: cargo, dpkg-deb, dpkg-shlibdeps (dpkg-dev), fakeroot, gzip.
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT=$PWD
VERSION=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
DEB_VERSION=${VERSION/-/\~}          # 1.0.0-beta.1 -> 1.0.0~beta.1 (ordena antes que 1.0.0)
ARCH=$(dpkg --print-architecture)
PKG=salas
STAGE=$ROOT/dist/stage
OUT=$ROOT/dist/${PKG}_${DEB_VERSION}_${ARCH}.deb

if [[ ${1:-} != --no-build ]]; then
    # shortcut: -j2 fijo por la poca RAM de la máquina de desarrollo; subirlo en un runner de CI.
    nice cargo build --release --locked -p salas -j2
fi
BIN=$ROOT/target/release/salas
[[ -x $BIN ]] || { echo "falta $BIN" >&2; exit 1; }

rm -rf "$STAGE"
install -Dm755 "$BIN" "$STAGE/usr/bin/salas"
strip --strip-unneeded "$STAGE/usr/bin/salas"
install -Dm644 packaging/salas.desktop "$STAGE/usr/share/applications/salas.desktop"
install -Dm644 assets/logo/salas-256.png "$STAGE/usr/share/icons/hicolor/256x256/apps/salas.png"
install -Dm644 assets/logo/salas.svg "$STAGE/usr/share/icons/hicolor/scalable/apps/salas.svg"
DOC=$STAGE/usr/share/doc/$PKG
install -Dm644 README.md "$DOC/README.md"

cat > "$DOC/copyright" <<COPY
Format: https://www.debian.org/doc/packaging-manuals/copyright-format/1.0/
Upstream-Name: Salas
Source: https://github.com/ykantguillecode/Salas

Files: *
Copyright: Salas contributors
License: GPL-3+

Files: crates/salas-ui/assets/fonts/*
Copyright: The Inter Project Authors
License: OFL-1.1
 SIL Open Font License, Version 1.1: https://openfontlicense.org

License: GPL-3+
 This program is free software: you can redistribute it and/or modify it under
 the terms of the GNU General Public License as published by the Free Software
 Foundation, either version 3 of the License, or (at your option) any later
 version.
 .
 This program is distributed in the hope that it will be useful, but WITHOUT
 ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.
 .
 On Debian systems, the complete text of the GNU General Public License
 version 3 can be found in /usr/share/common-licenses/GPL-3.
COPY

{
    echo "$PKG ($DEB_VERSION) unstable; urgency=low"
    echo
    echo "  * Versión $VERSION."
    echo
    echo " -- ykantguillecode <ykantguillecode@users.noreply.github.com>  $(date -R)"
} | gzip -9n > "$DOC/changelog.gz"

# Dependencias de las bibliotecas enlazadas (dpkg-shlibdeps exige un debian/control en el directorio actual).
TMPD=$(mktemp -d)
trap 'rm -rf "$TMPD"' EXIT
mkdir "$TMPD/debian"
printf 'Source: %s\n\nPackage: %s\nArchitecture: %s\n' "$PKG" "$PKG" "$ARCH" > "$TMPD/debian/control"
SHLIBS=$(cd "$TMPD" && dpkg-shlibdeps -O -e"$STAGE/usr/bin/salas" | sed -n 's/^shlibs:Depends=//p')
[[ -n $SHLIBS ]] || { echo "dpkg-shlibdeps no devolvió dependencias" >&2; exit 1; }

SIZE=$(du -sk "$STAGE" | cut -f1)
mkdir -p "$STAGE/DEBIAN"
cat > "$STAGE/DEBIAN/control" <<CTRL
Package: $PKG
Version: $DEB_VERSION
Section: science
Priority: optional
Architecture: $ARCH
Installed-Size: $SIZE
Maintainer: ykantguillecode <ykantguillecode@users.noreply.github.com>
Depends: $SHLIBS
Conflicts: genotools
Replaces: genotools
Provides: genotools
Recommends: xdg-desktop-portal, libwayland-client0, libxkbcommon0, libx11-6, libvulkan1 | libgl1
Homepage: https://github.com/ykantguillecode/Salas
Description: sequence analysis and cloning
 Desktop application to analyse and clone DNA, RNA and protein sequences:
 maps, restriction digests and gels, cloning workflows, PCR and primers,
 folding, Sanger/FASTQ analysis, alignments and CRISPR guides. The interface is
 available in Spanish and English. Parity with SnapGene is partial.
CTRL

find "$STAGE" -type d -exec chmod 755 {} +
find "$STAGE/usr/share" -type f -exec chmod 644 {} +
mkdir -p "$ROOT/dist"
fakeroot dpkg-deb --build "$STAGE" "$OUT" >/dev/null
rm -rf "$STAGE"
echo "$OUT"
dpkg-deb --info "$OUT" | sed -n '1,20p'
