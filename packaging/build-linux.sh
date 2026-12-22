#!/usr/bin/env bash
# .deb, .rpm y .AppImage en dist/; los dos últimos salen del contenido del .deb.
# Necesita lo de build-deb.sh, rpmbuild y la variable APPIMAGETOOL.
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT=$PWD
: "${APPIMAGETOOL:?ruta a appimagetool}"
rm -rf dist
packaging/build-deb.sh

VERSION=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
dpkg-deb -x dist/*.deb "$WORK/AppDir"

cat > "$WORK/genotools.spec" <<SPEC
Name: genotools
Version: ${VERSION/-/\~}
Release: 1
Summary: Sequence analysis and molecular cloning
License: GPL-3.0-or-later
URL: https://github.com/ykantguillecode/GenoTools
# Se cargan con dlopen: rpmbuild no las detecta.
Recommends: xdg-desktop-portal libwayland-client libxkbcommon libxkbcommon-x11 libX11 vulkan-loader mesa-libGL

%global debug_package %{nil}
%global __os_install_post %{nil}

%description
Desktop application to analyse and clone DNA, RNA and protein sequences.

%install
cp -a $WORK/AppDir/. %{buildroot}/

%files
/usr/bin/genotools
/usr/share/applications/genotools.desktop
/usr/share/icons/hicolor/256x256/apps/genotools.png
/usr/share/icons/hicolor/scalable/apps/genotools.svg
/usr/share/doc/genotools
SPEC
rpmbuild -bb --define "_topdir $WORK/rpm" --define "_rpmdir $ROOT/dist" \
    --define "_rpmfilename %{NAME}-%{VERSION}-%{RELEASE}.%{ARCH}.rpm" "$WORK/genotools.spec"

# shortcut: el AppImage no incluye bibliotecas (usa las del sistema); linuxdeploy si falla en alguna distro.
ln -s usr/bin/genotools "$WORK/AppDir/AppRun"
cp packaging/genotools.desktop assets/logo/genotools-256.png "$WORK/AppDir/"
mv "$WORK/AppDir/genotools-256.png" "$WORK/AppDir/genotools.png"
ARCH=x86_64 "$APPIMAGETOOL" --appimage-extract-and-run "$WORK/AppDir" "dist/GenoTools-$VERSION-x86_64.AppImage"
ls -l dist
