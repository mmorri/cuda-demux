#!/usr/bin/env bash
# Build every requested format from the same committed source tree.
set -euo pipefail
cd "$(dirname "$0")/.."
root=$PWD
format=${1:-all}
case "$format" in
    arch|aur|deb|debian|rpm|redhat|fedora|all) ;;
    *) echo "Usage: $0 [arch|deb|rpm|all]" >&2; exit 2 ;;
esac

commit=$(git rev-parse --verify HEAD)
description=$(git describe --tags --long --abbrev=12 --match 'v[0-9]*' "$commit")
if [[ ! $description =~ ^v([0-9]+\.[0-9]+\.[0-9]+)(-rc\.[0-9]+)?-([0-9]+)-(g[0-9a-f]+)$ ]]; then
    echo "Expected a vX.Y.Z or vX.Y.Z-rc.N tag, got $description" >&2
    exit 1
fi
version=${BASH_REMATCH[1]}${BASH_REMATCH[2]/-rc./~rc.}
if [[ ${BASH_REMATCH[3]} != 0 ]]; then
    version+="+git${BASH_REMATCH[3]}.${BASH_REMATCH[4]}"
fi
echo "Packaging $commit as $version (committed files only)"

mkdir -p packaging/dist
work=$(mktemp -d "$root/packaging/dist/.build.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
mkdir "$work/out"
archive="$work/cuda-demux-$version.tar.gz"
git archive --format=tar.gz --prefix="cuda-demux-$version/" "$commit" > "$archive"
tar -xzf "$archive" -C "$work"
src="$work/cuda-demux-$version"
license=MIT
if grep -Fxq 'SPDX-License-Identifier: LicenseRef-MITNC-1.0' "$src/LICENSE"; then
    license=LicenseRef-MITNC-1.0
fi

# Only collect regular, nonempty files from this invocation.
collect() {
    local file
    for file in "$@"; do
        if [[ ! -f $file || ! -s $file || -L $file ]]; then
            echo "Missing or invalid package: $file" >&2
            exit 1
        fi
        cp -- "$file" "$work/out/"
    done
}

build_arch() (
    mkdir "$work/arch"
    cd "$work/arch"
    # makepkg disallows ~ in pkgver. The archive still uses the original prefix.
    arch_version=${version/\~rc./rc}
    digest=$(sha256sum < "$archive")
    sed -e "s/^pkgver=.*/pkgver=$arch_version/" \
        -e "/^case .*pkgver/,/^esac/c license=('$license')" \
        -e "s|^source=.*|source=('${archive##*/}')|" \
        -e "s/^sha256sums=.*/sha256sums=('${digest%% *}')/" \
        -e "s/^_srcdir=.*/_srcdir=cuda-demux-$version/" \
        "$src/packaging/arch/PKGBUILD" > PKGBUILD
    cp "$archive" .
    PKGDEST="$PWD" SRCDEST="$PWD" makepkg -sf --noconfirm
    collect "cuda-demux-$arch_version-"*.pkg.tar*
)

build_deb() (
    cd "$src"
    cp -r packaging/debian debian
    {
        printf 'cuda-demux (%s-1) unstable; urgency=medium\n\n' "$version"
        printf '  * Local build of commit %s.\n\n' "$commit"
        printf ' -- CUDA-Demux Team <noreply@github.com>  %s\n\n' "$(date -Ru)"
        cat packaging/debian/changelog
    } > debian/changelog
    dpkg-buildpackage -us -uc -b
    collect "$work/cuda-demux_${version}-1_"*.deb
)

build_rpm() (
    top="$work/rpmbuild"
    mkdir -p "$top"/{BUILD,BUILDROOT,RPMS,SOURCES,SPECS,SRPMS}
    cp "$archive" "$top/SOURCES/"
    sed -e "s/^Version:.*/Version:        $version/" \
        -e "s/^License:.*/License:        $license/" \
        "$src/packaging/rpm/cuda-demux.spec" > "$top/SPECS/cuda-demux.spec"
    rpmbuild --define "_topdir $top" -ba "$top/SPECS/cuda-demux.spec"
    collect "$top/RPMS/"*/"cuda-demux-$version-"*.rpm \
            "$top/SRPMS/cuda-demux-$version-"*.src.rpm
)

case "$format" in
    arch|aur) build_arch ;;
    deb|debian) build_deb ;;
    rpm|redhat|fedora) build_rpm ;;
    all) build_arch; build_deb; build_rpm ;;
esac

output="$root/packaging/dist/$version-${work##*.}"
mv -T "$work/out" "$output"
echo "Packages built in $output"
