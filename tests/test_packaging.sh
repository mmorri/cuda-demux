#!/usr/bin/env bash
# Exercise the real wrapper with a throwaway Git history and fake native builders.
set -euo pipefail
cd "$(dirname "$0")/.."
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
export HOME="$tmp/home" PATH="$tmp/bin:$PATH"
mkdir -p "$HOME/rpmbuild/RPMS/x86_64" "$tmp/bin" "$tmp/repo"
mkdir "$tmp/repo/packaging"
cp -r packaging/{arch,debian,rpm,build-packages.sh} "$tmp/repo/packaging/"
cd "$tmp/repo"
git init -q
git config user.name 'Packaging Test'
git config user.email 'test@example.invalid'
echo 'SPDX-License-Identifier: LicenseRef-MITNC-1.0' > LICENSE
git add LICENSE packaging
git commit -qm fixture
git tag v2.3.4
echo stale > "$HOME/rpmbuild/RPMS/x86_64/cuda-demux-0.0.1-1.x86_64.rpm"

cat > "$tmp/bin/builder" <<'BUILDER'
#!/usr/bin/env bash
set -euo pipefail
case "${MODE:-}" in
    fail) exit 23 ;;
    missing) exit 0 ;;
esac
case "${0##*/}" in
    makepkg)
        source ./PKGBUILD
        [[ $pkgver == "${EXPECTED/\~rc./rc}" && ${license[0]} == LicenseRef-MITNC-1.0 ]]
        [[ $_srcdir == "cuda-demux-$EXPECTED" ]]
        echo "${sha256sums[0]}  ${source[0]}" | sha256sum -c -
        tar -tzf "${source[0]}" | grep -Fx "cuda-demux-$EXPECTED/LICENSE"
        echo package > "$PKGDEST/cuda-demux-$pkgver-1-x86_64.pkg.tar.zst"
        ;;
    dpkg-buildpackage)
        head -1 debian/changelog | grep -F "($EXPECTED-1)"
        [[ -f LICENSE && ! -e .git && ! -e debian/compat ]]
        echo package > "../cuda-demux_${EXPECTED}-1_amd64.deb"
        ;;
    rpmbuild)
        [[ ${MODE:-} != fail_rpm ]] || exit 23
        top=${2#_topdir }
        grep -Fx "Version:        $EXPECTED" "$4"
        grep -Fx 'License:        LicenseRef-MITNC-1.0' "$4"
        mkdir -p "$top/RPMS/x86_64"
        echo package > "$top/RPMS/x86_64/cuda-demux-$EXPECTED-1.x86_64.rpm"
        echo package > "$top/SRPMS/cuda-demux-$EXPECTED-1.src.rpm"
        ;;
esac
BUILDER
chmod +x "$tmp/bin/builder"
for tool in rpmbuild dpkg-buildpackage makepkg; do
    ln -s builder "$tmp/bin/$tool"
done

export EXPECTED=2.3.4
for format in rpm deb arch all; do
    for mode in fail missing fail_rpm; do
        if [[ $mode == fail_rpm && $format != all ]]; then continue; fi
        if MODE=$mode packaging/build-packages.sh "$format" > "$tmp/log" 2>&1; then
            echo "Unexpected success for $format ($mode)" >&2
            exit 1
        fi
        [[ -z $(ls -A packaging/dist) ]]
    done
done

check_success() {
    packaging/build-packages.sh all
    local outputs=(packaging/dist/"$EXPECTED"-*/*)
    [[ ${#outputs[@]} == 4 ]]
    for file in "${outputs[@]}"; do
        grep -Fxq package "$file"
    done
}
check_success
git commit -qm snapshot --allow-empty
EXPECTED="2.3.4+git1.g$(git rev-parse --short=12 HEAD)"
check_success
git tag v2.4.0-rc.1
EXPECTED=2.4.0~rc.1
check_success
echo 'Packaging regression checks passed'
