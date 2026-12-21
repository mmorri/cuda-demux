# Building CUDA-Demux packages

Run the wrapper from the repository root on a machine with the matching
distribution's build tools. It uses the source and packaging recipes committed
at HEAD. Commit any changes you want to include before running it.

```bash
./packaging/build-packages.sh deb   # dpkg-buildpackage and debhelper
./packaging/build-packages.sh rpm   # rpmbuild
./packaging/build-packages.sh arch  # makepkg
```

Use `all` only on a host with all three toolchains. A successful run prints a
new directory under `packaging/dist/`. Use the exact binary package path from
that directory with `apt install`, `dnf install`, or `pacman -U`. The RPM build
also produces a source RPM. A failed run exits with an error and publishes no
output directory, even if an earlier format succeeded.

## Version and license

The wrapper needs a reachable Git tag. Fetch the tag history if the clone is
shallow. A tag such as `v1.2.1` produces version `1.2.1`. Later commits add a
suffix such as `+git3.g0123456789ab` to identify the source revision. Release
candidates use tags such as `v1.3.0-rc.1`, packaged as `1.3.0~rc.1` on Debian
and RPM or `1.3.0rc1` on Arch.

The standalone Arch and RPM recipes target the tagged v1.2.1 release. The
wrapper generates local metadata from the selected commit, including its
license. The original MIT releases through v1.2.1 retain their license.
Newer sources with the MITNC-1.0 identifier use `LicenseRef-MITNC-1.0`.
Debian installs the license under `/usr/share/doc/cuda-demux/copyright`.
Arch and RPM install it under `/usr/share/licenses/cuda-demux/`.

## Release checks

The build workflow runs on branch pushes, pull requests and `v*` tags. The
release workflow validates the tag, tests the stripped build, and verifies
the package versions before uploading the named Debian and RPM files and
`checksums.sha256`. To verify downloaded assets, put all three files in one
directory and run `sha256sum -c checksums.sha256`.

Run `bash tests/test_packaging.sh` to check the wrapper with simulated builders
without installing a distribution toolchain.

## Dependencies

### Runtime Dependencies
- Optional BAM splitting uses Python 3 and pysam. Select a virtual environment with `CUDA_DEMUX_PYTHON`.
- CUDA runtime libraries (11.0+)
- zlib
- OpenMP runtime

### Build Dependencies
- CMake (>= 3.16)
- C++17 compatible compiler
- CUDA Toolkit
- zlib development headers
- OpenMP development files

## Troubleshooting

### CUDA Not Found
Ensure CUDA is properly installed and `nvcc` is in your PATH:
```bash
export PATH=/usr/local/cuda/bin:$PATH
export LD_LIBRARY_PATH=/usr/local/cuda/lib64:$LD_LIBRARY_PATH
```

### Missing Dependencies
Install required development packages:

**Arch Linux:**
```bash
sudo pacman -S cuda zlib gcc openmp cmake
```

**Debian/Ubuntu:**
```bash
sudo apt install cuda-toolkit-11-0 zlib1g-dev libomp-dev cmake build-essential
```

**Fedora/RHEL:**
```bash
sudo dnf install cuda-toolkit zlib-devel libomp-devel cmake gcc-c++
```

## Testing Installation

After installation, test cuda-demux:

```bash
cuda-demux --help
```

## Uninstalling

**Arch Linux:**
```bash
sudo pacman -R cuda-demux
```

**Debian/Ubuntu:**
```bash
sudo apt remove cuda-demux
```

**Fedora/RHEL:**
```bash
sudo dnf remove cuda-demux
```
