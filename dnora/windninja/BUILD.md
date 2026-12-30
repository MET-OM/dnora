# Build WindNinja for DNORA on Linux

This tutorial describes a headless, x86-64 Ubuntu 22.04 build of WindNinja
4.0 with OpenFOAM Foundation 11, and packages it as an AppImage. The steps
follow the workspace packaging recipe used for the DNORA examples; they are
not an official WindNinja distribution. They require a network connection,
several GB of disk space, a C++ toolchain, and permission to install packages.
Run the shell commands in order in the **same Bash session**; stop on errors.
Other distributions, architectures, and OpenFOAM versions require adaptation.

DNORA does not bundle WindNinja. Mass-conservation runs need a CLI build;
momentum runs additionally need OpenFOAM and WindNinja's OpenFOAM utilities.
The extended options in DNORA require a separate WindNinja source revision
containing those changes; setting `variant="extended"` does not add them.

## 1. Get the source and dependencies

Set a build workspace outside the DNORA checkout. The standard example below
uses the source revision used by the workspace recipe:

```bash
export WN_WORK="$HOME/windninja-dnora-build"
mkdir -p "$WN_WORK"
git clone https://github.com/firelab/windninja.git "$WN_WORK/windninja"
git -C "$WN_WORK/windninja" checkout --detach 3b87bdbc9c0058d6a5d1ff6d9d0339d3ea779385
export WN_SOURCE="$WN_WORK/windninja"
```

For the extended build, instead use an accessible checkout containing the
spatial-input changes and set `WN_SOURCE` to its absolute path. In the
development workspace this is the separate WindNinja branch
`lenny.hucher/Extension-spatial-variable-inputs`; it is not part of DNORA and
may need to be shared separately. Record its revision with
`git -C "$WN_SOURCE" rev-parse HEAD`. Do not assume the standard revision
supports the extended options.

On Ubuntu 22.04, install the native build dependencies:

```bash
sudo apt-get update
sudo apt-get install -y build-essential cmake ninja-build pkg-config git curl \
  ca-certificates xz-utils file libboost-program-options-dev \
  libboost-date-time-dev libboost-test-dev libgdal-dev libnetcdf-dev \
  libshp-dev libhwloc-dev libreadline-dev binutils-dev flex \
  libopenmpi-dev openmpi-bin
```

Install **OpenFOAM Foundation 11** using the
[OpenFOAM 11 Ubuntu installation instructions](https://openfoam.org/download/11-ubuntu/).
The workspace recipe uses package `openfoam11_20240612_amd64.deb`. Verify
that `/opt/openfoam11/etc/bashrc` exists and that `wmake` is available after
sourcing it. Installing OpenFOAM is required for the momentum-enabled build
and packaging below, even if an initial test uses only mass conservation.

## 2. Compile and install the CLI locally

Configure and build outside the source tree. This enables the CLI and
OpenFOAM, disables the GUI and upstream tests, and installs into a
user-owned prefix rather than `/usr`:

```bash
export WN_BUILD="$WN_WORK/build"
export WN_PREFIX="$WN_WORK/install"
cmake -S "$WN_SOURCE" -B "$WN_BUILD" -G Ninja \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$WN_PREFIX" \
  -DNINJA_GUI=OFF -DNINJA_CLI=ON -DNINJAFOAM=ON \
  -DBUILD_TESTING=OFF -DPHONE_HOME_QUERIES=OFF
cmake --build "$WN_BUILD" --parallel 2
cmake --install "$WN_BUILD"
```

Build the WindNinja OpenFOAM 11 library and `applyInit` from a copy of the
source. OpenFOAM writes these into its user platform directories:

```bash
mkdir -p "$WN_WORK/ninjafoam"
cp -a "$WN_SOURCE/src/ninjafoam/11/." "$WN_WORK/ninjafoam/"
source /opt/openfoam11/etc/bashrc
export WM_NCOMPPROCS=2
wmake libso "$WN_WORK/ninjafoam"
wmake "$WN_WORK/ninjafoam/utility/applyInit"
test -f "$FOAM_USER_LIBBIN/libWindNinja.so"
test -x "$FOAM_USER_APPBIN/applyInit"
export WINDNINJA_DATA="$WN_PREFIX/share/windninja"
"$WN_PREFIX/bin/WindNinja_cli" --version
```

For direct CLI use, keep the OpenFOAM environment sourced in the process that
launches DNORA and set `WINDNINJA_DATA` as above. Configure DNORA with
`executable="$WN_PREFIX/bin/WindNinja_cli"` and `extract_and_run=False`.
The CLI must be able to find OpenFOAM utilities and the compiled WindNinja
library in that environment. An AppImage packages these separately below.

For an extended source checkout, check that the compiled CLI exposes its
additional options:

```bash
"$WN_PREFIX/bin/WindNinja_cli" --help | grep -E -- \
  '--(spatial_wind|roughness_length_grid|turbulence_model)'
```

This is a feature-presence check, not an OpenFOAM integration test.

## 3. Assemble the AppDir

These commands use the same OpenFOAM 11 application and library layout as
the workspace recipe. Build on a system compatible with the intended target:
AppImages still rely on the host kernel and glibc, and portability to every
Linux distribution is not guaranteed. The commands install WindNinja into
`AppDir/usr`, copy OpenFOAM, MPI, GDAL/PROJ data, and non-system shared
libraries, and create a headless launcher.

```bash
export APPDIR="$WN_WORK/WindNinja.AppDir"
export USR="$APPDIR/usr"
export FOAM="$USR/opt/openfoam11"
export FOAM_PLATFORM="$FOAM/platforms/$WM_OPTIONS"
mkdir -p "$APPDIR"
DESTDIR="$APPDIR" cmake --install "$WN_BUILD" --prefix /usr

mkdir -p "$FOAM_PLATFORM/bin" "$FOAM_PLATFORM/lib" "$USR/lib"
cp -a /opt/openfoam11/etc "$FOAM/"
cp -a "$FOAM_LIBBIN/." "$FOAM_PLATFORM/lib/"
mkdir -p "$FOAM/thirdparty/platforms/linux64GccDPInt32"
cp -a /opt/openfoam11/thirdparty/platforms/linux64GccDPInt32/lib \
  "$FOAM/thirdparty/platforms/linux64GccDPInt32/"
for utility in blockMesh decomposePar foamPostProcess foamRun reconstructPar \
  refineMesh renumberMesh topoSet; do
  install -m755 "$FOAM_APPBIN/$utility" "$FOAM_PLATFORM/bin/"
done
install -m755 "$FOAM_USER_APPBIN/applyInit" "$FOAM_PLATFORM/bin/"
install -m644 "$FOAM_USER_LIBBIN/libWindNinja.so" "$FOAM_PLATFORM/lib/"
mkdir -p "$USR/share" "$USR/lib/x86_64-linux-gnu"
cp -a /usr/share/gdal /usr/share/proj /usr/share/openmpi "$USR/share/"
cp -a /usr/lib/x86_64-linux-gnu/openmpi "$USR/lib/x86_64-linux-gnu/"
install -m755 /usr/bin/orterun "$USR/bin/"
ln -s orterun "$USR/bin/mpiexec"
```

Collect linked libraries using the OpenFOAM environment. As in the workspace
recipe, system glibc libraries and the dynamic loader are not bundled:

```bash
export LD_LIBRARY_PATH="$FOAM_LIBBIN:$FOAM_LIBBIN/openmpi-system:$FOAM_LIBBIN/dummy${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
while IFS= read -r -d '' binary; do
  ldd "$binary" 2>/dev/null || :
done < <(find "$USR/bin" "$USR/lib" "$FOAM_PLATFORM" -type f -print0) |
  awk '$2 == "=>" && $3 ~ /^\/(usr\/)?lib\// {print $3}' | sort -u |
  while IFS= read -r library; do
    name=${library##*/}
    case "$name" in
      libc.so.*|libm.so.*|libmvec.so.*|libdl.so.*|libpthread.so.*|librt.so.*|libresolv.so.*|libutil.so.*|libanl.so.*|ld-linux*) continue ;;
    esac
    install -m644 "$library" "$USR/lib/$name"
  done
```

Create the launcher and desktop metadata. The launcher forwards all arguments
to the CLI, including the `run.cfg` path passed by DNORA:

```bash
cat > "$APPDIR/AppRun" <<'EOF'
#!/bin/bash
set -e
appdir=$(dirname "$(readlink -f "$0")")
usr="$appdir/usr"
foam="$usr/opt/openfoam11"
export WINDNINJA_DATA="$usr/share/windninja"
export GDAL_DATA="$usr/share/gdal"
export PROJ_DATA="$usr/share/proj"
export PROJ_LIB="$PROJ_DATA"
export WM_PROJECT_DIR="$foam"
export WM_PROJECT_VERSION=11
export FOAM_ETC="$foam/etc"
export FOAM_APPBIN="$foam/platforms/linux64GccDPInt32Opt/bin"
export FOAM_LIBBIN="$foam/platforms/linux64GccDPInt32Opt/lib"
thirdparty_lib="$foam/thirdparty/platforms/linux64GccDPInt32/lib"
export PATH="$usr/bin:$FOAM_APPBIN:$PATH"
export LD_LIBRARY_PATH="$usr/lib:$FOAM_LIBBIN:$FOAM_LIBBIN/openmpi-system:$thirdparty_lib:$thirdparty_lib/openmpi-system:$FOAM_LIBBIN/dummy${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export OPAL_PREFIX="$usr"
exec "$usr/bin/WindNinja_cli" "$@"
EOF
chmod +x "$APPDIR/AppRun"
cat > "$APPDIR/windninja-cli.desktop" <<'EOF'
[Desktop Entry]
Type=Application
Name=WindNinja CLI
Exec=WindNinja_cli
Icon=windninja-cli
Terminal=true
Categories=Science;
EOF
install -m644 "$WN_SOURCE/data/wn-splash.png" "$APPDIR/windninja-cli.png"
install -Dm644 "$WN_SOURCE/LICENSE" "$USR/share/doc/windninja/LICENSE"
install -m644 "$WN_SOURCE/LICENSE-3RD-PARTY" "$USR/share/doc/windninja/LICENSE-3RD-PARTY"
install -Dm644 /opt/openfoam11/COPYING "$USR/share/doc/openfoam11/COPYING"
```

For redistribution, also include the license/copyright notices for each
bundled dependency and verify the resulting package against their terms.
Keep a record of the source revision, modifications, dependency versions, and
build environment with the image.

## 4. Package and check the AppImage

Install `appimagetool` and the matching x86-64 runtime from the official
[AppImage tooling releases](https://github.com/AppImage/appimagetool/releases).
The example workspace recipe uses the pinned downloads below; hashes are
checked before execution. If upstream replaces an asset, obtain and verify a
trusted version and update the commands rather than skipping verification.

```bash
cd "$WN_WORK"
curl -fL https://github.com/AppImage/appimagetool/releases/download/continuous/appimagetool-x86_64.AppImage -o appimagetool
echo 'e8c1169c4af66c3184d7ee110713d4be04befe671fa358e2c1591ee840553b03  appimagetool' | sha256sum -c
curl -fL https://github.com/AppImage/type2-runtime/releases/download/continuous/runtime-x86_64 -o runtime-x86_64
echo '617aa77314d57c8b8e4fae9c3f0b35af7b30d5529cb69e98f64f92510ed98a46  runtime-x86_64' | sha256sum -c
chmod +x appimagetool
export WN_IMAGE="$WN_WORK/WindNinja-dnora-x86_64.AppImage"
ARCH=x86_64 APPIMAGE_EXTRACT_AND_RUN=1 ./appimagetool \
  --runtime-file "$WN_WORK/runtime-x86_64" --no-appstream \
  --mksquashfs-opt=-processors --mksquashfs-opt=2 "$APPDIR" "$WN_IMAGE"
chmod +x "$WN_IMAGE"
sha256sum "$WN_IMAGE" > "$WN_IMAGE.sha256"
APPIMAGE_EXTRACT_AND_RUN=1 "$WN_IMAGE" --version
```

Use distinct image filenames for standard and extended builds. The checksum
records the resulting bytes; it does not prove that the build is reproducible
or trusted. Building and running the image without FUSE uses
`APPIMAGE_EXTRACT_AND_RUN=1`. DNORA sets this by default for AppImages.

## 5. Verify with DNORA

From the DNORA checkout, install its optional dependencies and run the
Big Butte integration tests with an absolute AppImage path and the DEM from
the WindNinja source checkout:

```bash
python -m pip install -e '.[windninja,test]'
export DNORA_WINDNINJA_EXECUTABLE="$WN_IMAGE"
export DNORA_WINDNINJA_DEM="$WN_SOURCE/data/big_butte_small.tif"
python -m pytest -q tests/test_windninja/test_windninja.py -k big_butte_appimage
```

The parameterized test runs both mass and standard momentum. For an image
built from the extended source, test the extended options separately:

```bash
export DNORA_WINDNINJA_EXTENDED_EXECUTABLE="$WN_IMAGE"
python -m pytest -q tests/test_windninja/test_windninja.py -k big_butte_extended_momentum
```

The extended test runs OpenFOAM and inspects its generated fields. Do not
interpret a skipped test as a passing solver run. If it fails, inspect the
reported solver log and verify the source revision, OpenFOAM environment,
runtime libraries, and the CLI's supported options. Finally point
`WindNinjaConfig(executable=...)` to the verified image; see the
[integration guide](README.md) for a complete example and input contracts.

The build commands in this guide are based on the workspace recipe, but were
not re-run as part of this documentation change. Validate the resulting image
on the target system before relying on it.
