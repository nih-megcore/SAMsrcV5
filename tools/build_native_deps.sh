#!/usr/bin/env bash
set -euo pipefail

: "${SAM_DEPS_PREFIX:?Set SAM_DEPS_PREFIX to the dependency install prefix}"
: "${SAM_DEPS_CACHE:?Set SAM_DEPS_CACHE to the dependency archive cache}"

readonly SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly JOBS="${SAM_BUILD_JOBS:-2}"
readonly WORK_DIR="$(mktemp -d)"
trap 'rm -rf "${WORK_DIR}"' EXIT

case "$(uname -s)" in
    MINGW*|MSYS*) readonly PIC_FLAG="" ;;
    *) readonly PIC_FLAG="-fPIC" ;;
esac

"${SCRIPT_DIR}/fetch_native_deps.sh"
mkdir -p "${SAM_DEPS_PREFIX}"

tar -xzf "${SAM_DEPS_CACHE}/gsl-2.8.tar.gz" -C "${WORK_DIR}"
(
    cd "${WORK_DIR}/gsl-2.8"
    ./configure \
        --prefix="${SAM_DEPS_PREFIX}" \
        --disable-shared \
        --enable-static \
        CFLAGS="${CFLAGS:--O2} ${PIC_FLAG}"
    make -j"${JOBS}"
    make install
    mkdir -p "${SAM_DEPS_PREFIX}/share/samsrc-licenses"
    cp COPYING "${SAM_DEPS_PREFIX}/share/samsrc-licenses/GSL-GPL-3.0.txt"
)

tar -xzf "${SAM_DEPS_CACHE}/fftw-3.3.11.tar.gz" -C "${WORK_DIR}"
(
    cd "${WORK_DIR}/fftw-3.3.11"
    ./configure \
        --prefix="${SAM_DEPS_PREFIX}" \
        --disable-fortran \
        --disable-shared \
        --enable-static \
        CFLAGS="${CFLAGS:--O2} ${PIC_FLAG}"
    make -j"${JOBS}"
    make install
    mkdir -p "${SAM_DEPS_PREFIX}/share/samsrc-licenses"
    cp COPYING "${SAM_DEPS_PREFIX}/share/samsrc-licenses/FFTW-GPL-2.0-or-later.txt"
)

if command -v cmake >/dev/null 2>&1; then
    readonly SAM_DEPS_CMAKE=cmake
else
    readonly SAM_DEPS_CMAKE=cmake3
fi

tar -xzf "${SAM_DEPS_CACHE}/zlib-1.4.tar.gz" -C "${WORK_DIR}"
"${SAM_DEPS_CMAKE}" -S "${WORK_DIR}/zlib-1.4" -B "${WORK_DIR}/build-zlib" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${SAM_DEPS_PREFIX}" \
    -DCMAKE_INSTALL_LIBDIR=lib -DCMAKE_POSITION_INDEPENDENT_CODE=ON \
    -DZLIB_BUILD_STATIC=ON -DZLIB_BUILD_SHARED=OFF -DZLIB_BUILD_TESTING=OFF
"${SAM_DEPS_CMAKE}" --build "${WORK_DIR}/build-zlib" --parallel "${JOBS}"
"${SAM_DEPS_CMAKE}" --install "${WORK_DIR}/build-zlib"
cp "${WORK_DIR}/zlib-1.4/LICENSE" "${SAM_DEPS_PREFIX}/share/samsrc-licenses/ZLIB-LICENSE.txt"

tar -xzf "${SAM_DEPS_CACHE}/nifti_clib-3.0.1.tar.gz" -C "${WORK_DIR}"
"${SAM_DEPS_CMAKE}" -S "${WORK_DIR}/nifti_clib-3.0.1" -B "${WORK_DIR}/build-nifti" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="${SAM_DEPS_PREFIX}" \
    -DCMAKE_PREFIX_PATH="${SAM_DEPS_PREFIX}" -DZLIB_ROOT="${SAM_DEPS_PREFIX}" \
    -DZLIB_USE_STATIC_LIBS=ON \
    -DCMAKE_POSITION_INDEPENDENT_CODE=ON -DBUILD_SHARED_LIBS=OFF \
    -DUSE_NIFTI2_CODE=ON -DUSE_NIFTICDF_CODE=OFF -DNIFTI_BUILD_APPLICATIONS=OFF \
    -DBUILD_TESTING=OFF -DNIFTI_BUILD_TESTING=OFF
"${SAM_DEPS_CMAKE}" --build "${WORK_DIR}/build-nifti" --parallel "${JOBS}"
"${SAM_DEPS_CMAKE}" --install "${WORK_DIR}/build-nifti"
cp "${WORK_DIR}/nifti_clib-3.0.1/LICENSE" "${SAM_DEPS_PREFIX}/share/samsrc-licenses/NIFTI-LICENSE.txt"
