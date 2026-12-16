#!/usr/bin/env bash
set -euo pipefail

: "${SAM_DEPS_CACHE:?Set SAM_DEPS_CACHE to a writable download directory}"
mkdir -p "${SAM_DEPS_CACHE}"

fetch() {
    local url="$1"
    local filename="$2"
    local expected="$3"
    local algorithm="${4:-512}"
    local destination="${SAM_DEPS_CACHE}/${filename}"
    if [[ ! -f "${destination}" ]]; then
        curl --fail --location --retry 3 --output "${destination}" "${url}"
    fi
    local actual
    if command -v "sha${algorithm}sum" >/dev/null 2>&1; then
        # Avoid GNU-only --check/--status flags: macOS runners provide a
        # BSD-style sha512sum with a smaller command-line interface.
        actual="$("sha${algorithm}sum" "${destination}" | awk '{print $1}')"
    else
        actual="$(shasum -a "${algorithm}" "${destination}" | awk '{print $1}')"
    fi
    [[ "${actual}" == "${expected}" ]]
}

fetch \
    "https://ftp.gnu.org/gnu/gsl/gsl-2.8.tar.gz" \
    "gsl-2.8.tar.gz" \
    "4427f6ce59dc14eabd6d31ef1fcac1849b4d7357faf48873aef642464ddf21cc9b500d516f08b410f02a2daa9a6ff30220f3995584b0a6ae2f73c522d1abb66b"
fetch \
    "https://www.fftw.org/fftw-3.3.11.tar.gz" \
    "fftw-3.3.11.tar.gz" \
    "ca1bf80490dc6955a0ab49b1af05d6658c2ecc0968b3bde5b4af22271e47d30cd38f6f8347e8e6124091b6a17717447942bee95f94ca29574ba71c4d167af351"

fetch \
    "https://zlib.net/zlib-1.4.tar.gz" \
    "zlib-1.4.tar.gz" \
    "02dd159783677a749c04adbdd02b55b8a2bcc7e054f51b76b549199a916ad584" 256

fetch \
    "https://codeload.github.com/NIFTI-Imaging/nifti_clib/tar.gz/v3.0.1" \
    "nifti_clib-3.0.1.tar.gz" \
    "868b611b5f8a3a73809436c9072db50db4975615905f0bd5fb7b1432e6d24b37" 256
