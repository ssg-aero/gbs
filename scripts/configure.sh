#!/usr/bin/env bash
#
# Configure the default build/ tree used by scripts/build_test.sh and
# scripts/pytest_build_tree.sh (tests and Python bindings, no PCH, no modules).
#
# Usage: scripts/configure.sh [extra cmake arguments]
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BUILD_DIR="${REPO_ROOT}/build"

cmake -S "${REPO_ROOT}" -B "${BUILD_DIR}" \
    -G Ninja \
    -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_INSTALL_PREFIX=/home/sebastien/micromamba/envs/dev \
    -DCMAKE_CXX_COMPILER=clang++ \
    -DGBS_BUILD_TESTS=ON \
    -DGBS_USE_PYTHON_BINDINGS=ON \
    -DGBS_USE_RENDER=ON \
    -DGBS_USE_MODULES=OFF \
    -DGBS_USE_PCH=OFF \
    -DGBS_BUILD_STUBS=OFF \
    "$@"
