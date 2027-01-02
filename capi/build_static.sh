#!/usr/bin/env bash
# build/libplegma.a: plegma's C API with the Mojo runtime functions it calls (capi/plegma_static_runtime.c), so a
# tool links plegma statically, into a static executable or (position independent) a shared library, with no Mojo
# runtime library at run time. Run through pixi: pixi run build-static.
#
# Mojo compiles for the build machine's CPU unless told otherwise. On x86-64 the library is built for x86-64-v3
# (AVX2, Intel Haswell and AMD Excavator on), so it runs on other machines; PLEGMA_TARGET_CPU chooses another
# (native: this machine's). x86-64-v2 does not build with the pinned nightly.
# Also writes build/libplegma.target with the effective target (x86-64-v2, x86-64-v3, x86-64-v4, arm64, aarch64)
# so downstream builds (such as vg) can enforce matching SIMD guards without requiring PLEGMA_TARGET_CPU again.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
arch=$(uname -m)
target=${PLEGMA_TARGET_CPU:-}
if [ -z "$target" ] && [ "$arch" = x86_64 ]; then
  target=x86-64-v3
fi
cpu=()
if [ -n "$target" ] && [ "$target" != native ]; then
  cpu=(--target-cpu "$target")
fi
mkdir -p build
git_tag="${PLEGMA_RELEASE_TAG:-$(git describe --tags --exact-match HEAD 2>/dev/null || true)}"
git_sha="$(git rev-parse --short HEAD 2>/dev/null || true)"
if [ -n "$git_tag" ] && [ -n "$git_sha" ]; then
  build_id="${git_tag} (${git_sha})"
elif [ -n "$git_sha" ]; then
  build_id="0.5.0+${git_sha}"
else
  build_id="0.5.0"
fi
orig_build_id="$(mktemp)"
cp plegma/build_id.mojo "$orig_build_id"
trap 'cp "$orig_build_id" plegma/build_id.mojo; rm -f "$orig_build_id"' EXIT
cat > plegma/build_id.mojo <<MOJOEOF
"""Release tag and commit identifier baked into static builds (overridden by capi/build_static.sh)."""

comptime BUILD_ID = "${build_id}"
MOJOEOF
mojo build --emit object ${cpu[@]+"${cpu[@]}"} -D ASSERT=none -I . -I deps/sporos -I deps/karan capi/plegma_capi.mojo \
  -o build/plegma_capi.o
"${CC:-cc}" -O2 -fPIC -Wall -Wextra -c capi/plegma_static_runtime.c -o build/plegma_static_runtime.o
rm -f build/libplegma.a
ar rcs build/libplegma.a build/plegma_capi.o build/plegma_static_runtime.o

effective_target="$target"
if [ "$arch" = x86_64 ]; then
  if [ -z "$effective_target" ] || [ "$effective_target" = native ]; then
    features=""
    if [ -r /proc/cpuinfo ]; then
      features=$(grep -m1 '^flags' /proc/cpuinfo || true)
    elif command -v sysctl >/dev/null 2>&1; then
      features=$(sysctl -n machdep.cpu.leaf7_features 2>/dev/null || true)
    fi
    if printf '%s\n' "$features" | grep -iqw 'avx512f'; then
      effective_target=x86-64-v4
    elif printf '%s\n' "$features" | grep -iqw 'avx2'; then
      effective_target=x86-64-v3
    else
      effective_target=x86-64-v2
    fi
  fi
elif [ -z "$effective_target" ] || [ "$effective_target" = native ]; then
  effective_target="$arch"
fi
printf '%s\n' "$effective_target" > build/libplegma.target
echo "build_static: build/libplegma.a for CPU ${target:-native} (target: ${effective_target})"
