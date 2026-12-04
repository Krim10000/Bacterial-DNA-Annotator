#!/usr/bin/env bash
# Instala los hooks versionados de .githooks/ en el repo actual.
# Uso: bash tools/install_git_hooks.sh
set -euo pipefail
root=$(git rev-parse --show-toplevel)
if [ -d "$root/dna_poc/.githooks" ]; then
  prefix="dna_poc/.githooks"
else
  prefix=".githooks"
fi
git -C "$root" config core.hooksPath "$prefix"
echo "core.hooksPath=$prefix (en $root)"
echo "Prueba: git commit --allow-empty -m 'test hook' (debe pasar el guard)"
