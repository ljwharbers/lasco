#!/usr/bin/env bash
# check_env.sh: environment.yml (the conda environment and the container's recipe) holds every declared dependency.
#   - every package of DESCRIPTION Imports and Suggests, except the base-R packages, as r-<name> or
#     bioconductor-<name> (lower case);
#   - every requirement of python/pyproject.toml [project] dependencies, by its (lower-case) name;
#   - the stated floors agree: DESCRIPTION `R (>= X)` with `r-base>=X`, pyproject `requires-python = ">=X"` with
#     `python>=X` (when both state one).
# Plain bash + sed / awk / grep (the CI job that runs it has no setup step).
# Usage: tools/check_env.sh [repository root]   (default: the root of this checkout)
set -euo pipefail
ROOT=${1:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}
DESC=$ROOT/DESCRIPTION; ENV=$ROOT/environment.yml; PYP=$ROOT/python/pyproject.toml
for f in "$DESC" "$ENV" "$PYP"; do [ -f "$f" ] || { echo "check_env: $f not found" >&2; exit 2; }; done
BASE_R=" base compiler datasets graphics grDevices grid methods parallel splines stats stats4 tcltk tools utils "

# conda package names of environment.yml (the `dependencies:` list, version constraints and comments dropped)
env_pkgs=$(awk '/^dependencies:/ { on = 1; next } on && /^[^[:space:]#]/ { on = 0 }
  on && /^[[:space:]]*-[[:space:]]/ { sub(/#.*/, ""); sub(/^[[:space:]]*-[[:space:]]*/, ""); sub(/[[:space:]<>=!~].*$/, "");
    if ($0 != "") print tolower($0) }' "$ENV")
has_env() { grep -qxF "$1" <<< "$env_pkgs"; }

# R packages of a DESCRIPTION field (continuation lines joined, version constraints dropped)
desc_field() {
  awk -v f="$1" '$0 ~ "^" f ":" { on = 1; sub("^" f ":", ""); print; next } on && /^[[:space:]]/ { print; next } { on = 0 }' "$DESC" |
    tr ',' '\n' | sed 's/(.*//; s/[[:space:]]//g' | grep -v '^$' || true
}

fail=0; n=0
for p in $(desc_field Imports) $(desc_field Suggests); do
  case "$BASE_R" in *" $p "*) continue;; esac
  n=$((n + 1))
  lc=$(tr '[:upper:]' '[:lower:]' <<< "$p")
  if ! has_env "r-$lc" && ! has_env "bioconductor-$lc"; then
    echo "check_env: R package $p (DESCRIPTION) is not in environment.yml (r-$lc or bioconductor-$lc)" >&2; fail=1
  fi
done

# requirements of [project] dependencies = [...] (one line or several)
py_deps=$(awk '/^\[/ { sec = $0 } sec == "[project]" && /^dependencies[[:space:]]*=/ { on = 1 }
  on { print; if (/\]/) on = 0 }' "$PYP" | grep -o '"[^"]*"' | tr -d '"' || true)
for r in $py_deps; do
  n=$((n + 1))
  name=$(sed 's/[[:space:]<>=!~;\[].*$//' <<< "$r" | tr '[:upper:]_' '[:lower:]-')
  has_env "$name" || { echo "check_env: Python requirement $r (python/pyproject.toml) is not in environment.yml ($name)" >&2; fail=1; }
done

# stated floors
floor_env() { sed -n "s/^[[:space:]]*-[[:space:]]*$1[[:space:]]*>=[[:space:]]*\([0-9][0-9.]*\).*/\1/p" "$ENV" | head -n 1; }
r_desc=$(sed -n 's/^Depends:.*R[[:space:]]*([[:space:]]*>=[[:space:]]*\([0-9][0-9.]*\)[[:space:]]*).*/\1/p' "$DESC")
r_env=$(floor_env r-base)
if [ -n "$r_desc" ] && [ -n "$r_env" ] && [ "$r_desc" != "$r_env" ]; then
  echo "check_env: DESCRIPTION needs R >= $r_desc but environment.yml has r-base>=$r_env" >&2; fail=1
fi
py_req=$(sed -n 's/^requires-python[[:space:]]*=[[:space:]]*"[[:space:]]*>=[[:space:]]*\([0-9][0-9.]*\).*/\1/p' "$PYP")
py_env=$(floor_env python)
if [ -n "$py_req" ] && [ -n "$py_env" ] && [ "$py_req" != "$py_env" ]; then
  echo "check_env: pyproject requires Python >= $py_req but environment.yml has python>=$py_env" >&2; fail=1
fi

[ "$n" -gt 0 ] || { echo "check_env: no dependencies parsed from DESCRIPTION / pyproject.toml" >&2; exit 2; }
[ "$fail" = 0 ] && echo "environment.yml holds all $n declared dependencies (R floor ${r_desc:-?}, Python floor ${py_req:-?})"
exit "$fail"
