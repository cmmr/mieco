#!/bin/sh
# Builds the CRAN tarball, as small as it gets without leaving anything out,
# and says where its bytes are (plans/tarball_size.md). Fails above CRAN's
# 10,000,000 bytes (the policy's "should if possible not exceed 10MB", and
# what R CMD check --as-cran notes from R 4.6 on; it was 5,000,000 here
# until that was looked up). Run from the package root, with the vignettes' packages
# (knitr, rmarkdown) and pandoc installed:
#
#     sh data-raw/cran_tarball.sh [--keep-roxygen] [folder for the tarball]
#
# It is `R CMD build` on the files git tracks, and two tools do the rest where
# they are installed (Debian's packages have their names):
#   pngquant  the vignettes' figures as palettes of 256 colours (their first
#             chunk asks for it): about 300 kB;
#   zopfli    the tar compressed again, harder: the same content, about 4% less.
#
# The roxygen comments of R/, which are the text of man/ a second time (about
# 700 kB), are left out: the installed package is the same, and the
# repository has them (the owner's decision, 2026-12-26). --keep-roxygen keeps
# them; --strip-roxygen is still taken, and changes nothing.
set -eu

strip=1
if [ "${1:-}" = "--keep-roxygen" ]; then strip=0; shift; fi
if [ "${1:-}" = "--strip-roxygen" ]; then shift; fi
out=$(cd "${1:-.}" && pwd)
root=$(pwd)
[ -f "$root/DESCRIPTION" ] || { echo "Run this from the package root." >&2; exit 2; }
for tool in pngquant zopfli; do
  command -v $tool >/dev/null || echo "Without $tool, which is not installed, the tarball is larger than it need be." >&2
done

work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
mkdir "$work/mieco"
git ls-files -z | tar -cf - --null -T - | tar -xf - -C "$work/mieco"
if [ $strip = 1 ]; then
  for f in "$work"/mieco/R/*.r; do
    sed "/^#'/d" "$f" > "$work/code"
    cat "$work/code" > "$f"
  done
fi

cd "$work"
R CMD build --no-manual --compact-vignettes=gs+qpdf mieco
tarball=$(ls mieco_*.tar.gz)
echo "As R CMD build makes it: $(wc -c < "$tarball") bytes"
if command -v zopfli >/dev/null; then
  gzip -dc "$tarball" > plain.tar
  zopfli --i15 -c plain.tar > small.gz
  gzip -dc small.gz | cmp - plain.tar
  mv small.gz "$tarball"
fi
bytes=$(($(wc -c < "$tarball")))
cp "$tarball" "$out/"

mkdir unpacked
tar -xzf "$tarball" -C unpacked
echo "Compressed, by folder:"
for d in unpacked/mieco/*/; do
  printf '%10d  %s\n' "$(tar -czf - "$d" | wc -c)" "${d#unpacked/mieco/}"
done | sort -rn
echo "The largest files:"
find unpacked -type f -exec wc -c {} + | grep -v ' total$' | sort -rn | head -15
echo "$out/$tarball: $bytes bytes"
if [ "$bytes" -ge 10000000 ]; then echo "That is not under 10,000,000 bytes." >&2; exit 1; fi
