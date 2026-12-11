#!/bin/sh
# Downloads tilepy's example configurations used here (LST, Swift) at a fixed release tag into references/tilepy/ (not versioned: the files belong to
# tilepy, LGPL-3.0-or-later). Run from the repository root: sh tools/fetchTilepyConfigs.sh [tag]
tag=${1:-v3.2.0}
mkdir -p references/tilepy
for name in FollowupParameters_LST.ini FollowupParameters_SWIFT.ini; do
  curl -s -f -o "references/tilepy/$name" "https://raw.githubusercontent.com/astro-transients/tilepy/$tag/examples/config/$name" || { echo "failed: $name"; exit 1; }
  echo "references/tilepy/$name ($tag)"
done
