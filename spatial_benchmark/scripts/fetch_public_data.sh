#!/usr/bin/env bash
# Fetch the public spatial datasets used by the real-data benchmark into $REALBENCH_DATA (default ~/ext).
# Every source is a public GitHub repository; Git LFS files are read from media.githubusercontent.com.
# Commits recorded on 2026-12-14 are pinned below.
set -euo pipefail
DEST=${REALBENCH_DATA:-$HOME/ext}
mkdir -p "$DEST" && cd "$DEST"
clone () {  # repo dir commit sparse-paths...
  local repo=$1 dir=$2 commit=$3; shift 3
  [ -d "$dir/.git" ] || GIT_LFS_SKIP_SMUDGE=1 git clone -q --filter=blob:none --no-checkout "https://github.com/$repo" "$dir"
  git -C "$dir" sparse-checkout set --no-cone "$@"
  GIT_LFS_SKIP_SMUDGE=1 git -C "$dir" checkout -q "$commit"
}
clone drieslab/spatial-datasets drieslab_spatial-datasets 9398bd0 \
  /data/2016_ST_olfactory_bulb/ /data/2018_osmFISH_SScortex/ /data/2019_seqfish_plus_SScortex/ \
  /data/2019_seqfish_plus_olfactory_bulb/ /data/2020_ST_SCC/cell_locations/ /data/2020_ST_SCC/count_matrix/
clone almaan/her2st almaan_her2st 85df741 /data/ST-cnts/ /data/ST-spotfiles/
clone xzhoulab/SPARK-Analysis xzhoulab_SPARK-Analysis c073902 /processed_data/ '/raw_data/*.tsv'
clone JEFworks-Lab/MERINGUE JEFworks-Lab_MERINGUE c0d28fe /data/
clone TheY11/Castl TheY11_Castl 32310ae /Castl/
# Replace any Git LFS pointer files with their content
grep -rl --include='*' "git-lfs.github.com/spec" . 2>/dev/null | while read -r f; do
  repo=$(git -C "$(dirname "$f")" config --get remote.origin.url | sed 's#https://github.com/##')
  rel=$(git -C "$(dirname "$f")" ls-files --full-name "$(basename "$f")")
  curl -sSL "https://media.githubusercontent.com/media/$repo/HEAD/$rel" -o "$f"
done
echo "data in $DEST"
