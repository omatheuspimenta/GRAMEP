#!/usr/bin/env bash
# Compare get-only-kmers wall time and peak RSS of the current tree against v1.3.0
# on data/VOCs.
#
# Usage: tools/bench.sh [RUNS]   (default: 3)
# Requirements: git, uv, a Rust toolchain, GNU /usr/bin/time, network or a warm
#               uv cache for build dependencies.
# Outputs: benchmarks/results.tsv, benchmarks/environment.txt

set -euo pipefail

root=$(git rev-parse --show-toplevel)
runs=${1:-3}
if [[ $# -gt 1 ]] || [[ ! "$runs" =~ ^[1-9][0-9]*$ ]]; then
    echo "usage: tools/bench.sh [RUNS]" >&2
    exit 2
fi

cd "$root"

work=$(mktemp -d)
cleanup() {
    git -C "$root" worktree remove --force "$work/v1" 2>/dev/null || true
    rm -rf "$work"
}
trap cleanup EXIT

git worktree add --detach "$work/v1" v1.3.0

uv venv -q --python 3.14 "$work/venv-v1"
uv pip install -q --python "$work/venv-v1/bin/python" "$work/v1"

uv venv -q --python 3.14 "$work/venv-current"
uv pip install -q --python "$work/venv-current/bin/python" "$root"

data_dir=${BENCH_DATA_DIR:-data/VOCs}
out_file=${BENCH_OUT:-benchmarks/results.tsv}
mapfile -t variants < <(
    for f in "$data_dir"/*.fasta; do
        [[ -e "$f" ]] || continue
        basename "$f" .fasta
    done | LC_ALL=C sort
)
if [[ ${#variants[@]} -eq 0 ]]; then
    echo "no *.fasta files in $data_dir" >&2
    exit 1
fi
for version in v1.3.0 current; do
    if [[ "$version" == "v1.3.0" ]]; then
        venv="$work/venv-v1"
        extra_args=()
    else
        venv="$work/venv-current"
        extra_args=(--preset virus --frequency total --ambiguous drop-sequence)
    fi
    mkdir -p "$work/out/$version"
    for variant in "${variants[@]}"; do
        for ((run = 1; run <= runs; run++)); do
            if ! /usr/bin/time -f '%e\t%M' -o "$work/time.txt" \
                "$venv/bin/gramep" get-only-kmers \
                --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta \
                --spath "$data_dir/$variant.fasta" \
                -w 10 -s 1 \
                --save-path "$work/out/$version/$variant-$run" \
                "${extra_args[@]}" \
                >"$work/log.txt" 2>&1; then
                cat "$work/log.txt" >&2
                exit 1
            fi
            IFS=$'\t' read -r wall_seconds max_rss_kb <"$work/time.txt"
            printf '%s\t%s\t%d\t%s\t%s\n' \
                "$version" "$variant" "$run" "$wall_seconds" "$max_rss_kb" \
                >>"$work/rows.tsv"
        done
    done
done

mkdir -p benchmarks "$(dirname "$out_file")"
{
    printf 'version\tvariant\trun\twall_seconds\tmax_rss_kb\n'
    cat "$work/rows.tsv"
} >"$out_file"

commit=$(git rev-parse --short HEAD)
if [[ -n "$(git status --porcelain)" ]]; then
    commit="$commit (modified)"
fi
cpu=$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo || true)
memory=$(awk '/^MemTotal:/ { sub(/^MemTotal:[[:space:]]*/, ""); print; exit }' /proc/meminfo || true)

{
    printf 'date: %s\n' "$(date -u +%FT%TZ)"
    printf 'commit: %s\n' "$commit"
    printf 'kernel: %s\n' "$(uname -srm)"
    printf 'cpu: %s\n' "${cpu:-unknown}"
    printf 'cores: %s\n' "$(nproc)"
    printf 'memory: %s\n' "${memory:-unknown}"
    printf 'runs: %s\n' "$runs"
} >benchmarks/environment.txt

awk -F'\t' '
NR == 1 { next }
{
    v = $1
    var = $2
    wall[v, var] += $4
    cnt[v, var] += 1
    vars[var] = 1
    if ($5 + 0 > max_rss[v] + 0) {
        max_rss[v] = $5 + 0
    }
}
END {
    versions[1] = "v1.3.0"
    versions[2] = "current"
    printf "%-10s  %12s  %12s\n", "version", "total_wall_s", "max_rss_kb"
    for (i = 1; i <= 2; i++) {
        v = versions[i]
        total_wall[v] = 0
        for (var in vars) {
            if (cnt[v, var] > 0) {
                total_wall[v] += wall[v, var] / cnt[v, var]
            }
        }
        printf "%-10s  %12.3f  %12d\n", v, total_wall[v], max_rss[v]
    }
    if (total_wall["current"] <= total_wall["v1.3.0"] && max_rss["current"] <= max_rss["v1.3.0"]) {
        print "PASS"
        exit 0
    } else {
        print "FAIL"
        exit 1
    }
}' "$out_file"
