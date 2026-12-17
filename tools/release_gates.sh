#!/usr/bin/env bash
# Run release gates R1-R7 on a clean clone of HEAD and write
# benchmarks/release_report.md. Version stays 1.3.0; never tags, publishes,
# or edits versions.
#
# Usage: tools/release_gates.sh [--runs N] [--skip-bench] [--lineages DIR] [--help]
# R4 uses $GRAMEP_V1 when set, and otherwise builds GRAMEP 1.3.0 with tools/build_v1.sh.

set -euo pipefail

declare -A REQ=(
    [R1]="all gates of 0.5 on a clean clone"
    [R2]="fixtures: every expected value of section 2 reproduced through the CLI"
    [R3]="laptop: wall time and peak RSS not above v1.3.0"
    [R4]="simulated substitutions and indels: precision and recall reported; substitution recall not below v1.3.0"
    [R5]="determinism: two full runs byte-identical with SOURCE_DATE_EPOCH"
    [R6]="peak temporary disk and peak RSS reported for every benchmark"
    [R7]="cargo test count and Python test count not lower than at the previous milestone"
)

usage() {
    cat <<'EOF'
usage: tools/release_gates.sh [--runs N] [--skip-bench] [--lineages DIR] [--help]
EOF
}

print_help() {
    usage
    printf '\nGates:\n'
    local gate
    for gate in R1 R2 R3 R4 R5 R6 R7; do
        printf '  %s  %s\n' "$gate" "${REQ[$gate]}"
    done
}

runs=3
skip_bench=false
lineages_dir=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        --runs)
            if [[ $# -lt 2 ]] || [[ ! "$2" =~ ^[1-9][0-9]*$ ]]; then
                usage >&2
                exit 2
            fi
            runs="$2"
            shift 2
            ;;
        --runs=*)
            runs_val="${1#--runs=}"
            if [[ ! "$runs_val" =~ ^[1-9][0-9]*$ ]]; then
                usage >&2
                exit 2
            fi
            runs="$runs_val"
            shift
            ;;
        --skip-bench)
            skip_bench=true
            shift
            ;;
        --lineages)
            if [[ $# -lt 2 ]]; then
                usage >&2
                exit 2
            fi
            if ! lineages_dir=$(cd "$2" 2>/dev/null && pwd); then
                echo "invalid --lineages directory: $2" >&2
                usage >&2
                exit 2
            fi
            shift 2
            ;;
        --lineages=*)
            lineages_val="${1#--lineages=}"
            if [[ -z "$lineages_val" ]] || ! lineages_dir=$(cd "$lineages_val" 2>/dev/null && pwd); then
                echo "invalid --lineages directory: $lineages_val" >&2
                usage >&2
                exit 2
            fi
            shift
            ;;
        --help|-h)
            print_help
            exit 0
            ;;
        *)
            usage >&2
            exit 2
            ;;
    esac
done

root=$(git rev-parse --show-toplevel)
work=$(mktemp -d)
cleanup() {
    rm -rf "$work"
}
trap cleanup EXIT

mkdir -p "$work/logs"
git clone -q "$root" "$work/clone"
cd "$work/clone"
uv sync -q --extra dev

declare -A RESULT
declare -A DETAIL

# R1: all gates of 0.5 on a clean clone
if cargo test --workspace >"$work/logs/G1.log" 2>&1; then
    g1="pass"
else
    g1="fail"
fi

if cargo clippy --workspace --all-targets -- -D warnings >"$work/logs/G2.log" 2>&1 \
    && cargo fmt --all -- --check >>"$work/logs/G2.log" 2>&1; then
    g2="pass"
else
    g2="fail"
fi

if uv run maturin develop --release >"$work/logs/G3.log" 2>&1 \
    && uv run pytest python/tests -q -p no:cacheprovider >>"$work/logs/G3.log" 2>&1; then
    g3="pass"
else
    g3="fail"
fi

if uv run ruff format --check python/ tools/ >"$work/logs/G4.log" 2>&1 \
    && uv run isort --check python/ tools/ >>"$work/logs/G4.log" 2>&1; then
    g4="pass"
else
    g4="fail"
fi

if g5_out=$(git status --porcelain --untracked-files=no 2>"$work/logs/G5.log") \
    && [[ -z "$g5_out" ]]; then
    g5="pass"
else
    g5="fail"
fi

if [[ "$g1" == "pass" && "$g2" == "pass" && "$g3" == "pass" && "$g4" == "pass" && "$g5" == "pass" ]]; then
    RESULT[R1]="PASS"
else
    RESULT[R1]="FAIL"
fi
DETAIL[R1]="G1=$g1 G2=$g2 G3=$g3 G4=$g4 G5=$g5"

# R2: fixtures: every expected value of section 2 reproduced through the CLI
if uv run pytest python/tests/test_release_fixtures.py -q -p no:cacheprovider >"$work/logs/R2.log" 2>&1; then
    RESULT[R2]="PASS"
else
    RESULT[R2]="FAIL"
fi
r2_summary=$(awk 'NF { line = $0 } END { print line }' "$work/logs/R2.log")
DETAIL[R2]="${r2_summary:-see R2.log}"

# R3: laptop: wall time and peak RSS not above v1.3.0
r3_bench_rss=""
if $skip_bench; then
    RESULT[R3]="SKIPPED"
    DETAIL[R3]="skipped (--skip-bench)"
else
    r3_voc_ok=true
    if ! tools/bench.sh "$runs" >"$work/logs/R3.log" 2>&1; then
        r3_voc_ok=false
    fi
    r3_voc_totals=$(awk '/^(v1\.3\.0|current)[[:space:]]/ {
        if (out != "") out = out "; "
        out = out $1 " wall=" $2 "s rss=" $3 "KB"
    } END { print out }' "$work/logs/R3.log")
    r3_bench_rss=$(awk '/^(v1\.3\.0|current)[[:space:]]/ {
        if (out != "") out = out ", "
        out = out $1 "=" $3 "KB"
    } END { print out }' "$work/logs/R3.log")

    if [[ -n "$lineages_dir" ]]; then
        r3_lin_ok=true
        if ! BENCH_DATA_DIR="$lineages_dir" BENCH_OUT="benchmarks/results-lineages.tsv" \
            tools/bench.sh "$runs" >"$work/logs/R3-lineages.log" 2>&1; then
            r3_lin_ok=false
        fi
        r3_lin_totals=$(awk '/^(v1\.3\.0|current)[[:space:]]/ {
            if (out != "") out = out "; "
            out = out $1 " wall=" $2 "s rss=" $3 "KB"
        } END { print out }' "$work/logs/R3-lineages.log")
        if $r3_voc_ok && $r3_lin_ok; then
            RESULT[R3]="PASS"
        else
            RESULT[R3]="FAIL"
        fi
        DETAIL[R3]="VOCs: ${r3_voc_totals:-failed}; lineages: ${r3_lin_totals:-failed}"
    else
        if $r3_voc_ok; then
            RESULT[R3]="PASS"
        else
            RESULT[R3]="FAIL"
        fi
        DETAIL[R3]="VOCs: ${r3_voc_totals:-failed}; paper lineage files not run"
    fi
fi

# R4: simulated substitutions and indels: precision and recall reported;
# substitution recall not below v1.3.0
r4_ok=true
v1_exe=${GRAMEP_V1:-}
if [[ -z "$v1_exe" ]]; then
    if ! v1_exe=$(tools/build_v1.sh "$work/v1" 2>"$work/logs/R4-build.log") || [[ -z "$v1_exe" ]]; then
        r4_ok=false
        v1_exe=""
    fi
fi
if $r4_ok && ! GRAMEP_V1="$v1_exe" uv run python tools/compare_callers.py >"$work/logs/R4.log" 2>&1; then
    r4_ok=false
fi
if $r4_ok && ! uv run python tools/simulate_accuracy.py \
    --out benchmarks/accuracy.md --json benchmarks/accuracy.json >>"$work/logs/R4.log" 2>&1; then
    r4_ok=false
fi

if $r4_ok; then
    if r4_out=$(uv run python -c '
import json, sys
from pathlib import Path

comp = Path("benchmarks/caller_comparison.md").read_text(encoding="utf-8")
leg_rec = new_rec = None
for line in comp.splitlines():
    if line.startswith("| all |"):
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        leg_rec = float(cells[3])
        new_rec = float(cells[6])
        leg_str = cells[3]
        new_str = cells[6]
        break
if leg_rec is None or new_rec is None:
    print("missing pooled all row in caller_comparison.md")
    sys.exit(1)

acc = json.loads(Path("benchmarks/accuracy.json").read_text(encoding="utf-8"))
snp = acc["snp"]
indel = acc["indel"]
snp_p, snp_r = snp["precision"], snp["recall"]
indel_p, indel_r = indel["precision"], indel["recall"]
print(
    f"legacy_recall={leg_str} new_recall={new_str}; "
    f"SNP P={snp_p:.4f} R={snp_r:.4f}; "
    f"indel P={indel_p:.4f} R={indel_r:.4f}"
)
sys.exit(0 if new_rec >= leg_rec else 1)
' 2>>"$work/logs/R4.log"); then
        RESULT[R4]="PASS"
    else
        RESULT[R4]="FAIL"
    fi
    DETAIL[R4]="${r4_out:-parse failed (see R4.log)}"
else
    RESULT[R4]="FAIL"
    DETAIL[R4]="accuracy scripts failed (see R4.log)"
fi

# R5: determinism: two full runs byte-identical with SOURCE_DATE_EPOCH
r5_ok=true
if ! SOURCE_DATE_EPOCH=0 uv run gramep get-mutations \
    --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta \
    --spath data/VOCs/Alpha.fasta \
    --apath data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff \
    -w 15 -s 1 --quiet \
    --save-path "$work/r5/run1" >"$work/logs/R5.log" 2>&1; then
    r5_ok=false
fi
if $r5_ok && ! SOURCE_DATE_EPOCH=0 uv run gramep get-mutations \
    --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta \
    --spath data/VOCs/Alpha.fasta \
    --apath data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff \
    -w 15 -s 1 --quiet \
    --save-path "$work/r5/run2" >>"$work/logs/R5.log" 2>&1; then
    r5_ok=false
fi
if $r5_ok && diff -r "$work/r5/run1" "$work/r5/run2" >>"$work/logs/R5.log" 2>&1; then
    RESULT[R5]="PASS"
    DETAIL[R5]="two Alpha runs byte-identical (SOURCE_DATE_EPOCH=0)"
else
    RESULT[R5]="FAIL"
    DETAIL[R5]="runs differ or command failed (see R5.log)"
fi

# R6: peak temporary disk and peak RSS reported for every benchmark
r6_ok=true
: >"$work/logs/R6.log"
for voc in Alpha Beta Delta Gamma Omicron; do
    if ! (
        unset SOURCE_DATE_EPOCH
        uv run gramep get-mutations \
            --rpath data/reference/SARS-CoV2_wuhan_refseq.fasta \
            --spath "data/VOCs/$voc.fasta" \
            --apath data/reference_annotation/GCF_009858895.2_ASM985889v3_genomic.gff \
            -w 15 -s 1 --quiet --memory 64M \
            --save-path "$work/r6"
    ) >>"$work/logs/R6.log" 2>&1; then
        r6_ok=false
    fi
done

if r6_summary=$(uv run python -c '
import json, sys
from pathlib import Path

vocs = ["Alpha", "Beta", "Delta", "Gamma", "Omicron"]
fields = ["wall_seconds", "peak_rss_bytes", "peak_tmp_bytes"]
rows = [
    "| class | wall_seconds | peak_rss_bytes | peak_tmp_bytes |",
    "|---|---|---|---|",
]
ok = True
count = 0
max_rss = 0
max_tmp = 0
base = Path(sys.argv[1])

for voc in vocs:
    run_path = base / voc / "run.json"
    if not run_path.is_file():
        ok = False
        rows.append(f"| {voc} | missing | missing | missing |")
        continue
    data = json.loads(run_path.read_text(encoding="utf-8"))
    vals = []
    for k in fields:
        v = data.get(k)
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            count += 1
            vals.append(str(v))
            if k == "peak_rss_bytes":
                max_rss = max(max_rss, int(v))
            elif k == "peak_tmp_bytes":
                max_tmp = max(max_tmp, int(v))
        else:
            ok = False
            vals.append("null" if v is None else str(v))
    rows.append(f"| {voc} | {vals[0]} | {vals[1]} | {vals[2]} |")

Path(sys.argv[2]).write_text("\n".join(rows) + "\n", encoding="utf-8")
print(f"{count}/15 numeric (max_rss_bytes={max_rss}, max_tmp_bytes={max_tmp})")
sys.exit(0 if ok else 1)
' "$work/r6" "$work/r6_table.md" 2>>"$work/logs/R6.log") && $r6_ok; then
    RESULT[R6]="PASS"
else
    RESULT[R6]="FAIL"
fi

if [[ -n "$r3_bench_rss" ]]; then
    DETAIL[R6]="${r6_summary:-see R6.log}; bench.sh max_rss_kb: $r3_bench_rss"
else
    DETAIL[R6]="${r6_summary:-see R6.log}; bench.sh not run"
fi

# R7: cargo test count and Python test count not lower than at the previous milestone
counts_file="benchmarks/test_counts.json"
if [[ ! -f "$counts_file" ]]; then
    counts_file="$root/benchmarks/test_counts.json"
fi

if r7_out=$(uv run python -c '
import json, re, sys
from pathlib import Path

g1 = Path(sys.argv[1]).read_text(encoding="utf-8", errors="replace")
g3 = Path(sys.argv[2]).read_text(encoding="utf-8", errors="replace")
ref = json.loads(Path(sys.argv[3]).read_text(encoding="utf-8"))

cargo_counts = [
    int(m.group(1))
    for m in re.finditer(r"^test result:.*?(\d+)\s+passed\b", g1, re.MULTILINE)
]
cargo_total = sum(cargo_counts)

pytest_matches = re.findall(r"(\d+)\s+passed\b[^\n]*\bin\s+[0-9.]+s", g3)
pytest_total = int(pytest_matches[-1]) if pytest_matches else 0

base_cargo = int(ref["cargo"])
base_pytest = int(ref["pytest"])
milestone = ref.get("milestone", "prev")

print(
    f"cargo={cargo_total} (>={base_cargo}), "
    f"pytest={pytest_total} (>={base_pytest}) vs {milestone}"
)
sys.exit(0 if cargo_total >= base_cargo and pytest_total >= base_pytest else 1)
' "$work/logs/G1.log" "$work/logs/G3.log" "$counts_file" 2>"$work/logs/R7.log"); then
    RESULT[R7]="PASS"
else
    RESULT[R7]="FAIL"
fi
DETAIL[R7]="${r7_out:-failed to parse test counts (see R7.log)}"

# Copy benchmark artifacts from the clone and write benchmarks/release_report.md
mkdir -p "$root/benchmarks"
for f in results.tsv environment.txt accuracy.md accuracy.json caller_comparison.md results-lineages.tsv; do
    if [[ -f "$work/clone/benchmarks/$f" ]]; then
        cp -f "$work/clone/benchmarks/$f" "$root/benchmarks/$f"
    fi
done

acc_table=""
if [[ -f "$work/clone/benchmarks/accuracy.md" ]]; then
    acc_table=$(awk '/^\|/' "$work/clone/benchmarks/accuracy.md")
fi

sim_table=""
if [[ -f "$work/clone/benchmarks/caller_comparison.md" ]]; then
    sim_table=$(awk '
        /^## Simulated classes/ { in_sim = 1; next }
        /^## / && in_sim { exit }
        in_sim && /^\|/ { print }
    ' "$work/clone/benchmarks/caller_comparison.md")
fi

utc_now=$(date -u +%FT%TZ)
commit_sha=$(git -C "$work/clone" rev-parse --short HEAD)
kernel=$(uname -srm)
cpu=$(awk -F': ' '/^model name/ { print $2; exit }' /proc/cpuinfo || true)
cores=$(nproc)
memory=$(awk '/^MemTotal:/ { sub(/^MemTotal:[[:space:]]*/, ""); print; exit }' /proc/meminfo || true)
uv_ver=$(uv --version)
cargo_ver=$(cargo --version)

{
    printf '# GRAMEP Release Gate Report\n\n'
    printf -- '- Date (UTC): %s\n' "$utc_now"
    printf -- '- Commit: %s\n' "$commit_sha"
    printf -- '- Kernel: %s\n' "$kernel"
    printf -- '- CPU: %s\n' "${cpu:-unknown}"
    printf -- '- Cores: %s\n' "$cores"
    printf -- '- Memory: %s\n' "${memory:-unknown}"
    printf -- '- uv: %s\n' "$uv_ver"
    printf -- '- cargo: %s\n\n' "$cargo_ver"

    printf '| Gate | Requirement | Result | Details |\n'
    printf '|---|---|---|---|\n'
    for gate in R1 R2 R3 R4 R5 R6 R7; do
        printf '| %s | %s | %s | %s |\n' \
            "$gate" "${REQ[$gate]}" "${RESULT[$gate]}" "${DETAIL[$gate]}"
    done

    printf '\n## R3 benchmark\n\n'
    if $skip_bench; then
        printf 'Skipped (`--skip-bench`).\n'
    else
        printf 'VOCs (`data/VOCs`, %s runs):\n\n```text\n' "$runs"
        awk '/^version[[:space:]]/, 0' "$work/logs/R3.log"
        printf '```\n'
        if [[ -n "$lineages_dir" ]]; then
            printf '\nLineages (`%s`, %s runs):\n\n```text\n' "$lineages_dir" "$runs"
            awk '/^version[[:space:]]/, 0' "$work/logs/R3-lineages.log"
            printf '```\n'
        else
            printf '\nPaper lineage files were not run.\n'
        fi
    fi

    printf '\n## R4 accuracy\n\n'
    if [[ -n "$acc_table" ]]; then
        printf '### Simulated substitutions and indels (`simulate_accuracy.py`)\n\n'
        printf '%s\n\n' "$acc_table"
    else
        printf 'No `accuracy.md` table generated.\n\n'
    fi
    if [[ -n "$sim_table" ]]; then
        printf '### Simulated comparison (`compare_callers.py`)\n\n'
        printf '%s\n' "$sim_table"
    else
        printf 'No `caller_comparison.md` simulated table generated.\n'
    fi

    printf '\n## R6 resources\n\n'
    if [[ -f "$work/r6_table.md" ]]; then
        cat "$work/r6_table.md"
    else
        printf 'No R6 resource table generated.\n'
    fi
    if [[ -n "$r3_bench_rss" ]]; then
        printf '\n`bench.sh` max_rss_kb: %s\n' "$r3_bench_rss"
    fi

    printf '\nVersion stays 1.3.0. Release needs the maintainer'\''s sign-off (T11.7); large-genome benchmarks with real data are pending.\n'
} >"$root/benchmarks/release_report.md"

printf '| Gate | Requirement | Result | Details |\n'
printf '|---|---|---|---|\n'
for gate in R1 R2 R3 R4 R5 R6 R7; do
    printf '| %s | %s | %s | %s |\n' \
        "$gate" "${REQ[$gate]}" "${RESULT[$gate]}" "${DETAIL[$gate]}"
done

has_fail=0
has_skip=0
for gate in R1 R2 R3 R4 R5 R6 R7; do
    case "${RESULT[$gate]}" in
        FAIL) has_fail=1 ;;
        SKIPPED) has_skip=1 ;;
    esac
done
if [[ "$has_fail" -eq 1 ]]; then
    exit 1
elif [[ "$has_skip" -eq 1 ]]; then
    exit 3
else
    exit 0
fi
