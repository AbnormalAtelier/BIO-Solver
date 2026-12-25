#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
base="$PWD/benchmarks/implicit-momentum-sweep"
out="$base/literature"
mkdir -p "$out"
exe=$(mktemp)
trap 'rm -f "$exe"' EXIT
"${CC:-gcc}" -O2 -std=c99 -Wall -Wextra "$base/check_literature.c" -lm -o "$exe"
printf '%s\n' 'Re_L,method,x,U_inf,Cf,Cf_Blasius,Cf_error_pct,profile_max_error_pct_Uinf,profile_rms_error_pct_Uinf,dstar_full_height,dstar_Blasius,dstar_full_error_pct,dstar_cut_eta4,outer_tail_deficit,dstar_cut_local_edge,Utop_over_Uinf,Ucut_over_Uinf' \
    > "$out/stations.csv"
for reynolds in 1200 50000 100000 250000; do
    for method in main implicit-beta-0.25; do
        dir="$base/results-amg/Re-$reynolds/$method"
        if grep -q '^SIMPLE converged' "$dir/run.log" && [[ -f "$dir/result.vtk" ]]; then
            "$exe" "$base/nasa-blasius.dat" "$reynolds" "$method" "$dir/result.vtk" >> "$out/stations.csv"
        fi
    done
done
awk -F, '
    BEGIN { print "Re_L,method,max_Cf_error_pct,max_profile_error_pct_Uinf,max_full_height_dstar_error_pct" }
    NR > 1 {
        k=$1 SUBSEP $2
        if (!(k in seen)) { keys[++n]=k; seen[k]=1; re[k]=$1; method[k]=$2 }
        if ($7 > cf[k]) cf[k]=$7
        if ($8 > profile[k]) profile[k]=$8
        if ($12 > ds[k]) ds[k]=$12
    }
    END { for (i=1; i<=n; ++i) { k=keys[i]; printf "%s,%s,%.6f,%.6f,%.6f\n", re[k],method[k],cf[k],profile[k],ds[k] } }
' "$out/stations.csv" > "$out/summary.csv"
cat "$out/summary.csv"
