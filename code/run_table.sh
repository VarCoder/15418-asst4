#!/usr/bin/env bash

set -uo pipefail

SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
BIN=${BIN:-"$SCRIPT_DIR/wireroute"}
INPUT_DIR=${INPUT_DIR:-"$SCRIPT_DIR/inputs/timeinput"}
INPUTS=${INPUTS:-"few medium abundant"}
NPS=${NPS:-"1 2 4 8 16 32 64 128"}
BS=${BS:-"1 4 16"}
REPS=${REPS:-3}
SA_ITERS=${SA_ITERS:-5}
RAW=${RAW:-"bench_raw_${SLURM_JOB_ID:-manual}_$(date +%Y%m%d_%H%M%S).txt"}

if [[ ! -x "$BIN" ]]; then
  printf 'Cannot find executable %s; build it first or set BIN.\n' "$BIN" >&2
  exit 1
fi

if [[ ! -d "$INPUT_DIR" ]]; then
  printf 'Input directory does not exist: %s\n' "$INPUT_DIR" >&2
  exit 1
fi

if [[ ! "$REPS" =~ ^[1-9][0-9]*$ || ! "$SA_ITERS" =~ ^[1-9][0-9]*$ ]]; then
  printf 'REPS and SA_ITERS must be positive integers.\n' >&2
  exit 1
fi

read -r -a input_list <<< "$INPUTS"
read -r -a process_list <<< "$NPS"
read -r -a batch_list <<< "$BS"

if ((${#input_list[@]} == 0 || ${#process_list[@]} == 0 || ${#batch_list[@]} == 0)); then
  printf 'INPUTS, NPS, and BS must each contain at least one value.\n' >&2
  exit 1
fi

for input in "${input_list[@]}"; do
  if [[ ! -f "$INPUT_DIR/${input}_wires.txt" ]]; then
    printf 'Missing input file: %s/%s_wires.txt\n' "$INPUT_DIR" "$input" >&2
    exit 1
  fi
done

for np in "${process_list[@]}"; do
  if [[ ! "$np" =~ ^[1-9][0-9]*$ ]]; then
    printf 'Invalid process count: %s\n' "$np" >&2
    exit 1
  fi
done

for batch in "${batch_list[@]}"; do
  if [[ ! "$batch" =~ ^[1-9][0-9]*$ ]]; then
    printf 'Invalid batch size: %s\n' "$batch" >&2
    exit 1
  fi
done

mkdir -p "$SCRIPT_DIR/outputs"
: > "$RAW"

printf 'input batch procs rep init_s comp_s cost valid\n' >> "$RAW"
printf 'Running on %s; inputs=%s; processes=%s; batches=%s; repetitions=%s\n' \
  "$(hostname)" "$INPUTS" "$NPS" "$BS" "$REPS" >&2

for input in "${input_list[@]}"; do
  for batch in "${batch_list[@]}"; do
    for np in "${process_list[@]}"; do
      for ((rep = 1; rep <= REPS; rep++)); do
        if output=$(srun --mpi=pmix --ntasks="$np" --kill-on-bad-exit=1 \
          "$BIN" -f "$INPUT_DIR/${input}_wires.txt" -b "$batch" -i "$SA_ITERS" 2>&1); then
          run_status=0
        else
          run_status=$?
        fi

        reported=$(printf '%s\n' "$output" |
          awk -F': ' '/Number of processes:/ { print $2; exit }')
        init=$(printf '%s\n' "$output" |
          awk -F': ' '/Initialization time \(sec\):/ { print $2; exit }')
        comp=$(printf '%s\n' "$output" |
          awk -F': ' '/Computation time \(sec\):/ { print $2; exit }')
        cost=$(printf '%s\n' "$output" |
          awk -F': ' '/Total cost:/ { print $2; exit }')
        if [[ "$output" == *'Validate Passed: no mismatches.'* &&
              "$reported" == "$np" && -n "$init" && -n "$comp" && -n "$cost" &&
              "$run_status" -eq 0 ]]; then
          valid=1
        else
          valid=0
          printf 'Run failed or validation/process-count check failed (input=%s batch=%s procs=%s rep=%s):\n%s\n' \
            "$input" "$batch" "$np" "$rep" "$output" >&2
        fi

        printf '%s %s %s %s %s %s %s %s\n' \
          "$input" "$batch" "$np" "$rep" "${init:--}" \
          "${comp:--}" "${cost:--}" "$valid" >> "$RAW"
        printf '%s B=%s np=%s rep=%s comp=%s valid=%s\n' \
          "$input" "$batch" "$np" "$rep" "${comp:--}" "$valid" >&2
      done
    done
  done
done

printf '\nMedian timings; speedups are relative to one process at the same batch size.\n'
awk -v inputs="$INPUTS" -v batches="$BS" -v processes="$NPS" '
  function median(values, count,    i, j, value) {
    for (i = 2; i <= count; i++) {
      value = values[i]
      for (j = i - 1; j >= 1 && values[j] > value; j--)
        values[j + 1] = values[j]
      values[j + 1] = value
    }
    return (count % 2) ? values[(count + 1) / 2] :
      (values[count / 2] + values[count / 2 + 1]) / 2
  }
  NR > 1 {
    key = $1 " " $2 " " $3
    seen[key]++
    if ($8 == 1) {
      count[key]++
      comp[key, count[key]] = $6
      total[key, count[key]] = $5 + $6
      cost[key, count[key]] = $7
    }
  }
  END {
    for (key in count) {
      for (i = 1; i <= count[key]; i++) {
        comp_values[i] = comp[key, i]
        total_values[i] = total[key, i]
        cost_values[i] = cost[key, i]
      }
      median_comp[key] = median(comp_values, count[key])
      median_total[key] = median(total_values, count[key])
      median_cost[key] = median(cost_values, count[key])
    }

    input_count = split(inputs, input_list, " ")
    batch_count = split(batches, batch_list, " ")
    process_count = split(processes, process_list, " ")
    printf "%-9s %5s %5s %10s %10s %13s %13s %11s %7s\n", \
      "input", "batch", "procs", "comp_s", "total_s", \
      "comp_speedup", "total_speedup", "cost", "valid"

    for (a = 1; a <= input_count; a++) {
      for (b = 1; b <= batch_count; b++) {
        base_key = input_list[a] " " batch_list[b] " 1"
        base_comp = median_comp[base_key]
        base_total = median_total[base_key]

        for (p = 1; p <= process_count; p++) {
          key = input_list[a] " " batch_list[b] " " process_list[p]
          if (count[key] == 0) {
            printf "%-9s %5s %5s %10s %10s %13s %13s %11s %7s\n", \
              input_list[a], batch_list[b], process_list[p], "-", "-", \
              "-", "-", "-", "0/" seen[key]
            continue
          }

          comp_speedup = (base_comp > 0) ? sprintf("%.2f", base_comp / median_comp[key]) : "-"
          total_speedup = (base_total > 0) ? sprintf("%.2f", base_total / median_total[key]) : "-"
          printf "%-9s %5s %5s %10.3f %10.3f %13s %13s %11.1f %4d/%d\n", \
            input_list[a], batch_list[b], process_list[p], \
            median_comp[key], median_total[key], comp_speedup, total_speedup, \
            median_cost[key], count[key], seen[key]
        }
        print ""
      }
    }
  }
' "$RAW"

printf 'Raw run data: %s\n' "$RAW"