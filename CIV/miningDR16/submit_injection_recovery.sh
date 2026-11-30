#!/bin/bash -l
# Submit from the project root, for example:
#   sbatch submit_injection_recovery.sh --first=1 --last=250000 --count=1000 \
#       --series=1 --min-zabs=2.5 --min-rew1548=0.5 --min-snr=3
# All row indices refer to the filtered-test sample. Series 2 excludes
# sightlines already sampled by series 1 in the same row range and targeting.
# Override resources with sbatch options if your cluster requires different limits.

#SBATCH --nodes=1
#SBATCH --ntasks=1
#   SBATCH --cpus-per-task=32
#SBATCH --mem=80G
#SBATCH --time=72:00:00
#     SBATCH --partition=intel
#     SBATCH --job-name=
#SBATCH --output=civ_inject_%j.out

set -euo pipefail

usage() {
    cat <<EOF
Usage: sbatch $0 --first=ROW --last=ROW [options]

Required options:
  --first=ROW                 First filtered-test row (inclusive)
  --last=ROW                  Last filtered-test row (inclusive)

Optional options:
  --count=N                   Number of injections (default: 5000)
  --series=N                  Series number (default: 1)
  --min-zabs=Z                Minimum injected absorber redshift
  --min-rew1548=ANGSTROM      Minimum injected C IV 1548 REW
  --min-snr=SNR               Minimum parent-spectrum S/N
  --resume[=1]                Resume the matching saved injection batch
  --coverage-gate=0|1         Doublet coverage gate (default: 1)
  --singlet-model=0|1          Singlet competition (default: 0)
  -h, --help                  Show this help

Options may use either --name=value or --name value. Underscores are also
accepted in place of hyphens for min_zabs, min_rew1548, and min_snr.
EOF
}

first_row=""
last_row=""
injection_count=5000
injection_series=1
min_zabs=""
min_rew1548=""
min_snr=""
resume=""
coverage_gate="${CIV_DOUBLET_COVERAGE_GATE:-1}"
singlet_model="${CIV_SINGLET_MODEL:-0}"

while (($#)); do
    argument="$1"
    shift
    has_inline_value=0
    if [[ "$argument" == *=* ]]; then
        option="${argument%%=*}"
        value="${argument#*=}"
        has_inline_value=1
    else
        option="$argument"
        value=""
    fi

    case "$option" in
        -h|--help)
            usage
            exit 0
            ;;
        --resume)
            if ((has_inline_value)); then
                resume="$value"
            else
                resume=1
                if (($#)) && [[ "$1" == 1 ]]; then
                    shift
                fi
            fi
            ;;
        *)
            if ((!has_inline_value)); then
                if (($# == 0)); then
                    echo "Missing value for $option." >&2
                    usage >&2
                    exit 2
                fi
                value="$1"
                shift
            fi
            case "$option" in
                --first|--first-row|--first-test-row) first_row="$value" ;;
                --last|--last-row|--last-test-row) last_row="$value" ;;
                --count|--injections) injection_count="$value" ;;
                --series) injection_series="$value" ;;
                --min-zabs|--min_zabs) min_zabs="$value" ;;
                --min-rew1548|--min_rew1548) min_rew1548="$value" ;;
                --min-snr|--min_snr) min_snr="$value" ;;
                --coverage-gate|--doublet-coverage-gate) coverage_gate="$value" ;;
                --singlet-model) singlet_model="$value" ;;
                *)
                    echo "Unknown option: $option" >&2
                    usage >&2
                    exit 2
                    ;;
            esac
            ;;
    esac
done

if [[ -z "$first_row" || -z "$last_row" ]]; then
    echo 'Both --first and --last are required.' >&2
    usage >&2
    exit 2
fi
for value in "$first_row" "$last_row" "$injection_count" "$injection_series"; do
    if [[ ! "$value" =~ ^[1-9][0-9]*$ ]]; then
        echo 'Row indices, count, and series must be positive integers.' >&2
        exit 2
    fi
done
for value_name in min_zabs min_rew1548 min_snr; do
    value="${!value_name}"
    if [[ -n "$value" && ! "$value" =~ ^[0-9]+([.][0-9]+)?$ ]]; then
        echo "${value_name} must be a nonnegative number." >&2
        exit 2
    fi
done
if [[ -n "$resume" && "$resume" != 1 ]]; then
    echo '--resume only accepts value 1.' >&2
    exit 2
fi
if (( first_row > last_row )); then
    echo '--first must not exceed --last.' >&2
    exit 2
fi
if (( injection_count > last_row - first_row + 1 )); then
    echo '--count cannot exceed the number of filtered-test rows in the requested range.' >&2
    exit 2
fi
if [[ "$coverage_gate" != 0 && "$coverage_gate" != 1 ]]; then
    echo '--coverage-gate must be 0 or 1.' >&2
    exit 2
fi
if [[ "$singlet_model" != 0 && "$singlet_model" != 1 ]]; then
    echo '--singlet-model must be 0 or 1.' >&2
    exit 2
fi

export CIV_INJECTION_START="$first_row"
export CIV_INJECTION_END="$last_row"
export CIV_INJECTION_COUNT="$injection_count"
export CIV_INJECTION_SERIES="$injection_series"
export CIV_INJECTION_MIN_ZABS="$min_zabs"
export CIV_INJECTION_MIN_REW1548="$min_rew1548"
export CIV_INJECTION_SNR_THRESHOLD="$min_snr"
export CIV_INJECTION_RESUME="$resume"
export CIV_DOUBLET_COVERAGE_GATE="$coverage_gate"
export CIV_SINGLET_MODEL="$singlet_model"
echo "Filtered-test rows: $first_row-$last_row; injections: $injection_count; series: $injection_series."
echo "Minimum absorber z: ${min_zabs:-none}; minimum REW1548: ${min_rew1548:-none}; minimum parent S/N: ${min_snr:-processor default}."
echo "Doublet coverage gate: $coverage_gate; singlet model competition: $singlet_model."
module load matlab
matlab -batch "run_script_dr16_fixed; exit"
