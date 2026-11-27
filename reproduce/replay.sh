#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1:-}" in
    quick|full) mode=$1 ;;
    *) printf 'Usage: sh replay.sh quick|full\n' >&2; exit 2 ;;
esac

if [ ! -f six-summand/class-rm48h-rep.txt ]; then
    printf '%s\n' 'Missing six-summand/class-rm48h-rep.txt. See "Get the catalogue" in the root README.md.' >&2
    exit 1
fi

second=six-summand
third=isotropic-spaces
fifth=contraction-ranks
if [ "$mode" = full ]; then
    python3 "$second/search_six_bound.py"
    python3 "$third/check_isotropic_six.py"
    python3 "$fifth/audit_rank_two.py"
    python3 "$fifth/audit_rank_four.py"
fi
python3 "$second/verify_six_bound_independent.py"
python3 "$fifth/verify_negative_audit.py"
python3 "$fifth/verify_certificates.py"
python3 verify_new.py
python3 six-summand/check_example_102.py
