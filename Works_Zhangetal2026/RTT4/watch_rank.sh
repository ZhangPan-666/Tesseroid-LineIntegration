#!/bin/bash
set -u
dir=$1
launcher=$2
export RTT4_SIZE=$3
shift 3
if [[ $launcher == hydra ]]; then
    rank=${PMI_RANK:-${PMI_ID:-${OMPI_COMM_WORLD_RANK:-}}}
else
    rank=${SLURM_PROCID:-${OMPI_COMM_WORLD_RANK:-}}
fi
if ! [[ $rank =~ ^[0-9]+$ ]] || (( rank >= RTT4_SIZE )); then
    echo "Missing or invalid $launcher rank on $HOSTNAME: '$rank'" >&2
    exit 76
fi
export RTT4_RANK=$rank RTT4_RECORD="$dir/raw/$rank.log"
( set -C; : > "$RTT4_RECORD" ) || exit 76
printf '%(%s)T\tstart\t%s\t%d\n' -1 "$HOSTNAME" "$$" >> "$RTT4_RECORD"
if [[ $1 == --exec ]]; then
    shift
    printf '%(%s)T\tchild\tpid\t%d\n' -1 "$$" >> "$RTT4_RECORD"
    exec "$@"
fi
"$@" &
child=$!
printf '%(%s)T\tchild\tpid\t%d\n' -1 "$child" >> "$RTT4_RECORD"
if (( rank == 0 || rank == RTT4_SIZE/2 || rank == RTT4_SIZE-1 )); then
    sampled=" "
    while kill -0 "$child" 2>/dev/null; do
        sleep 2
        if ! kill -0 "$child" 2>/dev/null; then break; fi
        age=$(( $(date +%s) - $(stat -c %Y "$RTT4_RECORD") ))
        if (( age < 35 )); then continue; fi
        read -r timestamp kind operation rest < <(tail -n1 "$RTT4_RECORD")
        case "$kind/$operation" in
            enter/MPI_Finalize) point=finalize ;;
            return/MPI_Finalize) point=after-finalize ;;
            enter/*|phase/progress-*) point=earlier ;;
            *) continue ;;
        esac
        if [[ $sampled == *" $point "* ]]; then continue; fi
        sampled+="$point "
        {
            printf 'host=%s rank=%s pid=%s idle_seconds=%s last=%s_%s\n' "$HOSTNAME" "$rank" "$child" "$age" "$kind" "$operation"
            cat "/proc/$child/status"
            for thread in "/proc/$child/task/"*; do
                printf '%s ' "${thread##*/}"; cat "$thread/wchan"; echo
            done
            if command -v gdb >/dev/null; then
                timeout -k 2s 8s gdb -nx -batch -ex 'set pagination off' -ex 'thread apply all bt 12' -p "$child"
            fi
        } > "$dir/stack-$rank-$point.txt" 2>&1
    done
fi
wait "$child"
rc=$?
printf '%(%s)T\texit\twait\t%d\n' -1 "$rc" >> "$RTT4_RECORD"
exit "$rc"
