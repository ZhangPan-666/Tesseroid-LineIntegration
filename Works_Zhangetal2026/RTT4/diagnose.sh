# Sourced by run.pbs within the allocation.
cases="$out/Cases.tsv"
printf 'case\tstatus\tlauncher_rc\twall_s\tseen\tfinalize_enter\tfinalize_ok\tchild_exit_0\tdata\truntime\tobservation\tprogram_s\tlocal_progress\n' > "$cases"
programs=(Work1_MassShellIntegrationMPI check-rtt2)
trace_flags=(-include "$root/exit_trace.h")
if [[ $mode == diagnose ]]; then programs+=(progress_probe); else trace_flags+=(-DRTT4_EXIT_ONLY); fi
for program in "${programs[@]}"; do
    mpiicpc -O2 -g -std=c++17 -fp-model strict -no-ftz -DTLI_ENABLE_MPI "${trace_flags[@]}" "$program.cpp" -o "$tmp/$program"
done
mpiicpc -O2 -std=c++17 validate_output.cpp -o "$tmp/validate_output"
read -r sample_points < <(od -An -td4 -N4 -- observations_7200.bin)
[[ $sample_points -gt 0 && $(stat -c %s -- observations_7200.bin) == $((4 + 24*sample_points)) ]]
grids=(0.1)
if [[ $mode == verify ]]; then grids+=(0.05); fi
for grid in "${grids[@]}"; do
    { head -c "-$((4 + 24*241001))" -- "$root/MSIG_${grid}.ForPar"; cat "$root/observations_7200.bin"; } > "$tmp/sample-$grid.ForPar"
done
sample="$tmp/sample-0.1.ForPar"
(cd "$tmp" && sha256sum "${programs[@]}" sample-*.ForPar) > "$out/ExecutablesAndInput.sha256"

# Each case owns a durable working directory. Failure of one launcher must not skip the next.
run_case() {
    local name=$1 kind=$2 limit=$3 program=$4 arg=$5 dir="$out/$1"
    local rc=0 start=$SECONDS wall status data=NA version counts seen ent ret exited
    local observe=${6:-wait} location program_s=NA progress=NA
    local -a start_cmd files wrapper
    wrapper=(bash "$root/watch_rank.sh" "$dir" "$kind" "$ranks")
    if [[ $observe == exec ]]; then wrapper+=(--exec); fi
    if [[ $kind == srun ]]; then
        start_cmd=(srun "--mpi=${SLURM_MPI_TYPE:-pmi2}" "--ntasks=$ranks" --cpus-per-task=1 --cpu-bind=cores --kill-on-bad-exit=1)
    else
        start_cmd=(env I_MPI_HYDRA_BOOTSTRAP=slurm "$hydra" -n "$ranks")
    fi
    mkdir -p -- "$dir/raw"
    if [[ $program == Work1_MassShellIntegrationMPI ]]; then ln -s -- "$sample" "$dir/MSIG.ForPar"; fi
    printf '%s\t%s\t%s\n' "$(date -u +%FT%TZ)" "$name" "$dir/Step.log" > "$out/Active.txt"
    printf 'START %s | limit %ss | live log %s/Step.log\n' "$name" "$limit" "$dir"
    printf 'start=%s\ncommand=' "$(date -u +%FT%TZ)" > "$dir/Launcher.txt"
    printf '%q ' "${start_cmd[@]}" "${wrapper[@]}" "$tmp/$program" "$arg" >> "$dir/Launcher.txt"
    printf '\n' >> "$dir/Launcher.txt"
    local step_pid follow_pid=''
    : > "$dir/Step.log"
    (cd -- "$dir" && exec timeout -k 15s "${limit}s" "${start_cmd[@]}" "${wrapper[@]}" "$tmp/$program" "$arg") > "$dir/Step.log" 2>&1 &
    step_pid=$!
    if [[ $program == Work1_MassShellIntegrationMPI ]]; then
        tail -n +1 --pid="$step_pid" -f "$dir/Step.log" &
        follow_pid=$!
    fi
    wait "$step_pid" || rc=$?
    if [[ -n $follow_pid ]]; then wait "$follow_pid" || :; fi
    wall=$((SECONDS-start))
    printf 'end=%s\nlauncher_rc=%d\nwall_s=%d\n' "$(date -u +%FT%TZ)" "$rc" "$wall" >> "$dir/Launcher.txt"
    files=("$dir"/raw/*.log)
    if [[ ! -e ${files[0]} ]]; then files=(/dev/null); fi
    counts=$(awk -v n="$ranks" -v ranksfile="$dir/RanksExit.tsv" -v eventsfile="$dir/RankEvents.tsv" -f "$root/rank_summary.awk" "${files[@]}")
    read -r seen ent ret exited <<< "$counts"
    version=$(sed -n 's/^\[runtime\] //p' "$dir/Step.log" | head -n1)
    version=${version//$'\t'/ }
    if [[ $program == Work1_MassShellIntegrationMPI ]]; then
        data=INVALID_OR_MISSING
        if "$tmp/validate_output" all20 "$sample_points" "$dir/ResultG.dat" "$sample" "$dir/Step.log" > "$dir/Validation.txt" 2>&1; then
            read -r program_s < "$dir/Validation.txt"
            data=$(sha256sum "$dir/ResultG.dat"); data=${data%% *}
        fi
        if [[ $mode == verify ]]; then
            progress=FAIL
            if awk -v n="$(((sample_points+ranks-1)/ranks))" '
                BEGIN { for(i=0;i<=n;++i) {p=int(100*i/n); if (!(p in done)) {at[++k]=i; done[p]=1}} }
                /^\[progress/ {
                    split($6, pts, "/"); got++
                    if ($2!="rank" || $3!="0]" || $4!=int(100*at[got]/n)"%" ||
                        pts[1]!=at[got] || pts[2]!=n || $7!="local") bad=1
                }
                END {exit (bad || got!=k)}' "$dir/Step.log"; then progress=PASS; fi
        fi
        rm -- "$dir/MSIG.ForPar"
    elif [[ $program == check-rtt2 ]]; then
        data=INVALID_OR_MISSING
        if grep -Fxq "Verified 3 points, 20 components, $ranks ranks, maximum time" "$dir/Step.log" &&
           grep -Fxq "Verified 241001 points, 20 components, $ranks ranks, maximum time" "$dir/Step.log"; then data=VERIFIED; fi
    fi
    awk -F '\t' 'BEGIN {OFS="\t"; print "host","seen","finalize_enter","finalize_ok","child_exit_0"}
      NR>1 {h=($2==""?"UNMAPPED":$2); n[h]++; en[h]+=$8; re[h]+=$9; ex[h]+=($10=="0")}
      END {for(h in n) print h,n[h],en[h],re[h],ex[h]}' "$dir/RanksExit.tsv" > "$dir/ByHost.tsv"
    status=FAIL
    if (( rc==124 || rc==137 )); then status=TIMEOUT_OR_KILL; fi
    if (( rc==0 && seen==ranks && ent==ranks && ret==ranks )) &&
       [[ $data != INVALID_OR_MISSING && $progress != FAIL && -n $version && ( $observe == exec || $exited == "$ranks" ) ]]; then status=PASS; fi
    if (( seen<ranks )); then location=INCOMPLETE_LAUNCH_OR_TRACE
    elif (( ent<ranks )); then location=BEFORE_FINALIZE_ON_SOME_RANKS
    elif (( ret<ranks )); then location=FINALIZE_RETURN_MISSING
    elif [[ $observe == wait ]] && (( exited<ranks )); then location=AFTER_FINALIZE_CHILD_EXIT_UNCONFIRMED
    elif (( rc!=0 )); then location=ALL_RECORDED_LAUNCHER_NONZERO
    elif [[ $status != PASS ]]; then location=VALIDATION_OR_RUNTIME_RECORD
    else location=COMPLETED; fi
    printf 'observation=%s\nmode=%s\n' "$location" "$observe" >> "$dir/Launcher.txt"
    if [[ $observe == exec ]]; then exited=NA; fi
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$status" "$rc" "$wall" "$seen" "$ent" "$ret" "$exited" "$data" "${version:-UNKNOWN}" "$location" "$program_s" "$progress" >> "$cases"
    printf 'END %s | %s | finalize entered %d returned %d | children exited OK %s/%d | launcher rc %d\n' "$name" "$status" "$ent" "$ret" "$exited" "$ranks" "$rc"
    # Late or interrupted writers keep their original files on failed steps.
    if [[ $status == PASS ]] && tar -czf "$dir/Raw.tar.gz" -C "$dir" raw; then rm -rf -- "$dir/raw"; fi
}

if [[ $mode == verify ]]; then
    stage=verify-gather
    run_case static-gather srun 120 check-rtt2 static
    if ! awk -F '\t' 'END {exit ($2!="PASS")}' "$cases"; then
        echo 'static_gather=FAIL' | tee -a "$verdict"; return 1
    fi
    for pair in 1 2; do
        if (( pair==2 )); then grids=(0.05 0.1); fi
        for grid in "${grids[@]}"; do
            stage="pair$pair-$grid"
            sample="$tmp/sample-$grid.ForPar"
            run_case "$stage" srun 1200 Work1_MassShellIntegrationMPI static
        done
    done
    stage=verify_complete
    printf '%s\tdone\n' "$(date -u +%FT%TZ)" > "$out/Active.txt"
    awk -F '\t' '$1~/^pair/ {
        split($1,key,"-"); grid=key[2]
        printf "%s=%s mpi_returned=%s child_exit_0=%s program_s=%s wall_s=%s local_progress=%s\n",$1,$2,$7,$8,$12,$4,$13
        if ($2!="PASS" || $12+0<=0) {bad++; next}
        runs[grid]++; t[key[1],grid]=$12+0
        if (runs[grid]==1) hash[grid]=$9
        else if (hash[grid]!=$9) different[grid]=1
    } END {
        for(i=1;i<=2;++i) {
            g=(i==1?"0.1":"0.05")
            result=(runs[g]!=2?"INCOMPLETE":different[g]?"DIFFERENT":"IDENTICAL")
            print "repeat_" g "=" result
            if (result!="IDENTICAL") bad++
        }
        if (!bad) for(i=1;i<=2;++i) {
            p="pair" i; fine=t[p,"0.05"]; coarse=t[p,"0.1"]
            printf "%s_ratio_0.05_over_0.1=%.4f\n",p,fine/coarse
            slower+=(fine>coarse); faster+=(fine<coarse)
        }
        print "grid_order=" (bad?"UNVERIFIED":slower==2?"FINE_SLOWER_TWICE":faster==2?"FINE_FASTER_TWICE":"INCONCLUSIVE")
        print "verification=" (bad?"FAIL":"PASS"); exit (bad!=0)
    }' "$cases" | tee -a "$verdict"
    return
fi

suite() {
    local suite_id=$1 hydra='' dir candidate kind run
    if [[ -n ${I_MPI_ROOT:-} ]]; then
        for candidate in "$I_MPI_ROOT/bin/mpiexec.hydra" "$I_MPI_ROOT/intel64/bin/mpiexec.hydra"; do
            if [[ -x $candidate ]]; then hydra=$candidate; break; fi
        done
    fi
    if [[ ! $hydra ]]; then
        dir=$(dirname "$(command -v mpiicpc)")
        if [[ -x $dir/mpiexec.hydra ]]; then hydra=$dir/mpiexec.hydra; fi
    fi
    if [[ ! $hydra ]] && candidate=$(command -v mpiexec.hydra); then
        if "$candidate" -V 2>&1 | grep -i 'Intel' >/dev/null; then hydra=$candidate; fi
    fi
    {
        srun --version; command -v mpiicpc || :; mpiicpc -show || :
        printf 'Hydra=%s\n' "${hydra:-unavailable}"
        ldd "$tmp/progress_probe"
        env | grep -E '^(I_MPI_(ROOT|PMI_LIBRARY|HYDRA_BOOTSTRAP|FABRICS|OFI_PROVIDER|PIN|PIN_DOMAIN|PIN_PROCESSOR_LIST)=|FI_PROVIDER=|SLURM_MPI_TYPE=|SLURM_JOB_NODELIST=|SLURM_TASKS_PER_NODE=|LD_LIBRARY_PATH=)' | sort
    } > "$out/$suite_id-environment.txt" 2>&1
    if [[ ! $hydra ]]; then echo "${suite_id}_hydra=SKIP (Intel Hydra unavailable)" | tee -a "$verdict"; fi
    local -a order
    for run in 1 2; do
        order=(srun hydra); if (( run==2 )); then order=(hydra srun); fi
        for kind in "${order[@]}"; do
            if [[ $kind == hydra && ! $hydra ]]; then continue; fi
            if (( run==1 )); then
                run_case "$suite_id-$kind-clean" "$kind" 120 progress_probe off
                run_case "$suite_id-$kind-gather" "$kind" 120 check-rtt2 static
            fi
            run_case "$suite_id-$kind-progress-$run" "$kind" 120 progress_probe on
        done
    done
    for kind in srun hydra; do
        if [[ $kind == hydra && ! $hydra ]]; then continue; fi
        run_case "$suite_id-$kind-exec" "$kind" 120 progress_probe on exec
        run_case "$suite_id-$kind-sample" "$kind" 540 Work1_MassShellIntegrationMPI static
    done
    if [[ -n $hydra ]]; then
        paste "$out/$suite_id-srun-clean/RanksExit.tsv" "$out/$suite_id-hydra-clean/RanksExit.tsv" |
            awk -F '\t' 'NR>1 && $2!="" && $14!="" {
                matched++; if ($2!=$14) host++; else if ($4!=$16) mask++
            } END {printf "paired_ranks=%d different_host=%d same_host_different_cpu_mask=%d\n", matched, host, mask}' > "$out/$suite_id-placement.txt"
    fi
}
stage=mpi_diagnosis
scontrol show job "$SLURM_JOB_ID" > "$out/Allocation.txt" 2>&1 || :
suite current
if type module >/dev/null 2>&1; then (module -t avail 2>&1 | grep -iE 'mpi|oneapi|intel' || :) > "$out/AvailableModules.txt"; fi
alt=${RTT4_ALT_MPI_ENV:-/opt/intel/oneapi/mpi/latest/env/vars.sh}
if [[ -r $alt ]]; then
    (
        set +u
        if ! source "$alt"; then
            echo "alternate_runtime=SKIP (environment setup failed: $alt)" | tee -a "$verdict"
            exit 0
        fi
        set -u
        suite alternate
    )
else
    echo "alternate_runtime=SKIP (environment unavailable: $alt)" | tee -a "$verdict"
fi
stage=diagnosis_complete
printf '%s\tdone\n' "$(date -u +%FT%TZ)" > "$out/Active.txt"
if command -v sacct >/dev/null; then
    timeout 10s sacct -j "$SLURM_JOB_ID" -P --format=JobID,State,ExitCode,Elapsed,NodeList > "$out/Accounting.txt" 2>&1 || :
fi
awk -F '\t' 'NR>1 {
    print $1 "=" $2 " | seen=" $5 " entered=" $6 " returned=" $7 " exited=" $8 " launcher_rc=" $3 " observation=" $11
    if ($2!="PASS") bad++
    if ($1~/sample$/ && length($9)==64) {
        if (digest && $9!=digest) mismatch=1
        digest=$9; samples++
    }
    if ($10!="UNKNOWN" && !versions[$10]++) nv++
} END {
    print "observed_mpi_versions=" nv+0
    print "validated_sample_comparison=" (samples<2?"INSUFFICIENT":mismatch?"DIFFERENT":"IDENTICAL")
    print "failed_cases=" bad+0
    exit (bad || mismatch) ? 1 : 0
}' "$cases" | tee -a "$verdict"
