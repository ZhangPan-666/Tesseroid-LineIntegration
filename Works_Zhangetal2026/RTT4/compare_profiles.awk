# Usage: awk -v ranks=N -v points=N -v phase=... -v pair=... -f compare_profiles.awk \
#        Timings.csv coarse.Ranks.tsv fine.Ranks.tsv <(paste coarse.Points.tsv fine.Points.tsv)
BEGIN { FS = "\t"; grid[1] = "0.1"; grid[2] = "0.05" }
function fail(msg) {
    print "Invalid RTT4 profile: " FILENAME ":" FNR ": " msg > "/dev/stderr"
    bad = 1
    exit 1
}
function number(x) { return x ~ /^-?[0-9]+([.][0-9]+)?([eE][-+]?[0-9]+)?$/ }
function absval(x) { return x < 0 ? -x : x }
function tol(x) { return 0.000002 + 1e-9 * x }
{ gsub(/\r/, "") }
FILENAME == ARGV[1] {
    split($0, t, ",")
    if (t[1] == phase && t[2] == pair && t[10] == schedule)
        measured[t[4]] = t[7] + 0
    next
}
FILENAME == ARGV[2] || FILENAME == ARGV[3] {
    if (FNR == 1) next
    g = (FILENAME == ARGV[2] ? 1 : 2)
    r = $1 + 0
    expected = int(points / ranks) + (r < points % ranks)
    if (NF != 15 || r != nr[g]+0 || $1 !~ /^[0-9]+$/ || $2 == "" || r >= ranks ||
        $4 !~ /^[0-9]+$/ || $3 !~ /^-?[0-9]+$/ || ($4==0 ? $3!=-1 : ($3<0 || $3>=points)))
        fail("rank partition")
    if (schedule=="static" && ($4!=expected || ($4>0 && $3!=assigned[g]+0))) fail("static partition")
    if (schedule=="staggered" && ($4!=expected || ($4>0 && $3!=r))) fail("staggered partition")
    if (schedule=="dynamic" && ranks>1 && r==0 && $4!=0) fail("dispatcher owns points")
    for (j = 5; j <= 15; j++) if (!number($j) || $j < 0) fail("rank timer")
    if (absval($5+$7-$8) > tol($11) || absval($8+$10-$11) > tol($11) ||
        $6 > $5+tol($11) || $9 > $10+tol($11) || $12+$13 > $7+tol($11) ||
        $14 > $10+tol($11) || $15 > $11+tol($11)) fail("rank timers do not reconcile")
    nr[g]++
    assigned[g] += $4
    host[g,r]=$2; first[g,r]=$3; count[g,r]=$4
    setup[g,r]=$5; bcast[g,r]=$6; loop[g,r]=$7; ready[g,r]=$8
    wait1[g,r]=$9; post[g,r]=$10; total[g,r]=$11; work[g,r]=$12; requests[g,r]=$13
    if (!r || $12+0 > work[g,looprank[g]]+0) looprank[g]=r
    if (!r || $8+0 > ready[g,readyrank[g]]+0) readyrank[g]=r
    if (!r || $11+0 > total[g,endrank[g]]+0) endrank[g]=r
    next
}
FNR == 1 { next }
{
    if (NF != 28) fail("paired point row is incomplete")
    for (j=1; j<=5; j++) if (j!=2 && $j != $(14+j)) fail("paired point or coordinates differ")
    id=$1+0
    if ($1 !~ /^[0-9]+$/ || id != np+0) fail("point sequence")
    keep = chosen(1,$2) || chosen(2,$16)
    for (j=3; j<=5; j++) if (!number($j)) fail("point coordinate")
    for (g=1; g<=2; g++) {
        off=(g-1)*14
        r=$(off+2)+0
        if ($(off+2) !~ /^[0-9]+$/ || r>=ranks ||
            (!seen[g,r] && id!=first[g,r]) ||
            (schedule=="static" && id!=first[g,r]+seen[g,r]) ||
            (schedule=="staggered" && int(id/ranks)!=seen[g,r]+0)) fail("point ownership")
        seen[g,r]++
        if (chosen(g,r)) selected[g,r,++nselected[g,r]]=id
        for (j=6; j<=14; j++) {
            v=$(off+j)
            if (!number(v) || v < 0 || (j>=9 && v !~ /^[0-9]+$/)) fail("point timer or work counter")
        }
        near_s=$(off+6); center_s=$(off+7); far_s=$(off+8)
        if (center_s > near_s+tol(near_s) || $(off+11)>$(off+10) || $(off+14)>$(off+13))
            fail("inconsistent point measurements")
        near[g,r]+=near_s; center[g,r]+=center_s; far[g,r]+=far_s
        evals[g]+=$(off+9); calls[g]+=$(off+10); failed[g]+=$(off+11)
        batches[g]+=$(off+12); rectangles[g]+=$(off+13); capped[g]+=$(off+14)
        if (keep) {
            detail[g,id]=sprintf("  point=%d rank=%d lon=%.10g lat=%.10g near_s=%.6f center_s=%.6f far_s=%.6f center_evals=%s far_batches=%s cap_hits=%s/%s",
                                  id,r,$3,$4,near_s,center_s,far_s,$(off+9),$(off+12),$(off+14),$(off+13))
        }
    }
    delta=($6+$8)-($20+$22)
    slower_points += (delta>0)
    if (!np || delta>max_delta) {
        max_delta=delta
        gain=sprintf("point=%d ranks=%d/%d lon=%.10g lat=%.10g kernel_delta_s=%.6f center_delta_s=%.6f other_near_delta_s=%.6f far_delta_s=%.6f center_evals=%s/%s far_batches=%s/%s",
                     id,$2,$16,$3,$4,delta,$7-$21,($6-$7)-($20-$21),$8-$22,$9,$23,$12,$26)
    }
    np++
}
function chosen(g,r) {return r == looprank[g] || r == readyrank[g] || r == endrank[g]}
function rank_line(g,r,label) {
    printf "  %s rank=%d host=%s first=%d points=%d setup_s=%.6f broadcast_s=%.6f compute_s=%.6f request_s=%.6f near_s=%.6f center_s=%.6f far_s=%.6f first_barrier_s=%.6f collect_cleanup_s=%.6f program_s=%.6f\n",
           label,r,host[g,r],first[g,r],count[g,r],setup[g,r],bcast[g,r],work[g,r],requests[g,r],near[g,r],center[g,r],far[g,r],wait1[g,r],post[g,r],total[g,r]
}
function point_list(g,r,    i,k) {
    for (k=1; k<=nselected[g,r]; k++) {
        i=selected[g,r,k]
        print "   grid=" grid[g], detail[g,i]
        print "   matched_grid=" grid[3-g], detail[3-g,i]
    }
}
END {
    if (bad) exit 1
    if (np != points) fail("point coverage")
    for (g=1; g<=2; g++) {
        z=endrank[g]
        if (nr[g] != ranks || assigned[g] != points || !(grid[g] in measured) ||
            absval(measured[grid[g]]-total[g,z])>tol(total[g,z])) fail("rank coverage or benchmark maximum")
        for (r=0; r<ranks; r++) {
            if (seen[g,r]+0 != count[g,r]) fail("rank and point counts differ")
            if (near[g,r]+far[g,r] > work[g,r]+tol(work[g,r])) fail("point times exceed computation")
            sumloop[g]+=work[g,r]; sumnear[g]+=near[g,r]; sumcenter[g]+=center[g,r]; sumfar[g]+=far[g,r]
            close_ranks[g]+=(count[g,r]>0 && work[g,r] >= 0.9*work[g,looprank[g]])
        }
    }
    prefix=phase (schedule=="static" ? "" : "_" schedule)
    printf "\n%s pair %d | differences are 0.1 deg minus 0.05 deg (seconds)\n",prefix,pair
    for (g=1; g<=2; g++) {
        c=looprank[g]; a=readyrank[g]; z=endrank[g]
        printf "grid=%s ranks=%d points=%d program_s=%.6f mean_compute_s=%.6f max_compute_s=%.6f ranks_at_or_above_90pct_max=%d\n",
               grid[g],ranks,points,total[g,z],sumloop[g]/(ranks-(schedule=="dynamic" && ranks>1)),work[g,c],close_ranks[g]
        printf "  all_points_rank_seconds near=%.6f center_in_near=%.6f far=%.6f center_evals=%.0f center_unconverged/calls=%.0f/%.0f far_batches=%.0f far_cap_hits/rectangles=%.0f/%.0f\n",
               sumnear[g],sumcenter[g],sumfar[g],evals[g],failed[g],calls[g],batches[g],capped[g],rectangles[g]
        rank_line(g,c,"longest_compute"); point_list(g,c)
        rank_line(g,a,"latest_ready")
        if (a!=c) point_list(g,a)
        rank_line(g,z,"max_program")
        if (z!=c && z!=a) point_list(g,z)
        rank_line(3-g,c,"same_compute_rank_on_other_grid")
        if (a!=c) rank_line(3-g,a,"same_ready_rank_on_other_grid")
        timing[g,1]=setup[g,a]-bcast[g,a]; timing[g,2]=bcast[g,a]
        timing[g,3]=center[g,a]; timing[g,4]=near[g,a]-center[g,a]; timing[g,5]=far[g,a]
        timing[g,6]=requests[g,a]; timing[g,7]=loop[g,a]-near[g,a]-far[g,a]-requests[g,a]
        timing[g,8]=total[g,z]-ready[g,a]
    }
    gap=total[1,endrank[1]]-total[2,endrank[2]]
    split("setup_other broadcast center other_near far reassign_wait other_loop after_latest_ready",names," ")
    printf "program_gap_s=%.6f",gap
    for (j=1; j<=8; j++) {
        d=timing[1,j]-timing[2,j]; accounted+=d; printf " %s=%+.6f",names[j],d
        if (j==1 || (gap>=0 ? d>lead_s : d<lead_s)) { lead=j; lead_s=d }
    }
    printf " residual=%+.9f\n",gap-accounted
    printf "points_with_coarse_kernel_slower=%d/%d; largest_coarse_minus_fine %s\n",slower_points,points,gain
    printf "largest_term_in_gap_direction=%s signed_seconds=%+.6f\n",(gap==0 ? "tie" : names[lead]),lead_s
    if (verdict != "") {
        printf "%s_pair%d_largest_term=%s\n",prefix,pair,(gap==0 ? "tie" : names[lead]) >> verdict
        for (g=1; g<=2; g++)
            printf "%s_pair%d_grid%s_slowest_compute=%d@%s\n",prefix,pair,grid[g],looprank[g],host[g,looprank[g]] >> verdict
        close(verdict)
    }
}
