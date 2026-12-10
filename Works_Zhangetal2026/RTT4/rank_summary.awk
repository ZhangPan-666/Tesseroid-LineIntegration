BEGIN {
    FS=OFS="\t"
    print "rank","host","child_pid","cpu_list","last_event","operation","value","entered_finalize","returned_ok","child_exit","barriers_entered","gathervs_entered" > ranksfile
}
FNR==1 {
    parts=split(FILENAME,path,"/"); id=path[parts]; sub(/\.log$/,"",id); id+=0
}
NF==4 {
    seen[id]=1
    if ($2=="start") host[id]=$3
    if ($2=="child") pid[id]=$4
    if ($2=="affinity") cpu[id]=$3
    if ($2=="enter" && $3=="MPI_Barrier") barriers[id]++
    if ($2=="enter" && $3=="MPI_Gatherv") gathers[id]++
    if ($2=="enter" && $3=="MPI_Finalize") entered[id]=1
    if ($2=="return" && $3=="MPI_Finalize" && $4=="0") returned[id]=1
    if ($2=="exit") {status[id]=$4; if ($4=="0") exited++}
    else if ($2!="child") {event[id]=$2; op[id]=$3; val[id]=$4}
    print id,$0 > eventsfile
}
END {
    for (i=0;i<n;++i) {
        print i,host[i],pid[i],cpu[i],seen[i]?event[i]:"MISSING",op[i],val[i],entered[i]+0,returned[i]+0,(i in status)?status[i]:"-",barriers[i]+0,gathers[i]+0 > ranksfile
        starts+=seen[i]; ent+=entered[i]; ret+=returned[i]
    }
    print starts+0,ent+0,ret+0,exited+0
}
