/^C .* ok$/ {n++; if($2 in s)dup++; s[$2]=1; r4+=$3; r5+=$4; r6+=$5; mx[$7]++; nodes+=$8; comp+=$9}
END{printf "classes %d dup %d row4 %d row5 %d row6 %d complete %d nodes %.4e\n",n,dup,r4,r5,r6,comp,nodes; for(k in mx) print "  maxrows",k,mx[k]}
