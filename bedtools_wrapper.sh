    #! /usr/bin/sh

    echo "running bedtools intersect to find overlapping regions between repeatModeler and Pantera annotations"



    bedtools intersect -a GCA_951799975.1.repeatModeler.bed -b GCA_951799975.1.Pantera.bed | awk '{print $0"\t"$3-$2}' > GCA951799975.1intersect.with.length.bed

    echo "done"