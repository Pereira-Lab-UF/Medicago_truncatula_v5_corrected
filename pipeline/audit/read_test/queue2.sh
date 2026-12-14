#!/bin/bash
cd /tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/illumina
E=https://ftp.sra.ebi.ac.uk/vol1/fastq
bash code/run_dataset2.sh HM101_R2 $E/SRR102/007/SRR1028837/SRR1028837_2.fastq.gz 0
bash code/run_dataset2.sh IBRC_R1  $E/DRR030/DRR030129/DRR030129_1.fastq.gz 0
bash code/run_dataset2.sh IBRC_R2  $E/DRR030/DRR030129/DRR030129_2.fastq.gz 0
echo QUEUE2_DONE
