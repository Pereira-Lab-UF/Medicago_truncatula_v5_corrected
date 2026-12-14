#!/bin/bash
cd /tmp/claude-0/-home-user-Medicago-truncatula-v5-fix-gene-description/42db0ce8-3a82-52b3-b347-bb7098d54a68/scratchpad/audit/illumina
E=https://ftp.sra.ebi.ac.uk/vol1/fastq
bash code/run_dataset.sh HM101_R1 $E/SRR102/007/SRR1028837/SRR1028837_1.fastq.gz 0
bash code/run_dataset.sh EMS_R1   $E/SRR846/009/SRR8468999/SRR8468999_1.fastq.gz 6000000000
bash code/run_dataset.sh HM101_R2 $E/SRR102/007/SRR1028837/SRR1028837_2.fastq.gz 0
bash code/run_dataset.sh IBRC_R1  $E/DRR030/DRR030129/DRR030129_1.fastq.gz 0
bash code/run_dataset.sh IBRC_R2  $E/DRR030/DRR030129/DRR030129_2.fastq.gz 0
bash code/run_dataset.sh JCVI_R1  $E/SRR965/SRR965430/SRR965430_1.fastq.gz 0
echo QUEUE_DONE
