# 1. Create GenomeDir
```sh
cd ~/mutans_usa/02-star_map
STAR --runMode genomeGenerate \
	--genomeFastaFiles ~/rna_dohmain/03-star_map/homd_db/ALL_genomes.fna  \
	--runThreadN 100 \
	--sjdbGTFfile ~/rna_dohmain/03-star_map/homd_db/ALL_genomes.gtf \
	--genomeChrBinNbits 10 \
	--limitGenomeGenerateRAM 1493556046773 \
	--sjdbGTFfeatureExon CDS
```
# 2. Run star mapping on palmetto
```sh
#!/bin/bash

#SBATCH --job-name homdMap-SAMPLE
#SBATCH --nodes 1
#SBATCH --tasks-per-node 81
#SBATCH --cpus-per-task 1
#SBATCH --mem 750gb
#SBATCH --time 72:00:00
#SBATCH --output=%x.%j.out
#SBATCH --error=%x.%j.err

# load module
module add biocontainers star/2.7.10b

# move into scratch
cd /scratch/scrull/mutans_usa/

# run command
STAR --runThreadN 80 \
  --genomeDir /scratch/scrull/mutans_usa/GenomeDir \
  --readFilesIn <(gunzip -c SAMPLE.1.fastq.gz) <(gunzip -c SAMPLE.2.fastq.gz) \
  --outFileNamePrefix /scratch/scrull/mutans_usa/02-star_mapping/SAMPLE.homd \
  --outSAMtype BAM Unsorted \
  --outReadsUnmapped /scratch/scrull/mutans_usa/02-star_mapping/SAMPLE.homd.unmapped.bam \
  --quantMode TranscriptomeSAM GeneCounts \
  --alignIntronMax 1 \
  --chimOutType SeparateSAMold
```
Create a submit mapping job for each sample
```sh
# ls /scratch/scrull/mutans_usa/*ids  | sed 's/.filt.*//' | sed 's/.*usa\///' | while read line; do sed "s/SAMPLE/$line/g" example.sh > $line.sh ; done
ls /scratch/scrull/mutans_usa/*1.fastq.gz  | sed 's/.1.fastq.gz.*//' | sed 's/.*usa\///' | while read line; do sed "s/SAMPLE/$line/g" example.sh > $line.sh ; done
# submit
ls [1234567889]*sh | while read line; do sbatch $line; done
grep successfully *out | sed 's/homdMap-//' | sed 's/\..*/.sh/' | while read line; do mv $line $line.complete; done
grep TIME *err | sed 's/homdMap-//' | sed 's/\..*/.sh/' | sort | uniq  | while read line; do sbatch $line; done
```
# 3. Make feature counts
```sh
cd ~/mutans_usa/02-star_map
rsync -a scrull@hpcdtn02.rcd.clemson.edu:/scratch/scrull/mutans_usa/02-star_mapping/10PD_S8.homdAligned.out.bam ./ &
cat <(ls *filt* | sed 's/\..*//' | sort | uniq) <(ls *final.out | sed 's/\..*//' | sort | uniq) | sort | uniq -u
mkdir featurecounts
# ls *Aligned.out.bam | sed 's/Aligned.out.bam//' | while read line; do featureCounts -f -p -C -B -M -a ~/rna_dohmain/03-star_map/homd_db/ALL_genomes.gtf -o featurecounts/$line.out -T 60 $line\Aligned.out.bam -t CDS -g transcript_id; done

featureCounts -f -p -C -B -M -a /home/allie/domhain_RNAseq/03-star_map/homd_db/ALL_genomes.gtf -o featurecounts/53PDR_S34.homd.out -T 60 53PDR_S34.homdAligned.out.bam -t CDS -g transcript_id

ls *Aligned.out.bam | sed 's/Aligned.out.bam//' | parallel -j 2 \
'featureCounts -f -p -C -B -M \
  -a /home/allie/domhain_RNAseq/03-star_map/homd_db/ALL_genomes.gtf \
  -o featurecounts/{}.out \
  -T 30 \
  {}Aligned.out.bam \
  -t CDS -g transcript_id'
```
Combine outout
```sh
cd featurecounts
paste *out | grep -v "^#" | awk '{printf "%s\t", $1}{for (i=7;i<=NF;i+=7) printf "%s\t", $i; printf "\n"}' > read_counts.txt
# clean up sample names
sed 's/Aligned.out.bam//g' read_counts.txt | sed 's/.homd//g' | sed 's/_S[1234567890][1234567890]//g' > temp
mv temp read_counts.txt
```