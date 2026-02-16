# 1. Trime sequences on mufasa
```sh
cd ~/mutans_usa/raw
mkdir cutadapt
# run
ls *_R1_001.fastq.gz | sed 's/_R1_001.fastq.gz//' | parallel -j 4 'cutadapt \
    -a AGATCGGAAGAG \
    -A AGATCGGAAGAG \
    --nextseq-trim=20 \
    -o cutadapt/{}.1.trim.fastq.gz \
    -p cutadapt/{}.2.trim.fastq.gz \
    --trim-n \
    --minimum-length 100 \
    --max-n 0 \
    -q 30,30 \
    --cores=40 \
    {}_R1_001.fastq.gz \
    {}_R2_001.fastq.gz \
    > cutadapt/{}.trim.out 2>&1'
```
# 2. Remove human and ribosomal contamination
Download silva databases
```sh
cd ~/mutans_usa/
mkdir rRNA_map
cd rRNA_map
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138.1/Exports/SILVA_138.1_LSURef_NR99_tax_silva.fasta.gz
wget https://www.arb-silva.de/fileadmin/silva_databases/release_138.1/Exports/SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz
gzip -d SILVA_138.1_*
cat SILVA_138.1_LSURef_NR99_tax_silva.fasta SILVA_138.1_SSURef_NR99_tax_silva.fasta > silva_rRNA.fa
rm SILVA_138.1_*
```
Download human reference genome from mappint
```sh
cd ~/mutans_usa/
mkdir human_map
cd human_map
wget ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/GRCh38.p14.genome.fa.gz
gzip -d GRCh38.p14.genome.fa.gz
```
Index database for bowtie2
```sh
cd ~/mutans_usa/rRNA_map
bowtie2-build silva_rRNA.fa silva_rRNA.db
cd ~/mutans_usa/human_map
bowtie2-build GRCh38.p14.genome.fa GRCh38.p14.genome.db
```
Map data to SILVA
```sh
cd ~/mutans_usa/raw/cutadapt
ls *.1.trim.fastq.gz | sed 's/.1.trim.fastq.gz//' | while read line; do
	bowtie2 -x ~/mutans_usa/rRNA_map/silva_rRNA.db \
	-1 $line.1.trim.fastq.gz \
	-2 $line.2.trim.fastq.gz \
	--end-to-end  \
	--qc-filter \
	--no-unal \
	--no-head \
	--no-sq \
	-t \
	--threads 80 \
	-S ~/mutans_usa/rRNA_map/$line.sam \
	2> ~/mutans_usa/rRNA_map/$line.out \
	1> ~/mutans_usa/rRNA_map/$line.err;
	done
```
Map data to human genome
```sh
cd ~/mutans_usa/raw/cutadapt
ls *.1.trim.fastq.gz | sed 's/.1.trim.fastq.gz//' | while read line; do
	bowtie2 -x ~/mutans_usa/human_map/GRCh38.p14.genome.db \
	-1 $line.1.trim.fastq.gz \
	-2 $line.2.trim.fastq.gz \
	--end-to-end  \
	--qc-filter \
	--no-unal \
	--no-head \
	--no-sq \
	-t \
	--threads 80 \
	-S ~/mutans_usa/human_map/$line.sam \
	2> ~/mutans_usa/human_map/$line.out \
	1> ~/mutans_usa/human_map/$line.err;
	done
```
Get list of ids to remove from rRNA and human sequences
```sh
cd ~/mutans_usa/human_map/
parallel -j 71 "awk '{print \$1}' {} | sort | uniq > {.}.ids" ::: *.sam
cd ~/mutans_usa/rRNA_map
parallel -j 71 "awk '{print \$1}' {} | sort | uniq > {.}.ids" ::: *.sam
cd ../
mkdir filtered
# cat together sequences
cd ~/mutans_usa/human_map/
ls *ids | sed 's/.ids//' | parallel -j 71 'cat {}.ids ../rRNA_map/{}.ids | sort | uniq > ../filtered/{}.filt.ids'
```
Remove sequences
```sh
cd ~/mutans_usa/filtered
ls *ids | sed 's/.filt.ids//' | parallel --gnu -j 71 'python ./remove_seqs.py -f ~/mutans_usa/raw/cutadapt/{}.1.trim.fastq.gz -i {}.filt.ids -o ./{}.1.fastq.gz'
ls *ids | sed 's/.filt.ids//' | parallel --gnu -j 71 'python ./remove_seqs.py -f ~/mutans_usa/raw/cutadapt/{}.2.trim.fastq.gz -i {}.filt.ids -o ./{}.2.fastq.gz'
find . -depth -name "*.fastq.gz" -exec sh -c 'f="{}"; mv -- "$f" "${f%.fastq.gz}.fastq"' \;
ls *.fastq | parallel -j 142 "gzip -f {}"
```