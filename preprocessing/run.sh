# !/bin/bash
mkdir /home/result/fastqc

readfiles=(
    "ashley_bc15__S8_R1_001" \
    "ashley_bc16__S9_R1_001" \
    "ashley_bc17__S10_R1_001" \
    "ashley_bc18__S11_R1_001" \
    )

for readfile in ${readfiles[@]};do
    tmp=${readfile}_N
    echo $tmp
    fastqc -t 12 -f fastq -o /home/result/fastqc  /home/data/${readfile}.fastq.gz
done

for readfile in ${readfiles[@]};do
    tmp=${readfile%%_R1_001*}
    echo $tmp
    cutadapt -j 12 \
        -g "^GGG" \
    	-m 15 \
    	--max-n=10 \
    	--discard-casava \
    	-o /home/result/trimmed_GGG_${tmp}.fastq.gz \
    	/home/data/${readfile}.fastq.gz > log_cutadapt_GGG_${tmp}.txt
    
    cutadapt -j 12 \
        -a "A{10};min_overlap=5"\
        -n 2 \
    	-m 15 \
    	--max-n=10 \
    	--discard-casava \
    	-o /home/result/trimmed_${tmp}.fastq.gz \
    	/home/result/trimmed_GGG_${tmp}.fastq.gz > log_cutadapt_${tmp}.txt
    
done

for readfile in ${readfiles[@]};do
    tmp=${readfile%%_R1_001*}
    echo $tmp
    fastqc -t 12 -f fastq -o /home/result/fastqc  /home/result/trimmed_${tmp}.fastq.gz
done

# mapping to rRNA by bowtie2
for tmp in ${readfiles[@]};do
    readfile=${tmp%%_R1_001*}
    echo $readfile
    bowtie2 \
        -p 1 \
        --ignore-quals \
        --no-unal \
        --fast-local \
        -x /home/ref/RNAcentral/bowtie2_ref_rRNA/seq_rRNA_all \
        -S /home/result/bowtie2_rRNA_aligned_${readfile}.sam \
        -U /home/result/trimmed_${readfile}.fastq.gz \
        --un-gz /home/result/bowtie2_rRNA_left_${readfile}.fastq.gz

        # --very-sensitive
    
    rm /home/result/bowtie2_rRNA_aligned_${readfile}.sam
    
done

for tmp in ${readfiles[@]};do
    readfile=${tmp%%_R1_001*}
    echo $tmp
    STAR --runThreadN 12 \
        --genomeDir /home/ref/Homo_sapiens_109_saori/STAR_ref \
        --readFilesIn /home/result/bowtie2_rRNA_left_${readfile}.fastq.gz \
        --outSAMtype BAM SortedByCoordinate  \
        --readFilesCommand zcat \
        --runDirPerm All_RWX \
        --outFileNamePrefix /home/result/STAR_align_$readfile\_ \
        --outSAMattributes All \
        --outFilterScoreMinOverLread 0 \
        --outFilterMatchNminOverLread 0 \
        --outFilterMismatchNmax 5 \
        --outBAMsortingBinsN 200 \
        --alignIntronMax 1 \
        --outSAMmultNmax 1 \
        --outFilterMultimapNmax 1
    
done

for tmp in ${readfiles[@]};do
    readfile=${tmp%%_R1_001*}
    file=/home/result/STAR_align_${readfile}_Aligned.sortedByCoord.out.bam
    samtools view -H $file > /home/result/header
    samtools view $file \
        | grep -P "^\S+\s0\s" \
        | grep -P "NH:i:1\b" \
        | cat /home/result/header -| samtools view -bS ->/home/result/uniq_STAR_align_${readfile}.bam
        # | grep -E -w 'NM:i:0|NM:i:1|NM:i:2' \
    samtools index /home/result/uniq_STAR_align_${readfile}.bam

    # samtools fastq /home/result/uniq_STAR_align_${readfile}.bam \
    #     > /home/result/uniq_STAR_align_${readfile}.fastq
    # gzip /home/result/uniq_STAR_align_${readfile}.fastq

done
