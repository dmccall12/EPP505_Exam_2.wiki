I started by first making a folder for my raw data and then copying it over.

```
mkdir 1_raw_data
cd 1_raw_data/
cp /pickett_shared/teaching/EPP622_Fall2022/raw_data/solenopsis_invicta_test2/*.fastq
```

Next I made another directory and performed FastQC and look at the quality of my reads for each sample. This was helpful for downstream trimming.

```
mkdir 2_fastqc
cd 2_fastqc

ln -s ../1_raw_data/*.fastq .

spack load fastqc
fastqc --version
        FastQC v0.11.9

fastqc SRR6922141_1.fastq
fastqc SRR6922185_1.fastq
fastqc SRR6922187_1.fastq
fastqc SRR6922236_1.fastq

cd ..
```

After running FastQC, I used Skewer to trim low-quality reads and reads that contain a universal adapter sequence. I used grep before and after to confirm that the universal adapter sequences had been eliminated. Lastly, I ran fastqc to see how many sequences were trimmed out and to see if the overall quality of my reads improved 

```
mkdir 3_skewer
cd 3_skewer

ln -s ../1_raw_data/*.fastq .

grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' ../1_raw_data/SRR6922141_1.fastq
grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' ../1_raw_data/SRR6922185_1.fastq
grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' ../1_raw_data/SRR6922187_1.fastq
grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' ../1_raw_data/SRR6922236_1.fastq


for file in *.fastq;
do
  	BASE=$( basename $file | sed 's/_1.fastq//g') \
        echo $BASE \

        /sphinx_local/software/skewer/skewer -t 2 -l 95 -Q 30 \
        -x AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG \
        $file -o $BASE
done

grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' SRR6922141-trimmed.fastq
grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' SRR6922185-trimmed.fastq
grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' SRR6922187-trimmed.fastq
grep -c 'AGATCGGAAGAGCGGTTCAGCAGGAATGCCGAGACCGATCTCGTATGCCGTCTTCTGCTTG' SRR6922236-trimmed.fastq

fastqc SRR6922141-trimmed.fastq
fastqc SRR6922185-trimmed.fastq
fastqc SRR6922187-trimmed.fastq
fastqc SRR6922236-trimmed.fastq

cd ..
```

The next step was to map my reads to a reference genome. This was accomplished using Burrows-Wheeler alignment software. 

```
mkdir 4_read_mapping
cd 4_read_mapping

mkdir solenopsis_genome_index
cd solenopsis_genome_index
ln -s ../../../../raw_data/solenopsis_invicta/genome/UNIL_Sinv_3.0.fasta* .

cd ..
ln -s ../3_skewer/*-trimmed.fastq .

spack load bwa
spack load samtools@1.9%gcc@8.4.1
samtools --version
        samtools 1.9
        Using htslib 1.9


for file in *-trimmed.fastq
do
  	basename=$(echo "$file" | sed 's/.fastq//')
        echo $basename

        bwa mem -t 6 \
        solenopsis_genome_index/UNIL_Sinv_3.0.fasta \
        ${basename}.fastq \
        | samtools view -bSh \
        | samtools sort \
        -@ 3 -m 4G \
        -o ${basename}_sorted.bam

done
```

After running bwa and mapping my reads I used samtools with the function flagstat to determine what % of my reads were mapped to the reference genome. This was then viewed using cat.
```
samtools flagstat SRR6922141-trimmed_sorted.bam > SRR6922141_sorted.stats
samtools flagstat SRR6922185-trimmed_sorted.bam > SRR6922185_sorted.stats
samtools flagstat SRR6922187-trimmed_sorted.bam > SRR6922187_sorted.stats
samtools flagstat SRR6922236-trimmed_sorted.bam > SRR6922236_sorted.stats

cat SRR6922141_sorted.stats
cat SRR6922185_sorted.stats
cat SRR6922187_sorted.stats
cat SRR6922236_sorted.stats
```

After mapping my reads, I added read groups to my sorted Bam file so that my data was ready for input into gatk.

```
spack load openjdk@11.0.8_10%gcc@8.4.1
java --version
	openjdk 11.0.8 2020-07-14

for f in *_sorted.bam
do
  	BASE=$( basename $f | sed 's/_sorted.bam*//g' )
        echo "BASE $BASE"
        java -jar /pickett_shared/software/picard-2.27.4/picard.jar \
                AddOrReplaceReadGroups \
                I=${BASE}_sorted.bam \
                O=${BASE}_sorted.RG.bam \
                RGSM=$BASE \
                RGLB=$BASE \
                RGPL=illumina \
                RGPU=$BASE
        samtools index ${BASE}_sorted.RG.bam
done

cd ..
```

After doing this I used gatk to call any SNPs or Indels present in my reads and place all that data in VCF files. I then used BCFtools to count the number of SNPs and Indels in each sample.  

```
mkdir 5_gatk
cd 5_gatk

ln -s ../4_read_mapping/*sorted.RG.bam* .
ln -s /pickett_shared/teaching/EPP622_Fall2022/raw_data/solenopsis_invicta/for_loop_exercise/solenopsis_genome_index/UNIL_Sinv_3.0.fasta

/pickett_shared/software/gatk-4.2.6.1/gatk CreateSequenceDictionary -R UNIL_Sinv_3.0.fasta

for f in *_sorted.RG.bam
do
  	BASE=$( basename $f | sed 's/-trimmed_sorted.RG.bam*//g' )
        echo "BASE $BASE"

        /pickett_shared/software/gatk-4.2.6.1/gatk HaplotypeCaller \
        -R UNIL_Sinv_3.0.fasta \
        -I $f \
        -O ${BASE}.vcf \

done

spack load bcftools
bcftools --version
        bcftools 1.10.2
        Using htslib 1.10.2

bcftools stats SRR6922141.vcf > SRR6922141.vcf.stats.txt
bcftools stats SRR6922185.vcf > SRR6922185.vcf.stats.txt
bcftools stats SRR6922187.vcf > SRR6922187.vcf.stats.txt
bcftools stats SRR6922236.vcf > SRR6922236.vcf.stats.txt
```

I then used IGV to visualize these SNPs and Indels present in my VCF files before creating a gvcf file for each sample so they can be combined downstream. 

```
for f in *_sorted.RG.bam
do
  	BASE=$( basename $f | sed 's/-trimmed_sorted.RG.bam*//g' )
        echo "BASE $BASE"

        /pickett_shared/software/gatk-4.2.6.1/gatk HaplotypeCaller \
        -R UNIL_Sinv_3.0.fasta \
        -I $f \
        -O ${BASE}.g.vcf \
        -ERC GVCF \
        -bamout ${BASE}_sorted.RG.realigned.bam

done
```

I then combined all my sample GVCF files before filtering out any false SNPs and Indels from my data. I used BCFtools to determine the number of SNPs and Indels that were called before and after filtering.
```
cd ..
mkdir 6_gatk_combine
cd 6_gatk_combine/

ln -s /pickett_shared/teaching/EPP622_Fall2022/raw_data/solenopsis_invicta/for_loop_exercise/solenopsis_genome_index/UNIL_Sinv_3.0.fasta$
ln -s ../5_gatk/UNIL_Sinv_3.0.fasta.fai .
ln -s ../5_gatk/UNIL_Sinv_3.0.dict .
ln -s ../5_gatk/*g.vcf .

/pickett_shared/software/gatk-4.2.6.1/gatk CombineGVCFs \
-R UNIL_Sinv_3.0.fasta \
-variant SRR6922141.g.vcf \
-variant SRR6922185.g.vcf \
-variant SRR6922187.g.vcf \
-variant SRR6922236.g.vcf \
-O solenopsis_combined.g.vcf.gz


/pickett_shared/software/gatk-4.2.6.1/gatk --java-options "-Xmx10g" GenotypeGVCFs \
> -R UNIL_Sinv_3.0.fasta \
> -V solenopsis_combined.g.vcf.gz \
> -O solenopsis_combined.vcf.gz


bcftools stats solenopsis_combined.vcf.gz > solenopsis_combined.vcf.stats.txt

/pickett_shared/software/gatk-4.2.6.1/gatk VariantFiltration \
        -R UNIL_Sinv_3.0.fasta  \
        -V solenopsis_combined.vcf \
        -O solenopsis_combined.GATKfilters.vcf \
        -filter-name "QD_filter" -filter "QD < 2.0" \
        -filter-name "FS_filter" -filter "FS > 60.0" \
        -filter-name "MQ_filter" -filter "MQ < 40.0" \
        -filter-name "SOR_filter" -filter "SOR > 4.0" \
        -filter-name "MQRankSum" -filter "MQRankSum < -12.5" \
        -filter-name "ReadPosRankSum" -filter "ReadPosRankSum < -8.0"

bcftools stats -f "PASS,." solenopsis_combined.GATKfilters.vcf >solenopsis_combined.GATKfilters.vcf.stats.txt
bcftools stats -f "PASS,." solenopsis_combined.vcf.gz >solenopsis_combined.vcf.stats.txt