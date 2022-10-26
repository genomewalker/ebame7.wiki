In this tutorial, you will have a taste of how to analyze ancient metagenomes by exploring the data from [Early Divergent Strains of Yersinia pestis in Eurasia 5,000 Years Ago](https://www.cell.com/fulltext/S0092-8674(15)01322-7). In this study, the authors analyzed human remains dating from 2,800 to 5,000 years ago and by identifying *Yersinia pestis* showed that the plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics. From their summary:


> The bacteria Yersinia pestis is the etiological agent of plague and has caused human pandemics with millions of deaths in historic times. How and when it originated remains contentious. Here, we report the oldest direct evidence of Yersinia pestis identified by ancient DNA in human teeth from Asia and Europe dating from 2,800 to 5,000 years ago. By sequencing the genomes, we find that these ancient plague strains are basal to all known Yersinia pestis. We find the origins of the Yersinia pestis lineage to be at least two times older than previous estimates. We also identify a temporal sequence of genetic changes that lead to increased virulence and the emergence of the bubonic plague. Our results show that plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics.


We will reproduce some of the main analyses using the new tools we have been developing. After this tutorial, you will be able to:

- Map ancient metagenomic reads to a database of reference genomes to have an overview of the composition of the sample
- Identify the presence of a specific genomes in the ancient metagenome
- Authenticate the genome based on its damage patterns

> Note: We will skip some of the steps as they are quite computationally expensive.

First let's create a folder where to work on your favorite location:

```bash
mkdir ebame7-adna
cd ebame7-adna
```

Then we will create a conda environment with all necessary tools. We recommend to use `mamba` instead of `conda` to create the environment as it is much faster.


```bash
# in case you don't have mamba installed
conda install -c conda-forge mamba

wget https://raw.githubusercontent.com/genomewalker/ebame7/main/ebame7-aDNA-tutorial/environment.yaml
mamba env create -f environment.yaml
conda activate ebame7-aDNA-tutorial
```

Most of the times, in ancient metagenomics we deal with datasets with a large number of reads. For example, the original dataset after from the paper after QC has ~1 billion reads. 

| file                   | format | type | num_seqs    | sum_len        | min_len | avg_len | max_len | Q1   | Q2   | Q3   | sum_gap | N50  | Q20(%) | Q30(%) | GC(%) |
| :--------------------- | :----- | :--- | :---------- | :------------- | :------ | :------ | :------ | :--- | :--- | :--- | :------ | :--- | :----- | :----- | :---- |
| RISE505_MA873_L1.fq.gz | FASTQ  | DNA  | 983,101,129 | 47,168,192,872 | 30      | 48.0    | 101     | 35.0 | 40.0 | 53.0 | 0       | 47   | 97.44  | 94.68  | 44.39 |


In this tutorial, we will use a slightly smaller fastq whose reads had been QC'ed, merged, extended and de-replicated.


| file                         | format | type | num_seqs    | sum_len        | min_len | avg_len | max_len |
| :--------------------------- | :----- | :--- | :---------- | :------------- | :------ | :------ | :------ |
| RISE505_MA873_L1.derep.fq.gz | FASTQ  | DNA  | 877,238,976 | 43,039,104,927 | 30      | 49.1    | 101     |


We will use the following command to download the file:

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1.derep.fq.gz
```

First we will get an overview of which organisms are in our sample by mapping the reads against a database that contains the GTDB r202 representative genomes, all NCBI organelles and a de-replicated version of the viral genomes used in CheckV. We can get the fasta file containing the genomes from:

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/pkg/genomes/gtdb-r202-organelles-viruses.fna.gz
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/pkg/misc/gtdb-r202-organelles-viruses.len.map
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/pkg/misc/gtdb-r202-organelles-viruses.tax.tsv
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1.tp-mdmg.local.weight-1.csv.gz
```

And then we will build the bowtie2 db:

```bash
bowtie2-build --seed 42 --threads 32 gtdb-r202-organelles-viruses.fna.gz gtdb-r202-organelles-viruses
```

We will map the reads using the following bowtie2 command:

```bash
bowtie2 -x gtdb-r202-organelles-viruses \
    -p 32 \
    -q -U RISE505_MA873_L1.derep.fq.gz \
    -k 250 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.05" --very-sensitive --no-unal \
    | samtools view -F 4 -b \
    | samtools sort -@ 32 -m 8G -o RISE505_MA873_L1.bam
```

There's a lot going on in this last command. First, with `-k` we ask for `250` alignments per read. This is because many of those reads are going to be mapping equally well to multiple references. With this in mind, we will filter many of these noise references with `bam-filter` and use the ability of metaDMG to identify damage over different taxonomic ranks using [LCA](https://en.wikipedia.org/wiki/Lowest_common_ancestor). The next set of parameters (`--np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.05"`) modify how `bowtie2` scores the alignments. In this case, we ask that bowtie only reports those alignments with at least 95% identity. Finally, we ask for very sensitive alignments with `--very-sensitive` and we don't want to report unaligned reads with `--no-unal`. The next part of the command is to convert the SAM file to a BAM file and sort it. We will use `samtools` for this.


Let's check how much did we align:
```
877238976 reads; of these:
  877238976 (100.00%) were unpaired; of these:
    838095918 (95.54%) aligned 0 times
    11816165 (1.35%) aligned exactly 1 time
    27326893 (3.12%) aligned >1 times
4.46% overall alignment rate
```

After we got our reads mapped and sorted, we will remove duplicates with [Picard](https://gatk.broadinstitute.org/hc/en-us/articles/360037052812-MarkDuplicates-Picard-). We already have removed many duplicates when we extended and dereplicated the reads, but is always a good idea to have a second look.

```bash
picard -Xms2g -Xmx100g MarkDuplicates \
    -INPUT RISE505_MA873_L1.bam \
    -OUTPUT RISE505_MA873_L1.dedup.tmp.bam \
    -METRICS_FILE RISE505_MA873_L1.dedup.metrics \
    -ASO coordinate \
    -VALIDATION_STRINGENCY LENIENT \
    -MAX_FILE_HANDLES_FOR_READ_ENDS_MAP 1000 \
    -REMOVE_DUPLICATES TRUE
```

| LIBRARY         | UNPAIRED_READS_EXAMINED | READ_PAIRS_EXAMINED | SECONDARY_OR_SUPPLEMENTARY_RDS | UNMAPPED_READS | UNPAIRED_READ_DUPLICATES | READ_PAIR_DUPLICATES | READ_PAIR_OPTICAL_DUPLICATES | PERCENT_DUPLICATION | ESTIMATED_LIBRARY_SIZE |
| :-------------- | :---------------------- | :------------------ | :----------------------------- | :------------- | :----------------------- | :------------------- | :--------------------------- | :------------------ | :--------------------- |
| Unknown Library | 39143058                | 0                   | 317783292                      | 0              | 34037271                 | 0                    | 0                            | 0.869561            |

As we can see, we still removed many duplicates. Let's sort the BAM file where we removed duplicates:

```bash
samtools sort sort -@ 32 -m 8G RISE505_MA873_L1.dedup.tmp.bam -o RISE505_MA873_L1.dedup.bam
```

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/RISE505_MA873_L1.dedup.bam
```
Now is time to remove those references that have uneven coverage or that the reads are clumped in a few regions:
```bash
filterBAM -r gtdb-r202-organelles-viruses.len.map -N -m 8G -t 96 -n 25 -b 0.75 RISE505_MA873_L1.dedup.bam
```
```
INFO ::: 2022-10-26 00:59:10 ::: Loading BAM file
INFO ::: 2022-10-26 00:59:12 ::: BAM index not found. Indexing...
INFO ::: 2022-10-26 01:03:07 ::: Reloading BAM file
INFO ::: 2022-10-26 01:03:08 ::: Found 125,408 reference sequences
INFO ::: 2022-10-26 01:03:08 ::: Removing references without mappings or less than 25 reads...
INFO ::: 2022-10-26 01:03:08 ::: Keeping 47,112 references
INFO ::: 2022-10-26 01:03:08 ::: Getting stats for each reference...
INFO ::: 2022-10-26 02:02:00 ::: Writing reference statistics to /maps/projects/lundbeck/scratch/antonio/projects/ebame7/results/taxonomic-profiling/RISE505_MA873_L1.dedup_stats.tsv.gz
INFO ::: 2022-10-26 02:02:03 ::: Finding knee point for the gini and entropy values...
INFO ::: 2022-10-26 02:02:03 ::: Knee point found: gini=0.5, entropy=0.849
INFO ::: 2022-10-26 02:02:03 ::: Knee point figure saved at kneedle.png
INFO ::: 2022-10-26 02:02:03 ::: Filtering stats...
INFO ::: 2022-10-26 02:02:03 ::: min_read_count >= 25 & min_read_length >= 30 & min_read_ani >= 90.0 & min_expected_breadth_ratio >= 0.75 &  min_breadth >= 0 & min_coverage_evenness >= 0 & min_norm_entropy >= 0.849 & min_norm_gini <= 0.5
INFO ::: 2022-10-26 02:02:03 ::: Saving filtered stats...
INFO ::: 2022-10-26 02:02:04 ::: Writing filtered BAM file... (be patient)
INFO ::: 2022-10-26 02:02:04 ::: Filtering BAM file...
INFO ::: 2022-10-26 02:02:30 ::: Sorting BAM file by read name...
INFO ::: 2022-10-26 02:02:45 ::: ALL DONE.
```

FilterBAM produces a large number of values for each reference:

```
```

One of the metrics we use to filter the references is the it with the metrics that measure the normalized positional entropy and the normalized distribution inequality (Gini coefficient) of the positions in the coverage. For details on how are calculated check here. These two metrics will help to identify those cases where we get a high breadth_exp_ratio but the coverage is not evenly distributed across the reference but instead is clumped in a few regions.


Let's have a look at the results:
```bash
samtools idxstats RISE505_MA873_L1.dedup.bam
```




Map reads using bowtie2:

```bash
