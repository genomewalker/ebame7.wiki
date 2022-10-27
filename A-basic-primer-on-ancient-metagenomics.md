## Introduction
In this tutorial, you will have a taste of how to analyze ancient metagenomes by exploring the data from [Early Divergent Strains of Yersinia pestis in Eurasia 5,000 Years Ago](https://www.cell.com/fulltext/S0092-8674(15)01322-7). In this study, the authors analyzed human remains dating from 2,800 to 5,000 years ago and by identifying *Yersinia pestis* showed that the plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics. From their summary:


> The bacteria Yersinia pestis is the etiological agent of plague and has caused human pandemics with millions of deaths in historic times. How and when it originated remains contentious. Here, we report the oldest direct evidence of Yersinia pestis identified by ancient DNA in human teeth from Asia and Europe dating from 2,800 to 5,000 years ago. By sequencing the genomes, we find that these ancient plague strains are basal to all known Yersinia pestis. We find the origins of the Yersinia pestis lineage to be at least two times older than previous estimates. We also identify a temporal sequence of genetic changes that lead to increased virulence and the emergence of the bubonic plague. Our results show that plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics.


We will reproduce some of the main analyses using the new tools we have been developing. After this tutorial, you will be able to:

- Map ancient metagenomic reads to a database of reference genomes to have an overview of the composition of the sample
- Identify the presence of a specific genomes in the ancient metagenome
- Authenticate the genome based on its damage patterns

> Note: We will skip some of the steps as they are quite computationally expensive.

## Preparing the stage
First let's create a folder where to work on your favorite location:

```bash
mkdir ebame7-adna
cd ebame7-adna
```

And the we will download the following file:

```bash
wget https://raw.githubusercontent.com/genomewalker/ebame7/main/ebame7-aDNA-tutorial/install.sh
```

and run:

```bash
sudo bash install.sh
```

This we will create a conda environment with all necessary tools and compile metaDMG-cpp. Once is done, let's activate the environment with:

```bash
conda activate ebame7-aDNA-tutorial
```

And get some basic data:

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus.tar.gz
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1.tp-mdmg.local.weight-1.csv.gz
```

```bash
tar xvfz vanilla-organelles-virus.tar.gz
```


<br/>
<details>
  <summary>Expand to see all files used</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/pkg/misc/gtdb-r202-organelles-viruses.len.map
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/pkg/misc/gtdb-r202-organelles-viruses.tax.tsv
wgethttp://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1.tp-mdmg.local.weight-1.csv.gz
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.bam
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup.bam
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup.filtered.bam
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup.metrics
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup_knee-plot.png
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup_read-length-freqs.json
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup_stats-filtered.tsv.gz
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.dedup_stats.tsv.gz
<pre>
</div>
</details>


# Mapping reads to a database of reference genomes

Most of the times, in ancient metagenomics we deal with datasets with a large number of reads. For example, the original dataset after from the paper after QC has ~1 billion reads. 

| file                   | format | type | num_seqs    | sum_len        | min_len | avg_len | max_len | Q1   | Q2   | Q3   | sum_gap | N50  | Q20(%) | Q30(%) | GC(%) |
| :--------------------- | :----- | :--- | :---------- | :------------- | :------ | :------ | :------ | :--- | :--- | :--- | :------ | :--- | :----- | :----- | :---- |
| RISE505_MA873_L1.fq.gz | FASTQ  | DNA  | 983,101,129 | 47,168,192,872 | 30      | 48.0    | 101     | 35.0 | 40.0 | 53.0 | 0       | 47   | 97.44  | 94.68  | 44.39 |


In this tutorial, we will use a slightly smaller fastq whose reads had been QC'ed, merged, extended, de-replicated and cherry-picked to contain reads from Eukaryota, Viruses and Yersinia.

| file                          | format | type | num_seqs | sum_len   | min_len | avg_len | max_len | Q1   | Q2   | Q3   | sum_gap | N50  | Q20(%) | Q30(%) | GC(%) |
| :---------------------------- | :----- | :--- | :------- | :-------- | :------ | :------ | :------ | :--- | :--- | :--- | :------ | :--- | :----- | :----- | :---- |
| RISE505_MA873_L1-cherry.fq.gz | FASTQ  | DNA  | 3290885  | 139764231 | 30      | 42.5    | 101     | 34.0 | 40.0 | 46.0 | 0       | 42   | 96.54  | 92.87  | 42.54 |


We will use the following command to download the file:

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/RISE505_MA873_L1-cherry.fq.gz
```

First we will get an overview of which organisms are in our sample by mapping the reads against a database that contains the GTDB r202 representative genomes, all NCBI organelles and a de-replicated version of the viral genomes used in CheckV. We will use the following command to create the bowtie2 db:

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/pkg/genomes/gtdb-r202-organelles-viruses.fna.gz
bowtie2-build --seed 42 --threads 32 gtdb-r202-organelles-viruses.fna.gz gtdb-r202-organelles-viruses
```

And map the reads using bowtie2:

```bash
bowtie2 -x gtdb-r202-organelles-viruses \
    -p 8 \
    -q -U RISE505_MA873_L1-cherry.fq.gz \
    -k 250 --np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.05" --very-sensitive --no-unal \
    | samtools view -F 4 -b \
    | samtools sort -@ 32 -m 8G -o RISE505_MA873_L1.bam
```

<details>
  <summary>Click to download the intermediate results</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>wget https://raw.githubusercontent.com/genomewalker/bam-filter/master/environment.yml</pre>
</div>
</details>

<br/>

There's a lot going on in this last command. First, with `-k` we ask for `250` alignments per read. This is because many of those reads are going to be mapping equally well to multiple references. With this in mind, we will filter many of these noise references with `bam-filter` and use the ability of metaDMG to identify damage over different taxonomic ranks using [LCA](https://en.wikipedia.org/wiki/Lowest_common_ancestor). The next set of parameters (`--np 1 --mp "1,1" --rdg "0,1" --rfg "0,1" --score-min "L,0,-0.05"`) modify how `bowtie2` scores the alignments. In this case, we ask that bowtie only reports those alignments with at least 95% identity. Finally, we ask for very sensitive alignments with `--very-sensitive` and we don't want to report unaligned reads with `--no-unal`. The next part of the command is to convert the SAM file to a BAM file and sort it. We will use `samtools` for this.


Let's check how much did we align:
```
3290885 reads; of these:
  3290885 (100.00%) were unpaired; of these:
    2536 (0.08%) aligned 0 times
    918379 (27.91%) aligned exactly 1 time
    2369970 (72.02%) aligned >1 times
99.92% overall alignment rate
```

This is not a realistic example, so usually you will not get this high alignment rate. The one for the real dataset is:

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
orig alns: 115828894
dedup nalns: 114145969

<details>
  <summary>Click to download the intermediate results</summary>
<div class="highlight highlight-source-shell notranslate position-relative overflow-auto" dir="auto">
<pre>wget http://files.metagenomics.eu/ebame7/ebame7-aDNA-tutorials/vanilla-organelles-virus/RISE505_MA873_L1.dedup.bam</pre>
</div>
</details>

<br/>

As expected, we didn't remove so many duplicates in this reduced dataset. Let's check what happened in the real one:



Now is time to remove some noise. By the mapping approach we followed, we will have lots of unspecific mappings. Also we will have references with uneven coverage or that the reads are clumped in a few regions. In the next command we will remove those references with less than 10000 reads, a breadth_exp_ratio > 0.75 and a coverage evenness > 0.25: 

```bash
filterBAM --chunk-size 1 -r gtdb-r202-organelles-viruses.len.map -N -m 8G -t 8 -n 1000 -b 0.75 -c 0.25 RISE505_MA873_L1-cherry.dedup.bam
```

```
INFO ::: 2022-10-27 15:20:50 ::: Loading BAM file
INFO ::: 2022-10-27 15:20:51 ::: Found 125,408 reference sequences
INFO ::: 2022-10-27 15:20:51 ::: Removing references without mappings or less than 10000 reads...
INFO ::: 2022-10-27 15:20:52 ::: Keeping 1,627 references
INFO ::: 2022-10-27 15:20:52 ::: Getting stats for each reference...
INFO ::: 2022-10-27 15:28:05 ::: Writing reference statistics to RISE505_MA873_L1-cherry.dedup_stats.tsv.gz
INFO ::: 2022-10-27 15:28:05 ::: Finding knee point for the gini and entropy values...
INFO ::: 2022-10-27 15:28:05 ::: Knee point found: gini=0.5, entropy=0.848
INFO ::: 2022-10-27 15:28:05 ::: Knee point figure saved at kneedle.png
INFO ::: 2022-10-27 15:28:07 ::: Filtering stats...
INFO ::: 2022-10-27 15:28:07 ::: min_read_count >= 10000 & min_read_length >= 30 & min_read_ani >= 90.0 & min_expected_breadth_ratio >= 0.75 &  min_breadth >= 0 & min_coverage_evenness >= 0.25 & min_norm_entropy >= 0.848 & min_norm_gini <= 0.5
INFO ::: 2022-10-27 15:28:07 ::: Saving filtered stats...
INFO ::: 2022-10-27 15:28:07 ::: Writing filtered BAM file... (be patient)
INFO ::: 2022-10-27 15:28:07 ::: Filtering BAM file...
INFO ::: 2022-10-27 15:28:20 ::: Sorting BAM file by read name...
INFO ::: 2022-10-27 15:28:27 ::: ALL DONE.
```

nalns: 3550583

Let's see how much noise did we remove:

```bash
# 69178
samtools view RISE505_MA873_L1-cherry.dedup.bam | cut -f3 | sort -u | wc -l
# 1627
zcat RISE505_MA873_L1-cherry.dedup_stats.tsv.gz | sed '1d' | wc -l
# 13
zcat RISE505_MA873_L1-cherry.dedup_stats.tsv.gz | sed '1d' | wc -l
```

We removed quite a large number of references. FilterBAM produces a large number of values for each reference:

```bash
zcat RISE505_MA873_L1.dedup_stats.tsv.gz | tabview -
```




The ones that are interesting to look at are:

```bash
zcat RISE505_MA873_L1-cherry.dedup_stats-filtered.tsv.gz \
  | csvtk cut -t -T -f "reference,n_reads,coverage_mean,breadth,breadth_exp_ratio,norm_entropy,norm_gini,cov_evenness,tax_abund_read" \
  | csvtk sort -t -T -k "n_reads:Nr" \
  | tabview -
```

To which organisms 

# Assessing damage

No that we have our set of refined references, is time to authenticate them, this means to look for [damage](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3685887/) patterns. We recently developed a new method that can estimate damage over thousands of taxa (LCA mode), references (local mode) or provide a global estimate (global mode).

We will use the LCA mode to have an overview of the potential taxa that might show damage in the sample. First, we need to create the config file:

```bash
metaDMG config --config-file RISE505_MA873_L1-cherry-config.lca.weight-1.yaml \
  --custom-database \
  --names vanilla-organelles-virus/pkg/taxonomy/names.dmp \
  --nodes vanilla-organelles-virus/pkg/taxonomy/nodes.dmp \
  --acc2tax vanilla-organelles-virus/pkg/taxonomy/acc2taxid.map.gz \
  --metaDMG-cpp /ifb/bin/metaDMG-cpp \
  --parallel-samples 1 \
  --cores-per-sample 8 \
  --output-dir RISE505_MA873_L1-cherry.tp-mdmg.lca.weight-1 \
  --max-position 35 \
  --lca-rank '' ' ' \
  --min-similarity-score 0.95 \
  --damage-mode lca \
  --weight-type 1 \
  --bayesian RISE505_MA873_L1-cherry.dedup.filtered.bam
```

And compute the results:

```bash
metaDMG compute RISE505_MA873_L1-cherry-config.lca.weight-1.yaml
```



```bash
sudo /var/lib/miniconda3/envs/ebame7-aDNA-tutorial/bin/metaDMG dashboard -p 443 \
  --results RISE505_MA873_L1-cherry.tp-mdmg.lca.weight-1/results/
```


```
metaDMG config --config-file RISE505_MA873_L1-cherry-config.local.weight-1.yaml \
  --metaDMG-cpp /ifb/bin/metaDMG-cpp \
  --parallel-samples 1 \
  --cores-per-sample 8 \
  --output-dir RISE505_MA873_L1-cherry.tp-mdmg.local \
  --max-position 35 \
  --min-similarity-score 0.95 \
  --damage-mode local \
  --bayesian RISE505_MA873_L1-cherry.dedup.filtered.bam
```

```bash
metaDMG convert --add-fit-predictions \
  --output RISE505_MA873_L1-cherry.tp-mdmg.local.weight-1.csv.gz \
  --results RISE505_MA873_L1-cherry.tp-mdmg.local.weight-1/results
```




```bash 
metaDMG compute RISE505_MA873_L1-cherry-config.local.yaml
```

```bash
metaDMG convert --add-fit-predictions \
  --output RISE505_MA873_L1-cherry.tp-mdmg.local.weight-1.csv.gz \
  --results RISE505_MA873_L1-cherry.tp-mdmg.local.weight-1/results
```

