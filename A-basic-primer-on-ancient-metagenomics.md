# A basic primer on ancient metagenomics

In this tutorial, you will have a taste of how to analyze ancient metagenomes by exploring the data from [Early Divergent Strains of Yersinia pestis in Eurasia 5,000 Years Ago](https://www.cell.com/fulltext/S0092-8674(15)01322-7). In this study, the authors analyzed human remains dating from 2,800 to 5,000 years ago and by identifying *Yersinia pestis* showed that the plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics. From their summary:


> The bacteria Yersinia pestis is the etiological agent of plague and has caused human pandemics with millions of deaths in historic times. How and when it originated remains contentious. Here, we report the oldest direct evidence of Yersinia pestis identified by ancient DNA in human teeth from Asia and Europe dating from 2,800 to 5,000 years ago. By sequencing the genomes, we find that these ancient plague strains are basal to all known Yersinia pestis. We find the origins of the Yersinia pestis lineage to be at least two times older than previous estimates. We also identify a temporal sequence of genetic changes that lead to increased virulence and the emergence of the bubonic plague. Our results show that plague infection was endemic in the human populations of Eurasia at least 3,000 years before any historical recordings of pandemics.


We will reproduce some of the main analyses using the new tools we have been developing. After this tutorial, you will be able to:

- Map ancient metagenomic reads to a database of reference genomes
- Identify the presence of a specific genomes in the ancient metagenome
- Authenticate the genome based on its damage patterns

> Note: We will skip some of the steps as they are quite computationally expensive.


First we will create a conda environment with all necessary tools:

```bash
mamba create
```

First we will get the fastq containin pre-processed reads. Those reads had been QC'ed, merged, extended and de-replicated.

> Note: Skip this step as it will take a while to download and process

```bash
wget http://files.metagenomics.eu/ebame7-tutorial.tar.gz
```

| file       | format | type | num_seqs | sum_len | min_len | avg_len | max_len |
| :--------- | :----- | :--- | :------- | :------ | :------ | :------ | :------ |
| /dev/fd/63 | FASTQ  | DNA  | 4        | 144     | 33      | 36.0    | 40      |
