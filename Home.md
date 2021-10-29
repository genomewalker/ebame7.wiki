Welcome to the ebame6 wiki!

In this tutorial, we will use the new additions to anvi'o that let us import data from AGNOSTOS. First, we will follow the tutorial [here](https://merenlab.org/2021/05/28/agnostos/) and then we will continue with the little exploration in the R project found [here](). 

Then we will continue by using the pangenomics workflow, learn how to integrate the AGNOSTOS results into a pangenomic DB, and explore the differences between the gene clusters produced by anvi'o and AGNOSTOS. Both methods use different approaches to cluster and validate gene clusters. Finally, we will select all the SCGs that belong to the category Genomic Unknowns and explore them using the data we have in AGNOSTOS. We aim to solve questions like, where are they found, are they found across the tree of life? The point of this hands-on is to show that we can exploit those genes of unknown function in very different ways.

## Part1: Importing AGNOSTOS into anvi'o

For this part please visit the [tutorial](https://merenlab.org/2021/05/28/agnostos/) to learn how to import AGNOSTOS data into anvi'o.

## Part2: Pangenomics workflow

We will download the necessary data and use the pangenomics workflow to cluster the genes. Then we will explore the results of AGNOSTOS in pangenomic context.

Get your anvi'o 7.1 ready and let's download the data.

```bash
wget http://files.metagenomics.eu/ebame6-tutorial.tar.gz
```

and uncompress it.

```bash
tar -xvf ebame6-tutorial.tar.gz
```

here you will already find an anvi'o PAN genome database with the genes clustered to save time. Basically, this is are the same steps as the tutorial from the [IGD](https://merenlab.org/tutorials/infant-gut/#chapter-iv-pangenomics).


> This part can be skipped, but if you are interested in learning how we generated the basic data here are the steps

<details>
  <summary>Click to expand!</summary>
  
First we will use the command `anvi-script-add-default-collection` to add all data to a collection named `DEFAULT`:

```bash
anvi-script-add-default-collection -p PAN/Enterococcus-PAN.db
```

And then we will get a summary of the pan DB:

```bash
anvi-summarize -g Enterococcus-GENOMES.db \
-p PAN/Enterococcus-PAN.db \
-C DEFAULT \
-o SUMMARY-Enterococcus
```

```
anvi-import-misc-data IGD_agnostos/gene_cluster_additional_data.tsv \
-p PAN/Enterococcus-PAN.db \
--target-data-table items \
--just-do-it
```
</details>


Once we are in the correct folder, we can import the state to have a beautiful display as described in the [Infant Gut tutorial](https://merenlab.org/tutorials/infant-gut/#chapter-iv-pangenomics).

```
anvi-import-state -p PAN/Enterococcus-PAN.db \
                  --state additional-files/state-files/state-pan.json \
                  --name default

```

Once we have the state imported, is time to visualize the pan DB.

```bash
anvi-display-pan -g Enterococcus-GENOMES.db \
-p PAN/Enterococcus-PAN.db \
--title "Enterococccus Pan"
```

We have two layers (`AGNOSTOS number of clusters` and `Agnostos categories`) with the results from AGNOSTOS. The first one contains the number of gene clusters from AGNOSTOS contained in a gene cluster from anvi'o (now it sounds kind of confusing), and the second layer contains the proportions of AGNOSTOS gene cluster categories in a gene cluster from AGNOSTOS (what... a gene cluster can have multiple categories... yes _C'est la vie_, we will come back to this later). Let's do the first exploration by sorting the splits by the proportion of Knowns:

<p align="center">
<img src="images/agnostos-pan-1.png" width=50% height=50%>
</p>

This will result in the following display:

<p align="center">
<img src="images/agnostos-pan-2.png" width=60% height=60%>
</p>

Do you see something weird? Let's look at it a bit closer...


<p align="center">
<img src="images/agnostos-pan-3.png" width=60% height=60%>
</p>

Here is where you can see that gene clustering is not an easy process. This is a tiny example of gene clustering, but when scaling it up to millions or billions of proteins it gets very complicated for the computational methods to set the boundaries where to partition, sometimes these methods will pull quite unrelated sequences into one gene cluster. This is why is very important to understand (or partly understand) what we want to do, or what which is the aim of our clustering. For example, in AGNOSTOS, we define pretty strict alignment parameters for the first step where MMseqs2 finds the connections between genes, our main concerns are (1) to mantain the multi-domain structure in a gene cluster, and (2) avoid lumping together genes that might be unrelated but they have partial matches. To achieve this, two genes will have a connection if they have a [bidirectional coverage](https://github.com/soedinglab/MMseqs2/wiki#bidirectional-coverage) of at least 80% of their sequence. 
As you can see when see, the [homogeinitty](https://merenlab.org/2016/11/08/pangenomics-v2/#inferring-the-homogeneity-of-gene-clusters) of these gene clusters is quite low, and it has a mixture of known and unknown categories.


<p align="center">
<img src="images/agnostos-pan-6.png" width=50% height=50%>
</p>

erere

<p align="center">
<img src="images/agnostos-pan-5.png" width=30% height=30%>
</p>

Let's see what we can learn from these genes of unknown function that are SCGs using the information that AGNOSTOS provides. Let's start our rstudio and clone the project from:

```bash
git clone whatver.git
```

then open the `.Rproj` file and restore the environment

> This has been tested with Rstudio version 3.3.0.