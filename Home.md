Welcome to the ebame6 wiki!

This tutorial will use the new additions to anvi'o that let us import data from AGNOSTOS. First, we will follow the tutorial [here](https://merenlab.org/2021/05/28/agnostos/), and then we will continue with the bit of exploration in the R project found [here](https://github.com/genomewalker/ebame6). 

Then we will continue by using the results from the pangenomic workflow using the data from the [Infant Gut](https://merenlab.org/tutorials/infant-gut/). We will learn how to integrate the AGNOSTOS results into a pangenomic DB, and explore the differences between the gene clusters produced by anvi'o and AGNOSTOS. Both methods use different approaches to cluster and validate gene clusters. And finally, we will select all the SCGs that belong to the category **Genomic Unknowns** and we will try to discover which of those gene clusters have a broad or narrow distribution across the bacterial tree of life. The main point of the hands-on is to have a primer of what we can do with these genes of unknown function that usually end up discarded in our analyses.

## Importing AGNOSTOS into anvi'o

For this part, please visit the [tutorial](https://merenlab.org/2021/05/28/agnostos/) to learn how to import AGNOSTOS data into anvi'o.

## Pangenomics workflow

We will download the necessary data and use the pangenomics workflow to cluster the genes. Then we will explore the results of AGNOSTOS in pangenomic context.

Get your anvi'o 7.1 ready and let's download the data.

```bash
wget http://files.metagenomics.eu/ebame6-tutorial.tar.gz
```

and uncompress it.

```bash
tar -xvf ebame6-tutorial.tar.gz
```

here you will already find an anvi'o PAN genome database with the genes clustered to save time. This is are the same steps as the tutorial from the [IGD](https://merenlab.org/tutorials/infant-gut/#chapter-iv-pangenomics).


> You can skip this part, but if you are interested in learning how we generated the basic data, here are the steps

<details>
  <summary>Click to expand!</summary>
  
First we will use the command `anvi-script-add-default-collection` to add all data to a collection named `DEFAULT`:

```bash
anvi-script-add-default-collection -p PAN/Enterococcus-PAN.db
```

And then, we will get a summary of the pan DB:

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


Once we are in the correct folder, we can import the state to have a beautiful display described in the [Infant Gut tutorial](https://merenlab.org/tutorials/infant-gut/#chapter-iv-pangenomics).

```
anvi-import-state -p PAN/Enterococcus-PAN.db \
                  --state additional-files/state-files/state-pan.json \
                  --name default

```

Once we have the state imported, it is time to visualize the pan DB.

```bash
anvi-display-pan -g Enterococcus-GENOMES.db \
-p PAN/Enterococcus-PAN.db \
--title "Enterococccus Pan"
```

We have two layers (`AGNOSTOS number of clusters` and `Agnostos categories`) with the results from AGNOSTOS. The first one contains the number of gene clusters from AGNOSTOS contained in a gene cluster from anvi'o (now it sounds confusing). The second layer includes the proportions of AGNOSTOS gene cluster categories in a gene cluster from AGNOSTOS (what... a gene cluster can have multiple categories... yes _C'est la vie_, we will come back to this later). 

As a first step let's find out the degree of agreement between AGNOSTOS and anvi'o gene clusters. This is an important step if we want to use the information that AGNOSTOS provides. If the agreement is low, then we have a problem.

> On the second part of this tutorial we will look at this agreement numerically

Let's use the cool search features of anvi'o to highlight those anvi'o gene clusters that contain more than one gene cluster from AGNOSTOS:

<p align="center">
<img src="images/agnostos-pan-8.png" width=50% height=50%>
</p>

We found 1,387 gene clusters out of 6,412. This is something we would expect. In AGNOSTOS, we define pretty strict alignment parameters for the first step where MMseqs2 finds the connections between genes. Our main concerns are (1) to maintain the multi-domain structure in a gene cluster and (2) to avoid lumping together genes that might be unrelated but have partial matches. To achieve this, two genes will have a connection, if they have a [bidirectional coverage](https://github.com/soedinglab/MMseqs2/wiki#bidirectional-coverage) of at least 80% of their sequence. 





Let's do the first exploration by sorting the splits by the proportion of Knowns:

<p align="center">
<img src="images/agnostos-pan-1.png" width=50% height=50%>
</p>

This will result in the following display:

<p align="center">
<img src="images/agnostos-pan-2.png" width=60% height=60%>
</p>

Explore the Do you see something weird? Let's look at it a bit closer...

<p align="center">
<img src="images/agnostos-pan-3.png" width=50% height=50%>
</p>

Here is where you can see that gene clustering is not an easy process. This tutorial, is a tiny example of gene clustering, but when scaling it up to millions or billions of genes, it gets very complicated for the computational methods to set the boundaries where to partition; sometimes, these methods will pull entirely unrelated sequences into one gene cluster. This is why it is essential to understand (or partly understand) what we want to do or the aim of our clustering.

You can have a look [here](https://dark.metagenomics.eu/cluster-validation) if you are curious about how we validate and refine our gene clusters.


Time to dive a bit into the **unknown**... 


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