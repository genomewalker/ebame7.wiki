This tutorial will use the new additions to anvi'o that let us import data from AGNOSTOS. First, we will follow the tutorial [here](https://merenlab.org/2021/05/28/agnostos/), and then we will continue with the bit of exploration in the R project found [here](https://github.com/genomewalker/ebame6). 

Then we will continue by using the results from the pangenomic workflow using the data from the [Infant Gut](https://merenlab.org/tutorials/infant-gut/). We will learn how to integrate the AGNOSTOS results into a pangenomic DB, and explore the differences between the gene clusters produced by anvi'o and AGNOSTOS. Both methods use different approaches to cluster and validate gene clusters. And finally, we will select all the SCGs that belong to the category **Genomic Unknowns** and we will try to discover which of those gene clusters have a broad or narrow distribution across the bacterial tree of life. The main point of the hands-on is to have a primer of what we can do with these genes of unknown function that usually end up discarded in our analyses.

## Importing AGNOSTOS into anvi'o

For this part, please visit the [tutorial](https://merenlab.org/2021/05/28/agnostos/#import-agnostos-into-an-anvio) to learn how to import AGNOSTOS data into anvi'o. 

## Pangenomics workflow

We will download the necessary data and use the pangenomics workflow to cluster the genes. Then we will explore the results of AGNOSTOS in pangenomic context.

Get your anvi'o 7.1 ready and let's download the data.

```bash
wget http://files.metagenomics.eu/ebame7/ebame7-unknowns-tutorial.tar.gz
```

and uncompress it.

```bash
tar xvfz ebame7-unknowns-tutorial.tar.gz
cd ebame7-unknowns-tutorial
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

</details>


Once we are in the correct folder, we can import the AGNOSTOS data and the state to have a beautiful display described in the [Infant Gut tutorial](https://merenlab.org/tutorials/infant-gut/#chapter-iv-pangenomics).

```bash
anvi-import-misc-data IGD_agnostos/gene_cluster_additional_data.tsv \
-p PAN/Enterococcus-PAN.db \
--target-data-table items \
--just-do-it
```

```bash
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

We found 1,387 gene clusters out of 6,412. This is something we would expect. In AGNOSTOS, we define pretty strict alignment parameters for the first step where MMseqs2 finds the connections between genes. Our main concerns are (1) to maintain the multi-domain structure in a gene cluster and (2) to avoid lumping together genes that might be unrelated but have partial matches. To achieve this, two genes will have a connection, if they have a [bidirectional coverage](https://github.com/soedinglab/MMseqs2/wiki#bidirectional-coverage) of at least 80% of their sequence. You can have a look [here](https://dark.metagenomics.eu/cluster-validation) if you are curious about how we validate and refine our gene clusters.

Let's look at this a little bit more in detail. Let's sort the gene clusters by the combined homogeneity index first. To refresh your memory about gene cluster homogeneity, an excerpt from [here](https://merenlab.org/2016/11/08/pangenomics-v2/):

> A gene cluster may contain amino acid sequences from different genomes that are almost identical, which would be a highly homogeneous gene cluster. Another gene cluster may contain highly divergent amino acid sequences from different genomes, which would then be a highly non-homogeneous one, and so on.

<p align="center">
<img src="images/agnostos-pan-7.png" width=50% height=50%>
</p>

As you can see, now we see a pattern. The gene clusters with low [homogeinity](https://merenlab.org/2016/11/08/pangenomics-v2/#inferring-the-homogeneity-of-gene-clusters) tend to contain more AGNOSTOS gene clusters. 

<p align="center">
<img src="images/agnostos-pan-9.png" width=60% height=60%>
</p>

Here is where you can see that gene clustering is not an easy process. This tutorial, is a tiny example of gene clustering, but when scaling it up to millions or billions of genes, it gets very complicated for the computational methods to set the boundaries where to partition; sometimes, these methods will pull entirely unrelated sequences into one gene cluster. This is why it is essential to understand (or partly understand) what we want to do and the aim of our clustering. In this specific case, the clustering algorithm used by anvi'o has a couple of parameters we can tune to improve the clustering results. In AGNOSTOS, we use the same clustering algorithm to group gene clusters in gene cluster communities, and we developed a [semi-automated way](https://dark.metagenomics.eu/cluster-communities) to identify the best parameters for our purposes. Always explore your data and test (if possible) different values for the parameters of your programs of choice.

Let's do the first exploration using the AGNOSTOS categories by sorting the splits by the proportion of Knowns:

<p align="center">
<img src="images/agnostos-pan-1.png" width=50% height=50%>
</p>

This will result in the following display:

<p align="center">
<img src="images/agnostos-pan-2.png" width=60% height=60%>
</p>

Do you see something weird? Let's look at it a bit closer...

<p align="center">
<img src="images/agnostos-pan-3.png" width=50% height=50%>
</p>


Besides the issue described previously, we see a mix of categories in a gene cluster. While most of the time is due to the unspecific clustering, sometimes AGNOSTOS struggles to assign the right category to a gene cluster. This is a common problem anytime one wants to do an annotation. Although we try to not rely on any other source for annotation than PFAM, we follow a thorough [process](https://dark.metagenomics.eu/cluster-classification) to decide if a gene cluster is known or unknown and its [refinement](https://dark.metagenomics.eu/category-refinement). Although we are extremely careful, it fails sometimes. Furthermore, the fact that we are very strict on the thresholds we use, sometimes we might miss some potential annotations. 

Time to dive a bit into the **unknown**... Let's now sort the splits by the Genomic Unknown categories:

<p align="center">
<img src="images/agnostos-pan-6.png" width=50% height=50%>
</p>

We will focus on the group of gene clusters that are part of the Genomic Unknowns and also classified by anvi'o as SCGs.

<p align="center">
<img src="images/agnostos-pan-5.png" width=30% height=30%>
</p>

Let's see if we can learn something from these genes of unknown function, i.e., how are they distributed across the bacterial tree of life. Are they just restricted to a certain group of organisms or are they broadly distributed? We will use R for the last part of the tutorial and some of the data we generated for [Vanni et al.](https://www.biorxiv.org/content/10.1101/2020.06.30.180448v5). Let's start cloning the project from:

```bash
git clone https://github.com/genomewalker/ebame7.git
```

> In case you don't have git in your computer you can get the files downloading the zipped repo from [here](https://codeload.github.com/genomewalker/ebame7/zip/refs/heads/main)

If you have RStudio open the `.Rproj`, if not you will find the code we will use in this [file](https://github.com/genomewalker/ebame7/blob/main/ebame7-unknowns-tutorial/scripts/ebame7-tutorial.R).

Follow the instructions in the [README](https://github.com/genomewalker/ebame7/tree/main/ebame7-unknowns-tutorial) to start exploring the Unknown.