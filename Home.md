
## California State University, Los Angeles <br />
Department of Biological Sciences <br />
Applied and Environmental Microbiology MICR3900-02,03 <br />
Spring 2023, Professors Ramírez and Xu <br />

Welcome to the **MICR3900 Bioinformatics Wikipage**!
## Soil Microbiome Analysis in R:<br />
1) Data upload to R and generation of a phyloseq (S4) object<br />
2) Visualization of community composition<br />
3) Alpha Diversity Methods<br />
4) Beta Diversity Methods <br />
5) Network Analysis<br />
6) ggplot2 and plotting modifications <br />

All questions regarding this work can be directed to:  

**Prof. Gustavo A. Ramírez**<br />
email: gramir157@calstatela.edu<br />
Twitter: @zombiephylotype<br />
https://orcid.org/0000-0001-8122-4898 <br />

Brief Intro to Soil Microbiome Analysis in R: <br />

# Binder

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/bassiousmaximus/binder-R-Gus/HEAD)

As, before to enter a fully-functional unix environment, just click on the launch binder icon above!  <br /> -fyi: it may take a few mins to load. WHEN LOADED, CLICK ON THE RSTUDIO ICON UNDER THE NOTEBOOK TAB to access a fully functional R environment<br />
This environment contains all the necessary program and files for today's MIC3900 lab tutorial, rapidly delivering cloud-based computing to your fingertips 🦠🧬👨‍💻!

## 1. Data upload to R and generation of a phyloseq


<details>
<summary> R and phyloseq </summary>
<br>
What is phyloseq?
<br><br>
Phyloseq is a "wrapper program" that makes the statistical analysis and visualization of amplicon sequence data as straight forward as possible. Phyloseq takes 3 basic inputs: 1) a data frame containing your ASV frequencies, a fasta file with your ASV sequences, a taxonomy file with the taxonomic assignment of each ASV, and, finally, a metadata file, linking additional information to each datatype in this set. These files have been pre-uploaded to our environment. We can confirm this by listing the contents of our home directory in this R session as follows:<br> 

```{R, !, cache=TRUE}
list.files()

```
To start, let's activate our libraries or internally running program environments:

```{R, !, cache=TRUE}
library(phyloseq); packageVersion("phyloseq")
library(ggplot2); packageVersion("ggplot2")
library(vegan)
library(dplyr)
library(scales)
library(grid)
library(reshape2)
library(phyloseq)
require(parallel)
```
Next we will generate a "phyloseq object" which is a special data object containing all the information on the three previously mentioned input files along with metadata, organized in such a matter that phyloseq can work with easily <br />

this is done by importing data from files to R as variables:

```{!}
#metadata
map= read.csv("ASVmeta2.csv")
map <- sample_data(map)
rownames(map) <- map$unique_id
sample_names(map) <- map$unique_id
asv_fasta=read.csv("ASVs.fa")
asv_tab=as.matrix(read.table("ASVs_counts.txt", header=T, row.names=1, check.names=F))
asv_tax=as.matrix(read.table("ASVs_taxonomy.txt", header=T, row.names=1, check.names=F, na.strings="", sep="\t"))
```
And, subsequently integrating all data types with the "phyloseq" command <br />:

```{!}
ps <- phyloseq(otu_table(asv_tab, taxa_are_rows=TRUE),
               sample_names(map) <- map$unique_id,
               sample_data(map),
               tax_table(asv_tax))

```

We can inspect the contents of the phyloseq object as follows <br />:

```{!}
ps
```
The last command shows us that we what information types are stored in the Phyloseq object (ps). Note that the 8 samples by 7 variables refers to the following:

```{!}
map
```



</pre>
</details>

## 2. Visualization of community composition


<details>
<summary> Community composition as barplots </summary>
<br>
The following summary is probably the most classic summary in microbial ecology: the community composition summarized as a color-coded barplot <br />

The color of the bar represent a taxonomy level (species, genus, family, phylum, etc. <br />
  <br />
-The fraction of any given color in the plot represents the fraction of the community comprised of that lineage <br />
<br />
To do this, first we create a variable called "barplot" containing the fractional composition of each sequences agglomerated by their Class-level of taxonomy. We also create a color pallet variable.
<br><br>

```{!, cache=TRUE}
barplot <- ps %>%
  tax_glom(taxrank = "Class") %>% 
  transform_sample_counts(function(x) {x/sum(x)} ) %>%
  psmelt() %>% 
  filter(Abundance > 0.02) %>%  
  arrange(Class)
#set colors
phylum_colors <- c(
  "#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861","#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248"
)
```
This is followed by plotting the barplot variable using a program called ggplot using the following specific aesthetics:
```{!, cache=TRUE}
# Plot 
ggplot(barplot, aes(x=Sect_Group, y = Abundance, fill = Class)) + 
  
  geom_bar(stat = "identity") +
  scale_fill_manual(values = phylum_colors) +
  # Remove x axis title
  theme(axis.title.x = element_blank()) + 
  #
  guides(fill = guide_legend(reverse = TRUE, keywidth = 1, keyheight = 1)) +
  ylab("ASV Relative Abundance (Class > 2%) \n") +
  ggtitle("MICR3900 Soil Samples") 
```
And the reverse file:
```{!, cache=TRUE}
head reverse_sub.fastq
```



</pre>
</details>

## 3. Alpha Diversity Methods


<details>
<summary> Another classic ecological metric: Alpha diversity </summary>
<br>
Definition: Alpha diversity (α-diversity) is defined as the mean diversity of species in different sites or habitats within a local scale.
<br><br>

Many statistics have been developed to quantify this metric, we can see them all :):
```{!, cache=TRUE}
# alpha
p = plot_richness(ps, x="Sect_Group", color ="Section")
p + geom_point(size=5, alpha=0.7)

```

This is, clearly, too much info. Let's focus in on the most basic alpha metric: Observed "species", which in our case translates to observed ASVs <br />

```{!}
# alpha
p = plot_richness(ps, x="Sect_Group", color ="Sect_Group", measures=c("Observed"))
p + geom_point(size=8, alpha=1)
```

Let's do the same with the Shannon metric now: 
```{!}
# alpha
p = plot_richness(ps, x="Sect_Group", color ="Sect_Group", measures=c("Shannon"))
p + geom_point(size=8, alpha=1)
```

Another useful summary to understand diversity based on "saturation" of observations is called the "rarefaction curve". Let's generate and discuss this summary:

```{!}
# alpha rarefaction
tab <- otu_table(ps)
## you get a warning here, but this is what we need to have
tab <- t(tab) # transpose observations to rows
out = rarecurve(tab, col=phylum_colors, step=1000 , lwd=3, ylab="ASVs", label=T,
                main="Rarefaction Curve for all samples")

```


# Takehome points: <br />
i) Blast is easy to use in a command line format!<br />
ii) Just make a db and execute the command. <br />
iii) Today we only BLASTed a single gene but this can also be done with a library of genes. This is particularly useful when the query sequences are gene markers for known functions/metabolism (eg: methanogenesis, photosynthesis, antimicrobial resistance, etc.)! <br />
iv) Your custom db can be anything you want.<br />
v) Gold mine for very specific hypothesis generation and testing, as we'll further discuss briefly. <br />


</pre>
</details>



## 4. Beta-Diversity


<details>
<summary> Beta diversity in microbial community studies </summary>
<br>
From Chat GPT:
Beta diversity is a term used in microbial ecology to describe the variation in microbial communities across different habitats or environments. It represents the degree of dissimilarity or turnover in microbial species composition between different samples or locations.

Beta diversity plays an important role in understanding the ecological and evolutionary processes that drive microbial diversity and ecosystem functioning. By characterizing the variation in microbial communities across different habitats, researchers can gain insights into how microbial species interact with each other and with their environment, and how they respond to environmental change. 

At least one summary from last week shows species (ASV) compositional data across samples. 
This type of summary, however, is not quantitative:

```{!, cache=TRUE}

barplot <- ps %>%
  tax_glom(taxrank = "Class") %>% 
  transform_sample_counts(function(x) {x/sum(x)} ) %>%
  psmelt() %>% 
  filter(Abundance > 0.02) %>%  
  arrange(Class)
#set colors
phylum_colors <- c(
  "#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248", 
  "#8569D5", "#5E738F","#D1A33D", "#8A7C64", "#599861","#CBD588", "#5F7FC7", "orange","#DA5724", "#508578", "#CD9BCD",
  "#AD6F3B", "#673770","#D14285", "#652926", "#C84248"
)
```
and plotting:
```{!, cache=TRUE}
ggplot(barplot, aes(x=Sect_Group, y = Abundance, fill = Class)) + 
  
  geom_bar(stat = "identity") +
  scale_fill_manual(values = phylum_colors) +
  # Remove x axis title
  theme(axis.title.x = element_blank()) + 
  #
  guides(fill = guide_legend(reverse = TRUE, keywidth = 1, keyheight = 1)) +
  ylab("ASV Relative Abundance (Class > 2%) \n") +
  ggtitle("MICR3900 Soil Samples") 

```
other methods:
```{!, cache=TRUE}
 devtools::install_github('schuyler-smith/phylosmith')
 library(phylosmith)
 library(dendextend)
 map
 abundance_heatmap(ps, classification = 'Phylum',
                   treatment = "Sect_Group", transformation = 'log2')

```
AGAIN, beta-diversity measures the difference in microbial community structure and composition between different environmental conditions, such as differences in soil types, temperature, pH, and nutrient availability. To quantify it, we use various statistical methods, such as Bray-Curtis dissimilarity, Jaccard index, or UniFrac distance, to name a few.

<br><br>

First, we must generate a "distance matrix". 

The most commonly used distance in Microbial Ecology is called a Bray-Curtis dissimilarity.
*From ChatGPT:*
The calculation of Bray-Curtis dissimilarity involves comparing the relative abundance of each microbial species in two communities. The Bray-Curtis dissimilarity index ranges from 0 to 1, with 0 indicating that the two communities have identical species composition, and 1 indicating that the two communities have no shared species.

The formula for calculating Bray-Curtis dissimilarity is as follows:

BC = 1 - 2*(sum(min(a,b))/sum(a+b))

where a and b are the abundance of a particular microbial species in each community, and sum(a+b) is the total abundance of that species in both communities.

Bray-Curtis dissimilarity is useful for identifying the key microbial taxa that differ between two communities and can help researchers to understand the factors driving microbial community composition and diversity.
```{!, cache=TRUE}
bray = distance(ps, method="bray", type="samples")
bray
```
The distance matrix is useless for human to read :(
However, multivariate statistics can help :)

PCoA uses a mathematical algorithm to transform the distance matrix into a two- or three-dimensional plot, where each point represents a sample, and the distance between points reflects the degree of similarity or dissimilarity between microbial communities. The first axis (PC1) of the plot captures the largest amount of variation between samples, and each subsequent axis captures progressively smaller amounts of variation.

n PCoA, the Bray-Curtis dissimilarity matrix is used to calculate the distance between each pair of microbial communities, and the resulting distance values are used to plot the samples in a multi-dimensional space. By doing so, the PCoA plot reveals the overall patterns of variation in microbial community composition across different samples or environmental conditions.


In Phyloseq, we simply used the command ordinate() on our phyloseq object "ps", with specifications for the desired ordination type and distance matrix wanted: 
```{!, cache=TRUE}

data_pcoa <- ordinate(ps, method = "PCoA", distance = "bray")
data_pcoa

```

Having a look at the new "data_pcoa" variable we the following". <br />


```{!}
data_pcoa
```

Now we will plot this ordination in two-dimensional space: 
```{!}
plot_ordination(
  physeq = ps,
  ordination = data_pcoa,
  color = "Section",
  label="unique_id",
  shape= "Group",
  title = "MICR3900_SoilMicrobiome"
) + geom_point(size = 6) +
  theme_bw()
```
Each axis is labeled with the amount of VARIANCE OF THE TOTAL DATASET THAT THEY EXPLAIN. This allows us to see sample clusters as very similar in composition and structure!



# Takehome points: <br />
i) Beta diversity compares the relative abundance of microbial species across samples<br />
ii) Not easy to quantify with the naked eye (many species, many samples) <br />
iii) A distance matrix gives us a weighted summary of all possible comparisons of beta diversity observations <br />
iv) A distance matrix is still hard to interpret <br />
v) Multivariate statistical methods, like PCoA, help reduce the distance matrix to two dimensional point that can easily be plotted and understood! <br />



</pre>
</details>

## 5. Network Analysis


<details>
<summary> Let's start your first phylogenomic tree! </summary>
<br>
Please check if your binder instance is still responsive.<br />
-If it is: great! <br />
-If not: start a new one now by scrolling up and clicking on the Binder icon.<br />

Whether you re-starting binder or not, let's got to our home directory with the following command:

```{!, cache=TRUE}
cd
```
List the files here and you will see a folder titled "Phylogenomics". <br />

Let's "change directories" (cd) into as follows and then lists its contents:

```{!, cache=TRUE}
cd Phylogenomics/
ls
```
Here, you'll find two directories titled: "Known_Genomes" and "Unknowns_Genomes" <br />

Note: "Known" or "unknown" refers to the taxonomic affiliation of each genome within each library.<br />

# Constructing a phylogenomic tree comprised of genomes with known taxonomic assignments <br />

Let's move into the Known_Genomes directory and list contents:

```{!, cache=TRUE}
cd Known_Genomes
ls
```
Each file with a with a .fasta "extension" (last part of its name) is a metagenome amplified genome (random assortment from Sponge and Chicken Gut microbiomes). <br />

The files ending with .txt extension are just a list of all the names of all the genomes in this directory and all the genomes of this directory + 1 unknown (we will transfer that genome in later....).  <br />

Check for yourself!:
```{!, cache=TRUE}
less fasta_names.txt
```
Exit view mode with "q".<br />

```{!, cache=TRUE}
less fasta_names2.txt
```
Exit view mode with "q".<br />

These text files listing the names of the genome files are required by GToTree...<br />

Let's make sure GToTree is running well here by having a look at it's help page: 

```{!, cache=TRUE}
GToTree -h
```
Note: GToTree can do way more than what we will make it do here!<br />
Read all GToTree details in its official release publication here: https://academic.oup.com/bioinformatics/article/35/20/4162/5378708 <br />

This shows us that, basically, there are "required" and "mandatory" inputs to run GToTree.<br />
i) You must give GToTree the names of files with genome sequences or access numbers to genome sequences in a database.<br />
ii) You must give GToTree a set of targets (in the form of HMM or hidden Markov models): these can be taxonomically specific: <br />Actinobacteria, Gammaproteobacteria; broad: Bacteria, Archaea, or as broad as possible: Universal. <br />

Let's have a look at these "HMMs" to see what I mean:

```{!, cache=TRUE}
gtt-hmms
```

Thus, for this second mandatory input, we will use "Bacteria.hmm". <br />

Now, there are many optional inputs. We will use a single one "-o " which lets our output (results) be stored in a new directory that we get to name. 

Here is the command to finally generate a phylogenomic tree of all the genomes in this directory: <br />

```{!, cache=TRUE}
GToTree -f fasta_names.txt -H Bacteria -o PhyloGenTree
```
Watch it run (~7 mins) 😃 💻 ! <br />

Done?<br />

If we list items in the directory, we should see a new directory storing our GToTree results. <br />
```{!, cache=TRUE}
ls
```

Change directory to "PhyloGenTree" and list items there:

```{!, cache=TRUE}
cd PhyloGenTree
ls
```
This is our phylogenomic tree: PhyloGenTree.tre <br />

Next, click on the folder icon in the left panel of the binder screen and nagivate to the Phylogenomics/Known_Genomes/PhyloGenTree directory. There you will find our tree file: PhyloGenTree.tre. Right click on it and select download to an easily accessible place in your computer (eg: Desktop). <br />

Now copy and paste the following link to your browser: https://itol.embl.de/upload.cgi<br />
Under "Tree file:", click "Choose File". Navigate to where the PhyloGenTree.tre file was downloaded in your computer (eg: the Desktop in my case). <br />

Select the PhyloGenTree.tre file, once back on the upload page, select "Upload". <br />

Modify the tree aesthetics to your needs/liking!: Here we may want to color the branches as a function of taxonomic clade <br />
When ready, go to the "Export" tab, select your file format (SGV, pdf, etc), and, FINALLY, click export. <br />

Congrats- you've made a phylogenomic tree from scratch! 👍🏽 💻 🧬 !!!! <br />


# Placing an unknown genome into our phylogenomic to infer taxonomy of the unknown <br />

Let's move directly from here to the Unknown_Genomes folder and lists its contents: 

```{!, cache=TRUE}
cd /home/jovyan/Phylogenomics/Unknowns_Genomes/
ls
```
-if you got lost here, you can also arrive by going to the home directory first, as follows:

```{!, cache=TRUE}
cd
cd Phylogenomics/Unknowns_Genomes/
ls
```

The following: "Unknown1.fasta  Unknown2.fasta  Unknown3.fasta  Unknown4.fasta  Unknown5.fasta" are all genomes with unknown taxonomic assignments. 

Next, we will copy (cp) one of these to the Known_Genomes directory from here as follows:

```{!, cache=TRUE}
cp Unknown5.fasta ~/Phylogenomics/Known_Genomes/ 
```

Let's change directories back to "Known_Genomes" and confirm that we have a copy of Unknown5.fasta there!
```{!, cache=TRUE}
cd ~/Phylogenomics/Known_Genomes/
```
There it is! - We are ready to re-run GToTree. This time we give it "fasta_names2.txt", which also includes Unknown5.fasta) as the required list of genomes we want treed. The other required option will remain the same "-H Bacteria". Why?. Lastly, we will have GToTree direct our output (results) to another new folder in this directory that we'll call "PhyloGenTree_Unknown5"<br />

Here it goes!: <br />

```{!, cache=TRUE}
GToTree -f fasta_names2.txt -H Bacteria -o PhyloGenTree_Unknown5
```
Watch it run AGAIN (~7 mins) 😃 💻 ! (doesn't get old to me lol).  <br />

Done?<br />

As before, if we list items in the directory, we should see a new directory storing our GToTree results. <br />
```{!, cache=TRUE}
ls
```

Change directory to "PhyloGenTree_Unknown5" and list items there:

```{!, cache=TRUE}
cd PhyloGenTree
ls
```
This is our phylogenomic tree: PhyloGenTree_Unknown5.tre <br />

Now: Follow the same steps as above: <br />
i) download PhyloGenTree_Unknown5.tre from the binder to your computer. <br />
ii) go to this website: https://itol.embl.de/upload.cgi <br />
iii) upload your PhyloGenTree_Unknown5.tre<br />
iv) play with the options on the GUI.<br />
v) export!<br />


**What is the phylogenetic relationship of our chosen unknown to the other genomes/clades in the tree?**
-As you can see our Unknown is a member of the Chloriflexi, yet another microbial marine sponge 🦠 🌊 🧽 MAG. 

# In sum <br />
Today you learned the basics behind command line BLAST (making a db and BLASTing a query against it) and how to use phylogenomic treeing software (GToTree) to ask a meaningful biological questions. <br />

These are useful tools that allow us to answer simple yet important questions about i) microorganisms and their evolutionary relationships to each other (phylogenomics), ii) gene (... and depending on the gene: function/metabolism) presence or absence in an organism or organisms (genomes) or in a particular environment (metagenomes), and many possible iterations of these simple yet powerful core concepts in biology. <br />


** This will be it for today... For the rest our class time, let's talk about potential project ideas given the concepts/tools you've been exposed to so far! Many more new tools coming!<br />

Sneak peak:
Next class: We will use **machine learning** (AI) approaches to look for viruses in medical and environmental metagenomes: Stay tuned!<br />
Nerd Mode 1000: Activated! 🤓 💻 🧬 🧪 🦠 !!!







</pre>
</details>
