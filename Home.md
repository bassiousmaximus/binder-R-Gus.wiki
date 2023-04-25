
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



## 4. BLAST: The most universal tool in bioinformatics 🚧


<details>
<summary> Command line BLAST! </summary>
<br>
Explore the contents of the BLAST directory. 
<br><br>

to enter the directory, type the following command.
```{!, cache=TRUE}
ls
cd BLAST
ls
```

In this directory you will see two other directories titled "Genome" and "Metagenome" and a single document containing a recA nucleic acid sequence. <br />

To have a look at the recA.fasta file try this:

```{!}
less recA.fasta
```
Note: press the lowercase letter "q" on your keyboard to exit the "less" view...

We will look for this gene in the genome and metagenome stored in the other folders!<br />
So, lets place a copy of this file (recA.fasta) into each one of those directories as follows:

```{!}
cp recA.fasta Genome
cp recA.fasta Metagenome
```
# Using BLAST to find a gene within a Genome
Now, navigate into the **Genome** directory to BLAST the recA gene against a complete genome: 

```{!}
cd Genome
ls
```
You should see two files here: "bin40.fasta", a genome of a Gamma-proteobacterium that is a marine Sponge symbiont  :ocean: :microbe: , and "recA.fasta" which we copied over in the last step!<br />

Now, build a BLAST database:

```{!}
makeblastdb -in bin40.fasta -dbtype nucl -out Gdb -max_file_sz 100000000 -parse_seqids
```
-That was fast!<br />

Let's have a look at the output: <br />
```{!}
ls
```
Note that the "database" is split into different files that all start with "Gdb."

Next, we can finally execute the BLAST command! <br />
(which blast algorithm and why?)... <br />

Also, this is you most complex command thus far. What do you think the options mean?

```{!}
tblastx -query recA.fasta -db Gdb -evalue 1e-60 -max_target_seqs 50 -outfmt "6 qseqid sseqid qlen length pident evalue bitscore qstart qend sstart send" -out GBlast_RecA.txt
```
The output is stored here: GBlast_RecA.txt <br />

Let's have a look:
```{!}
ls
less GBlast_RecA.txt
```
Note: pressing lowecase "q" will get you out of view mode.

To interpret the output, we have to recall this: <br />

qseqid sseqid qlen length **pident** **evalue** bitscore qstart qend sstart send<br />

which matches to this:
MG194538.1 gb|MPMQ01000015.1| 618 206 **76.214 1.98e-96** 346 1 618 24238 2362<br />

**Final interpretation**: A RecA homologue is present in this genome!<br />


# Using BLAST to find a gene within a Metagenome <br />

Let's go back to the home directory with:

```{!}
cd 
```
Look around [ie: "list" (ls) the contents]:
```{!}
ls
```
Now, navigate into the **Metagenome** directory to within the BLAST directory as before: <br />

Can be done in one step: 

```{!}
cd BLAST/Metagenome/
```

or two steps:

```{!}
cd BLAST
cd Metagenome
```

List the contents:
```{!}
ls
```
You should see two files here: "ChickenGutMG.fasta", sequences for all the DNA collected from chicken ceca, and "recA.fasta" which we copied over earlier! :chicken: <br />

Now, build a BLAST database, as before:<br />

Note: Keep in mind what changes below (input file name & your db's prefix):

```{!}
makeblastdb -in ChickenGutMG.fasta -dbtype nucl -out MGdb -max_file_sz 100000000 -parse_seqids
```

-That was fast! (It almost always is, else, why use a computer... lol) <br />

Please note we that, for human-reader purposes, we changed the db's to MGdb for "MetaGenome". <br />

have a look:
```{!}
ls
```

Moving on to the alignment(s):<br />

Take a second to understand what's changed this time around...

```{!}
tblastx -query recA.fasta -db MGdb -evalue 1e-60 -max_target_seqs 50 -outfmt "6 qseqid sseqid qlen length pident evalue bitscore qstart qend sstart send" -out MGBlast_RecA.txt
```
Cool! - do we see an output file?:

```{!}
ls
```
There it is!<br />

Let's have a inside look:

```{!}
less MGBlast_RecA.txt
```

How many homologues do we have significant alignments against?<br />

Given that we are working with a metagenome, does this result make sense?<br />

Note: press "q" to exit view mode. <br />

Clear your screen if you haven't already...

```{!}
clear
```
And... remember, all of your activity during the session is stored and may be accessed as follows:


```{!}
history
```
and cleared again...

```{!}
clear
```

**Final interpretation**: A RecA homologues are present in this metagenome!<br />



# Takehome points: <br />
i) Blast is easy to use in a command line format!<br />
ii) Just make a db and execute the command. <br />
iii) Today we only BLASTed a single gene but this can also be done with a library of genes. This is particularly useful when the query sequences are gene markers for known functions/metabolism (eg: methanogenesis, photosynthesis, antimicrobial resistance, etc.)! <br />
iv) Your custom db can be anything you want.<br />
v) Gold mine for very specific hypothesis generation and testing, as we'll further discuss briefly. <br />



</pre>
</details>

## 5. Phylogenomics: Exploring evolutionary relationships of organisms 🚧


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
