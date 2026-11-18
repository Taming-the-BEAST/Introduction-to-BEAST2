---
author: Jūlija Pečerska,Veronika Bošková,Louis du Plessis
title: Introduction to BEAST2
tracerversion: 1.7.x
figtreeversion: 1.4.x
subtitle: This is a simple introductory tutorial to help you get started with using BEAST2 and its accomplices.
beastversion_tutorial: '2.8.x'
beastversion_package: '2.8'
workflow: Getting started
status: current
keywords:
- molecular clock
- substitution models
- site models
- nucleotide
- Bayesian inference
packages:
- CCD
domains:
- macroevolution
---


The BEAST 2.7 version of this tutorial is available [here](https://github.com/Taming-the-BEAST/Introduction-to-BEAST2/tree/beast2.7).


# Background

Before diving into performing complex analyses with BEAST2 one needs to understand the basic workflow and concepts. While BEAST2 tries to be as user-friendly as possible, the amount of possibilities can be overwhelming.

In this simple tutorial you will get acquainted with the basic workflow of BEAST2 and the software tools most commonly used to interpret the results of  analyses. Bear in mind that this tutorial is designed only to help you get started using BEAST2. This tutorial does not discuss all the choices and concepts in detail, as they are discussed in further  tutorials. Interspersed throughout the tutorial are topics for discussion. These discussion topics are optional, however if you work through them you will have a better understanding of the concepts discussed in this tutorial. Feel free to skip the discussion topics and come back to them later, while running the analysis file, or after finishing the whole tutorial.


----


# Programs used in this Exercise 

### BEAST2 - Bayesian Evolutionary Analysis Sampling Trees 2

BEAST2 ([https://www.beast2.org](https://www.beast2.org)) is a free software package for Bayesian evolutionary analysis of molecular sequences using MCMC and strictly oriented toward inference using rooted, time-measured phylogenetic trees. This tutorial is written for BEAST v{{ page.beastversion_tutorial }} {% cite Bouckaert2014  Bouckaert2019 --file Introduction-to-BEAST2/master-refs %}. BEAST 2.8 can be downloaded from [https://github.com/CompEvol/beast3/releases](https://github.com/CompEvol/beast3/releases).

BEAST 2.8 comes with its own Java, so you do not need to install Java separately. The BEAST 2.8 installers also come with a few packages already installed: **CCD**, which we use at the end of this tutorial, as well as **bModelTest**, **ORC**, **SA** and **starbeast3**. You will see some of these packages appear as options in BEAUti, but we will not use them here.

On macOS, drag the whole `BEAST 2.8.0` folder to your Applications folder and keep its contents together: BEAUti, TreeAnnotator and the other apps use the Java that is bundled inside BEAST.app. The BEAGLE library, which can make BEAST much faster, is optional and is installed separately ([https://github.com/beagle-dev/beagle-lib](https://github.com/beagle-dev/beagle-lib)). Packages are kept in `~/Library/Application Support/BEAST/2.8` (macOS), `~/.beast/2.8` (Linux) or `%USERPROFILE%\BEAST\2.8` (Windows).


### BEAUti2 - Bayesian Evolutionary Analysis Utility

BEAUti2 is a graphical user interface tool for generating BEAST2 XML configuration files.

Both BEAST2 and BEAUti2 are Java programs, which means that the exact same code runs on all platforms. For us it simply means that the interface will be the same on all platforms. The screenshots used in this tutorial are taken on a macOS computer; however, both programs will have the same layout and functionality on both Windows and Linux. BEAUti2 is provided as a part of the BEAST2 package so you do not need to install it separately.

### TreeAnnotator

TreeAnnotator is used to produce a summary tree from the posterior sample of trees using one of the available algorithms. It can also be used to summarise and visualise the posterior estimates of other tree parameters (e.g. node height).

TreeAnnotator is provided as a part of the BEAST2 package so you do not need to install it separately. The summary trees based on conditional clade distributions (CCDs) need the CCD package, which comes with BEAST 2.8.

### Tracer

Tracer ([https://beast.community/tracer](https://beast.community/tracer)) is used to summarise the posterior estimates of the various parameters sampled by the Markov Chain. This program can be used for visual inspection and to assess convergence. It helps to quickly view median estimates and 95% highest posterior density intervals of the parameters, and calculates the effective sample sizes (ESS) of parameters. It can also be used to investigate potential parameter correlations. We will be using Tracer v{{ page.tracerversion }}.


### FigTree

FigTree ([https://beast.community/figtree](https://beast.community/figtree)) is a program for viewing trees and producing publication-quality figures. It can interpret the node-annotations created on the summary trees by TreeAnnotator, allowing the user to display node-based statistics (e.g. posterior probabilities). We will be using FigTree v{{ page.figtreeversion }}.

### DensiTree

Bayesian analysis using BEAST2 provides an estimate of the uncertainty in tree space. This distribution is represented by a set of trees, which can be rather large and difficult to interpret. DensiTree is a program for qualitative analysis of sets of trees. DensiTree allows to quickly get an impression of properties of the tree set such as well-supported clades, distribution of tree heights and areas of topological uncertainty.

DensiTree is provided as a part of the BEAST2 package so you do not need to install it separately.


----

# Practical: Running a simple analysis with BEAST2

This tutorial will guide you through the analysis of an alignment of sequences sampled from twelve primate species. The aim of this tutorial is to co-estimate the gene phylogeny and the rate of evolution. 
More generally, this tutorial aims to introduce new users to a basic workflow and point out the steps towards performing a full analysis of sequencing data within a Bayesian framework using BEAST2.

After completing this tutorial you should be able to:

- Set up all the components of a simple BEAST2 analysis in BEAUti2
- Use a calibration node to calibrate the molecular clock
- Use Tracer, FigTree and DensiTree to check convergence and analyse results


## The Data

Before we can start, we need to download the input data for the tutorial. For this tutorial we use a single NEXUS file, `primate-mtDNA.nex`, which contains a sequence alignment and metadata of the twelve primate mitochondrial genomes we will be analysing. Among other information, the metadata contains information to partition the alignment into 4 regions:

- Non-coding region
- 1st codon positions
- 2nd codon positions
- 3rd codon positions

The alignment file can be downloaded from the Taming the BEAST website at [https://taming-the-beast.org/tutorials/Introduction-to-BEAST2/](https://taming-the-beast.org/tutorials/Introduction-to-BEAST2/) or from Github.

> **Downloading from taming-the-beast.org**
> 
> A link to the alignment file, `primate-mtDNA.nex`, is on the left-hand panel, under the heading **Data**.
> **Right-click** on the link and select **"Save Link As..."** (Firefox and Chrome) or **"Download Linked File As..."** (Safari) and save the file to a convenient location on your local drive. Note that some browsers will automatically change the extension of the file from `.nex` to `.nex.txt`. If this is the case, simply rename the file again. 
>
> Alternatively, if you **left-click** on the link most browsers will display the alignment file. You can then press **File > Save As** to store a local copy of the file. Note that some browsers will inject an HTML header into the file, which will make it unusable in BEAST2 (making this the less preferable option for downloading data files).
>
> In the same way you can also download example `.xml` files for the analyses in this tutorial, as well as _pre-cooked_ output `.log` and `.trees` files. We recommend only downloading these files to check your results or if you become seriously stuck.
>

<br>

> **Downloading from Github**
>
> If you navigate to the Github repository you can either download the raw data files directly from **Github** or clone/download the repository to your local drive.
>
> Note that this tutorial is distributed under a **CC BY 4.0** license, which gives anyone the right to freely use (and modify) it, as long as appropriate credit is given and the updated material is licensed in the same fashion.
>



## Creating the Analysis File with BEAUti

To run analyses with BEAST, one needs to prepare a configuration file in XML format that contains everything BEAST2 needs to run an analysis. A BEAST2 XML file contains: 

- The data (typically a sequence alignment)
- The model specification
- Initial values and parameter constraints
- Settings of the MCMC algorithm
- Output options

Even though it is possible to create such files from scratch in a text editor, it can be complicated and is not exactly straightforward. BEAUti is a user-friendly program designed to aid you in producing a valid configuration file for BEAST. If necessary, that file can later be edited by hand, but it is recommended to use BEAUti for generating the files (at least for the initial round of analysis).


> Begin by starting **BEAUti2**.


### Importing the alignment

To give BEAST2 access to the data, the alignment has to be added to the configuration file. 

> Drag and drop the file `primate-mtDNA.nex` onto the (empty) table in the **Partitions** tab of the open BEAUti window.
>
> Alternatively, use **File > Import Alignment** or click on the **+** in the bottom left-hand corner of the window, then locate and click on the alignment file.
>

BEAUti reads the four character sets defined in the file and creates one partition for each of them: `noncoding`, `1stpos`, `2ndpos` and `3rdpos`.


Once you have done that, the data should appear in the BEAUti window which should look as shown in [Figure 1](#fig:data).

<figure>
	<a id="fig:data"></a>
	<img src="figures/data.png" alt="">
	<figcaption>Figure 1: Data imported into BEAUti2.</figcaption>
</figure>
<br>



### Setting up shared models

A common way to account for site-to-site rate heterogeneity (variation in substitution rates between different sites) is to use a Gamma site model. In this model, one assumes that rate variation follows a Gamma distribution. To make the analysis tractable the Gamma distribution is discretised to a small number of bins (4-6 usually). The mean of each bin then acts as a multiplier for the overall substitution rate. The transition probabilities are then calculated for each scaled substitution rate. To calculate the likelihood for a site, **P(data \| tree, substitution model)** is calculated under each Gamma rate category and the results are summed up to average over all possible rates. This is a handy approach if one suspects that some sites are mutating faster than others but the precise position of these sites in the alignment is unknown or random.

Another way to account for site-to-site rate heterogeneity is to split the alignment into explicit partitions, and specify an independent substitution model for each partition. This is especially relevant when one knows exactly which positions in the alignment are expected to evolve at different rates. In our example, we split the alignment into coding and non-coding regions, and further split the coding region into 1st, 2nd and 3rd codon positions. This information is encoded as metadata into the `.nex` file, which BEAUti automatically processes to produce the four partitions in the **Partitions** tab as shown in [Figure 1](#fig:data).

> **Double-click** on the different partitions (under the **File** column) to view the individual alignments.
>

<figure>
	<a id="fig:2ndpos"></a>
	<img src="figures/2ndpos.png" alt="">
	<figcaption>Figure 2: The partition for the 2nd codon positions in the coding region of the primate mtDNA alignment.</figcaption>
</figure>

<figure>
	<a id="fig:3rdpos"></a>
	<img src="figures/3rdpos.png" alt="">
	<figcaption>Figure 3: The partition for the 3rd codon positions in the coding region of the primate mtDNA alignment.</figcaption>
</figure>
<br>

By looking at the alignments for the 2nd and 3rd codon positions ([Figure 2](#fig:2ndpos) and [Figure 3](#fig:3rdpos)) we can immediately see a clear difference between the two codon positions. For the 2nd codon position many of the ancestral relationships are clear from shared substitutions between groups, for instance between the great apes (_Homo sapiens_, _Pan_, _Gorilla_ and _Pongo_ - humans, chimpanzees, gorillas and orangutans) and between the old-world monkeys (_Macaca fuscata_, _M. mulatta_, _M. fascicularis_ and _M. sylvanus_ - the macaques). The lesser apes (represented by _Hylobates_ - gibbons) share most substitutions with the great apes, but occasionally share a substitution with the macaques. For the 3rd codon position there are many more substitutions and the groupings are not as clear. 

> **Topic for discussion:** Do you think there is a good case for using independent substitution models on the different partitions in the `.nex` file? Do you think this is sufficient for taking all site-to-site rate variation into account? 
>
> How would you account for rate variation between sites _within_ each partition? 
>


Since all of the sequences in this dataset are from the mitochondrial genome (which is not believed to undergo recombination in birds and mammals) they all share the same ancestry. By default, BEAST2 would recover a separate, independent time-calibrated tree for each partition, so we need to make sure that it uses all data to recover only a single shared tree. For the sake of simplicity, we will also assume that the partitions have the same evolutionary branch-rate distribution, and hence share the clock model as well.

To make sure that the partitions share the same evolutionary history we need to link the **clock model** and the **tree** in BEAUti.

> Select all four data partitions in the **Partitions** panel (use **shift+click**) and click the **Link Trees** and **Link Clock Models** buttons.

You will see that the **Clock Model** and the **Tree** columns in the table both changed to say `noncoding`. Now we will rename both models such that the following options and generated log files are easier to read. The resulting setup should look as shown in [Figure 4](#fig:link).

> Click on the first drop-down menu in the **Clock Model** column and rename the shared clock model to `clock`.
>
> Likewise, rename the shared tree to `tree`.


<figure>
	<a id="fig:link"></a>
	<img src="figures/link.png">
	<figcaption>Figure 4: Linked clock and tree models.</figcaption>
</figure>
<br>


### Setting the substitution model

In this analysis all of our sequences come from extant species and were thus all sampled in the present day (assumed to be {% eqinline t = 0 %}). Therefore we do not need to set sampling dates and we skip the **Tip Dates** panel. Next, we need to set the substitution model in the **Site Model** tab.

> Select the **Site Model** tab.

The options available in this panel depend on whether the alignment data are in nucleotides, amino-acids, binary data or general data. The settings available after loading the alignment will contain the default values we normally want to modify.

The panel on the left shows each partition. At the top of the panel on the right you can choose between two kinds of site models: **Gamma Site Model**, which we use here, and **BEAST Model Test**, which comes with the bModelTest package (installed together with BEAST 2.8) and is covered in later tutorials. Remember that we did not link the substitution models in the previous step for the different partitions, so each partition evolves under a different substitution model, i.e. we assume that different positions in the alignment accumulate substitutions differently. We will need to set the site model separately for each part of the alignment as these models are unlinked. However, we think that all partitions evolve according to the same general model (albeit with different parameter values).

> Make sure that `noncoding` is selected and that **Gamma Site Model** is selected in the drop-down menu at the top. 
>
> - Check the **estimate** checkbox for **Substitution Rate**.
> - Set the **Gamma Category Count** to 4.
> - Check the **estimate** box for the **Shape** parameter (it should already be checked).
> - Select **HKY** in the **Subst Model** drop-down menu.
> - Ensure that the **estimate** box for **Kappa** is checked (it should already be checked).
> - Select **Empirical** from the **Frequencies** drop-down menu.
>
> Note that when you checked **estimate** for the substitution rate the greyed out **Fix mean substitution rate** box at the bottom of the window was also automatically checked. 
>

<figure>	
	<a id="fig:subst"></a>
	<img src="figures/substitution.png">
	<figcaption>Figure 5: Site model setup.</figcaption>
</figure>
<br>

The panel should now look like [Figure 5](#fig:subst). 

We are using an HKY substitution model with empirical frequencies. This will fix the frequencies to the proportions observed in the partition. This approach means that we can get a good fit to the data without explicitly estimating these parameters. To model site-to-site rate variation within each partition we use a discrete Gamma site model with 4 categories. Now we _could_ repeat the above steps for each of the remaining partitions or we can take a shortcut.

> Select the remaining three partitions in the list on the left (use **shift+click**). The panel on the right now only shows a **Clone from** drop-down menu and an **OK** button, as in [Figure 6](#fig:clone). 
>
> Select `noncoding` in the **Clone from** drop-down menu and click **OK** to clone the site model for the other three partitions from `noncoding`.

<figure>	
	<a id="fig:clone"></a>
	<img src="figures/clone.png">
	<figcaption>Figure 6: Shortcut to clone site models between partitions.</figcaption>
</figure>
<br>


> **Topic for discussion:** Can you figure out the reason why **Fix mean substitution rate** was automatically checked when you checked **estimate** for the substitution rate?
> Don't worry if you can't figure it out, it is explained in detail in later tutorials.
>




### Setting the clock model

Next, select the **Clock Model** tab at the top of the main window. This is where we set up the molecular clock model. For this exercise we are going to leave the selection at the default value of a strict molecular clock, because this data is very clock-like and does not need rate variation among branches to be included in the model.

> Click on the **Clock Model** tab and view the setup _(but don't do anything)_.

The drop-down menu at the top shows **Strict Clock**. The other clock models offered are **Random Local Clock** and **Optimised Relaxed Clock** (from the ORC package, which is installed together with BEAST 2.8); relaxed clocks are covered in later tutorials. Note that the **estimate** box next to **Clock.rate** is not checked (and greyed out).



### Setting priors

The **Priors** tab allows prior distributions to be specified for each model parameter. The model selections made in the **Site Model** and **Clock Model** tabs determine which parameters are included in the model. For each of these parameters a prior distribution needs to be specified. It is also possible to specify hyperpriors (and hyper-hyperpriors etc.) for each of the model parameters. We also need to specify a prior for the **Tree**. In this example the tree prior is a null model for species diversity over time within the primates.

Here we specify that we wish to use the Calibrated Yule model as the tree prior. This is a simple model of speciation that is generally appropriate when considering sequences from different species.


> Go to the **Priors** tab and select **Calibrated Yule Model** in the drop-down menu next to **Tree.t:tree**.

The **birthRate** parameter measures the rate of speciation in the calibrated Yule model. Its prior is listed as **Calibrated Yule Birth Rate Prior.t:tree** (the parameter itself is called `birthRateY.t:tree`). We will keep BEAUti's default prior for this parameter, but let us have a closer look at it.

> Expand the options for **Calibrated Yule Birth Rate Prior.t:tree** using the arrow button on the left.

The default prior is a log-normal distribution, shown as **Log Normal[0.0,8.0]** in the drop-down menu, with **M** = 0 and **S** = 8. M and S are the mean and the standard deviation of the logarithm of the birth rate (the **Mean In Real Space** box is not checked). BEAUti displays a plot of the prior distribution on the right, as well as a few of its quantiles. This is for easy reference and can help us to decide if a prior is appropriate. Here the median is 1, but the 2.5% quantile is about 1.6e-07 and the 97.5% quantile about 6.5e+06: between them, this prior spans more than 13 orders of magnitude.

> **Default priors in BEAST 2.8**
>
> Up to BEAST 2.7, many of BEAUti's default priors were _improper_. For example, the clock rate had a Uniform prior on {% eqinline (0,\infty) %}, and population sizes had a 1/x prior. An improper prior does not integrate to 1, so it is not a probability distribution. It can lead to an improper posterior, it cannot be sampled from (so you cannot run an analysis that samples from the prior only), and it makes marginal likelihoods (used for model comparison) meaningless.
>
> In BEAST 2.8 the default priors are _proper_, but most of them are very wide. Positive rates and sizes, such as the clock rate, the birth rate and population sizes, get the LogNormal(M=0, S=8) prior you see here. Parameters that lie between 0 and 1, such as the proportion of invariant sites, get a Beta(1,1) prior, which is uniform on [0,1]. A few default priors are informative on purpose: the HKY transition/transversion ratio (**Kappa Prior**) keeps its LogNormal(1, 1.25) prior, and the shape of the Gamma site model (**Gamma Shape Prior**) has an Exponential prior with mean 1, truncated below at 0.1 (shown as **Bounded Real[0.1]**).
>
> "Wide" does not mean "uninformative". A prior like LogNormal(0,8) still puts a lot of weight on absurdly small and absurdly large values, and if the data contain little information about a parameter, the posterior can end up there. The defaults are a safe starting point, not a recommendation: always check that each prior makes sense for your data and your model. In this analysis, the data and the calibration we add below contain plenty of information about the birth rate and the clock rate, so the wide defaults do no harm. Choosing priors is discussed in more detail in later tutorials.
>

If we wanted to add a hyperprior on one of the parameters of the log-normal prior we would check the **estimate** box on the right of that parameter (**M** or **S**). We could also change the starting value of the birth rate by clicking on the **initial = 1.0** button next to the drop-down menu. (In BEAST 2.8 you no longer set lower and upper limits of a parameter in BEAUti: the range of each parameter follows from its domain, for example the positive real numbers for a rate.) Do **not** do this here, as we are **not** adding any hyperpriors or changing starting values in this analysis! 

**We will leave all the priors on their default values!** The BEAUti panel should look as shown in [Figure 7](#fig:priors).

Please note that in general using default priors is frowned upon as priors are meant to convey your prior knowledge of the parameters. It is important to know what information the priors add to the MCMC analysis and whether this fits your particular situation. In our case the default priors are suitable for this particular analysis, however for further, more complex analyses, we will require a clear idea of what the priors mean. Getting this understanding is difficult and comes with experience. The topic of choosing priors is discussed in more detail in later tutorials.


<figure>
	<a id="fig:priors"></a>
	<img src="figures/priors.png">
	<figcaption>Figure 7: The default prior on the birth rate of the calibrated Yule model.</figcaption>
</figure>
<br>



### Adding a calibration node

Since all of the samples come from a single time point, there is no information on the actual height of the phylogenetic tree in time units. That means the tree height (tMRCA) and substitution rate parameters will not be distinguishable and BEAST2 will only be able to estimate their product. To allow BEAST2 to separate these two parameters we need to input additional information that will help calibrate the tree in time.

In a Bayesian analysis, additional information from external sources should be encoded in the form of a prior distribution. Thus, we will have to add a new prior to the model. 


> To add an extra prior to the model, press the **+ Add Prior** button below the list of priors.
>
> A dialog asks **Which prior do you want to add**. Make sure that **MRCA prior** is selected in the drop-down menu, as in [Figure 8](#fig:addprior), and click **OK**.

The other two options, **Sampled Ancestors MRCA prior** and **StarBeast3 MRCA prior**, are added by the SA and starbeast3 packages that are installed together with BEAST 2.8. They are meant for other kinds of analyses (fossilized birth-death and multispecies coalescent models), so do not choose them here.

<figure>
	<a id="fig:addprior"></a>
	<img style="width:40%;" src="figures/add_prior_chooser.png">
	<figcaption>Figure 8: Choosing the type of prior to add.</figcaption>
</figure>
<br>

> You will now see a dialogue box (**Taxon set editor**) that allows you to select a subset of taxa from the phylogenetic tree. Once you have created a taxon set you will be able to add calibration information for its most recent common ancestor (MRCA) later on.
> 
> - Set the **Taxon set label** to `human-chimp`.
> - Locate `Homo_sapiens` in the left hand side list and click the **>>** button to add it to the `human-chimp` taxon set. 
> - Locate `Pan` in the left hand side list and click the **>>** button to add it to the `human-chimp` taxon set.


The taxon set should now look like [Figure 9](#fig:taxa).

> Click the **OK** button to add the newly defined taxon set to the prior list.
>

<figure>
	<a id="fig:taxa"></a>
	<img style="width:60%;" src="figures/taxa.png">
	<figcaption>Figure 9: Calibration node taxon set.</figcaption>
</figure>
<br>

The new prior appears at the bottom of the list of priors: a button labelled **human-chimp.prior**, followed by a drop-down menu for its distribution (which says **[none]** for now), a **monophyletic** checkbox and a **-** button that deletes the prior again.

The new node we have added is a calibrated node on the human-chimpanzee split to be used in conjunction with the Calibrated Yule prior. In order for that to work we need to enforce monophyly. This will constrain the tree topology so that the human-chimp grouping is kept monophyletic during the course of the MCMC analysis.

> Check the **monophyletic** checkbox next to the **human-chimp.prior**.


We now need to specify a prior distribution on the calibration node based on our prior knowledge from fossils in order to calibrate our tree. We will use a Normal distribution with mean 6 MYA and a standard deviation of 0.5 million years. This will give a central 95% range of about 5-7 million years, which roughly corresponds to the current consensus estimate of the date of the most recent common ancestor of humans and chimpanzees.

> Select **Normal** from the drop-down menu to the right of the newly added **human-chimp.prior**.
>
> - Expand the distribution options using the arrow button on the left.
> - Set the **Mean** of the distribution to **6**.
> - Set the **Sigma** of the distribution to **0.5**.


The final setup of the calibration node prior should look as shown in [Figure 10](#fig:calibration). The 2.5% and 97.5% quantiles of this prior are 5.02 and 6.98.

<figure>
	<a id="fig:calibration"></a>
	<img src="figures/calibration.png">
	<figcaption>Figure 10: Calibration node prior setup.</figcaption>
</figure>


> **Topic for discussion:** After setting the calibration node prior a new prior, **Clock Prior.c:clock** (the prior on the clock rate `clockRate.c:clock`), magically appeared in the priors tab! If you go back to the **Clock Model** tab you'll see that the **estimate** box next to **Clock.rate** is now checked and greyed out (cannot be unchecked).
>
> What just happened? Which prior did the clock rate get?


### Setting the MCMC options

Finally, the **MCMC** tab allows us to control the length of the MCMC chain and the frequency of stored samples. It also allows one to change the output file names.

> Go to the **MCMC** tab.


The **Chain Length** parameter specifies the number of steps the MCMC chain will make before finishing (i.e. the number of proposals, whether they are accepted or not). This number depends on the size of the dataset, the complexity of the model and the precision of the answer required. The default value of 10'000'000 is arbitrary and should be adjusted accordingly. For this small dataset we initially set the chain length to 1'000'000 such that this analysis will take only a minute or so on most modern computers (rather than hours). We leave the **Store Every**, **Pre Burnin** and **Num Initialization Attempts** fields at their default values.

> Set the **Chain Length** to 1'000'000.

Below these general settings you will find the logging settings. Each particular option can be viewed in detail by clicking the arrow to the left of it. You can control the names of the log files and how often values will be stored in each of the files.

Start by expanding the **tracelog** options. This is the log file you will use later to analyse and summarise the results of the run. The **Log Every** parameter for the log file should be set relative to the total length of the chain. Sampling too often will result in very large files with little extra benefit in terms of the accuracy of the analysis. Sampling too sparsely will mean that the log file will not record sufficient information about the distributions of the parameters. We normally want to aim to store no more than 10'000 samples so this should be set to no less than chain length/10'000. For this analysis we will make BEAST2 write to the log file every 200 samples.

> Expand the **tracelog** options.
> 
> - Set the **Log Every** parameter to **200**.
> - Leave the filename as is (`$(filebase).log`).
>

Next, expand the **screenlog** options. The screen output is simply for monitoring the program's progress. Since it is not so important, especially if you run your analysis on a remote computer or a computer cluster, the **Log Every** can be set to any value. However, if it is set too small, the sheer quantity of information being displayed on the screen will actually slow the program down. For this analysis we will make BEAST2 log to screen every 1'000 samples, which is the default setting.

> Expand the **screenlog** options.
>
> - Leave the **Log Every** parameter at the default value of 1'000.

Finally, we can also change the tree logging frequency and the name of the tree file by expanding **treelog.t:tree**. For big trees with many taxa each individual tree will already be quite large, thus if you log lots of trees the tree files can easily become extremely large. You will be amazed at how quickly BEAST can fill up even the biggest of drives if the tree logging frequency is too high! For this reason it is often a good idea to set the tree logging frequency lower than the trace log (especially for analyses with many taxa). However, be careful, as the post-processing steps of some models (such as the Bayesian skyline plot) require the trace and tree logging frequencies to be identical!

> Expand the **treelog.t:tree** options.
>
> - Set the **File Name** to `primate-mtDNA.trees` (the default name, `$(filebase)-$(tree).trees`, would give `primate-mtDNA-tree.trees`).
> - Leave the **Log Every** parameter at the default value of 1'000.

The final setup should look as in [Figure 11](#fig:logs).

<figure>
	<a id="fig:logs"></a>
	<img src="figures/logs.png">
	<figcaption>Figure 11: Logging options.</figcaption>
</figure>

### Generating the XML file

We are now ready to create the BEAST2 XML file. This is the final configuration file BEAST2 can use to execute the analysis.

> Save the XML file under the name `primate-mtDNA.xml` using **File > Save**.

Because the **File Name** of the tracelog is `$(filebase).log`, BEAST2 will write the trace log to a file named after the XML file, `primate-mtDNA.log`.

<br>


----

## Running the analysis

Now run BEAST2 and provide your newly created XML file as input. You can also change the **random number seed** for the run. This number is the starting point of a pseudo-random number chain BEAST2 will use to generate the samples. As computers are unable to generate truly random numbers, we have to resort to generating deterministic sequences of numbers that only look random, but will be identical when the starting seed is the same. If your MCMC run converges to the true posterior then you will be able to draw the same conclusions regardless of which random seed is provided. To reproduce the results of a run as closely as possible you need to start it with the same random number seed. Note, however, that in BEAST 2.8 even two runs with the same seed are not exactly identical: some of the operators that BEAUti sets up (the adaptable operator samplers, used here for example for the kappa, Gamma shape and clock rate parameters) learn which proposals work best partly from how long each proposal takes to compute. Two runs with the same seed therefore start in the same way, but eventually take different paths. Their results agree statistically, but your numbers will differ slightly from those shown in the figures.

> Run the **BEAST2** program.
>
> - Click **Choose file...** next to **Input file:** and select `primate-mtDNA.xml`.
> - Set the **Random number seed:** to **777** (or pick your favourite number).
> - Leave the other settings at their default values.
>

The drop-down menu below **Input file:** decides what happens if the output files already exist: with the default, **default: only write new log files**, BEAST2 stops instead of overwriting them, and with **overwrite: overwrite log files** it replaces them. Under **Run options**, **Prefer use of** is set to **Automatic**: BEAST2 then uses the BEAGLE library if it is installed, which makes the analysis run faster. The **Beagle Info** button tells you whether BEAGLE was found.

<figure>
	<a id="fig:beast"></a>
	<img style="width:80%;" src="figures/beast.png">
	<figcaption>Figure 12: BEAST2 setup for the analysis.</figcaption>
</figure>
<br>

The BEAST2 window should look similar to [Figure 12](#fig:beast). 

> Run **BEAST2** by clicking the `Run` button.

BEAST2 will run until the specified number of steps in the chain is reached. While it is running, it will print the screenlog values to a console and store the tracelog and tree log values to files located in the same folder as the configuration XML file. The screen output will look approximately as shown in [Figure 13](#fig:beast_out). With the seed 777, BEAST2 prints a start likelihood of about -7773.9369 (the line **Start likelihood:**, printed above the screen log).


<figure>
	<a id="fig:beast_out"></a>
	<img style="width:80%;" src="figures/beast_out.png">
	<figcaption>Figure 13: BEAST2 screen output for the analysis.</figcaption>
</figure>
<br>

The window will remain open when BEAST2 has finished running the analysis. Your log and trees files are already saved at this point. The screen output itself, which contains some information about the hardware configuration, initial values, operator acceptance rates and running time that is not stored in the other output files, is not saved when you close the window, so copy it first if you want to keep it.



> **Topic for discussion:** While the analysis is running see if you can identify which parts of the setup in BEAUti are concerned with the data, the model and the MCMC algorithm. 
>
> Open the XML file in your favourite text editor. Can you recognize any of the values you set in BEAUti? Can you identify the data, model specification and MCMC settings in the XML file? 
>
> Can you find the likelihood, priors and hyperpriors in the XML file?
>


----

## Analysing the results

Once BEAST2 has finished running, open Tracer to get an overview of BEAST2 output. When the main window has opened, choose `File > Import Trace File...` and select the file called `primate-mtDNA.log` that BEAST2 has created, or simply drag the file from the file manager window into Tracer. 

> Open **Tracer**. Drag and drop the `primate-mtDNA.log` file that BEAST2 created into the open Tracer window.
> 
> Alternatively, use **File > Import Trace File...** (or press the **+** button below the **Trace Files** panel)
> then locate and click on `primate-mtDNA.log`.
>

The Tracer window should look as shown in [Figure 14](#fig:tracer_bad).

<figure>
	<a id="fig:tracer_bad"></a>
	<img src="figures/tracer_bad.png">
	<figcaption>Figure 14: Tracer showing a summary of the BEAST2 run of primate data with MCMC chain length of 1'000'000.</figcaption>
</figure>
<br>

Tracer provides a few useful summary statistics on the results of the analysis. On the left side in the top window it provides a list of log files loaded into the program at the moment. The window below shows the list of statistics logged in each file. For each statistic it gives a list of summary values such as the mean, standard error, median, and others it can compute from the data. The summary values are displayed in the top right window and a histogram showing the distribution of the statistic is in the bottom right window. 

The log file contains traces for the posterior (this is the natural logarithm of the product of the tree likelihood and the prior density), prior, the likelihood, tree likelihoods and other continuous parameters. Selecting a trace on the left brings up the summary statistics for this trace on the right hand side. When first opened, the **posterior** trace is selected and various statistics of this trace are shown under the **Estimates** tab.

For each loaded log file we can specify a **Burn-In**, which is shown in the file list table (top left) in Tracer. The burn-in is intended to give the Markov Chain time to reach its equilibrium distribution, particularly if it has started from a bad starting point. A bad starting point may lead to over-sampling regions of the posterior that actually have very low probability, before the chain settles into the equilibrium distribution. Burn-in allows us to simply discard the first _N_ samples of a chain and not use them to compute the summary statistics. Determining the number of samples to discard is not a trivial problem and depends on the size of the dataset, the complexity of the model and the length of the chain. A good rule of thumb is to always throw out at least the first 10% of the whole chain length as the burn-in (however, in some cases it may be necessary to discard as much as 50% of the MCMC chain).

Select the **Tree.height** statistic in the left hand list to look at the tree height estimated jointly for all partitions in the alignment. Tracer plots the (marginal posterior) histogram for the selected statistic and also give you summary statistics such as the mean and median. The 95% HPD stands for *highest posterior density interval* and represents the most compact interval on the selected statistic that contains 95% of the posterior density. It can be loosely thought of as a Bayesian analogue to a confidence interval. The **Tree.height** statistic gives the marginal posterior distribution of the age of the root of the entire tree (that is, the tMRCA).

> Select **Tree.height** in the bottom left hand list in Tracer and view the different summary statistics on the right.

You can also compare estimates of different parameters in Tracer. Once a trace file is loaded into the program you can, for example, compare estimates of the different mutation rates corresponding to the different partitions in the alignment. 

> Select all four mutation rates by clicking the first mutation rate (**mutationRate.1stpos**), then holding **Shift** and clicking the last mutation rate (**mutationRate.noncoding**).
>
> Select the **Marginal Density** tab on the right to view the four distributions together.
>
> Select different options in the **Display** drop-down menu to display the posterior distributions in different ways.

You will be able to see all four distributions in one plot, similar to what is shown in [Figure 15](#fig:tracer_comparison).


<figure>
	<a id="fig:tracer_comparison"></a>
	<img src="figures/Tracer_comparison_KDE.png">
	<img src="figures/Tracer_comparison_violin.png">
	<img src="figures/Tracer_comparison_box.png">
	<figcaption>Figure 15: Tracer showing the four marginal probability distributions of the mutation rates in each partition of the alignment. The figure at the top shows the marginal distributions plotted with a Kernel Density Estimation (KDE), in the middle as violin plots and at the bottom as box and whisker plots.</figcaption>
</figure>
<br>

> **Topic for discussion:** What can you deduce from the marginal densities of the 4 mutation rates? Does this make biological sense?
>
> Why do you think the mutation rate of non-coding DNA is similar to the rates of 1st and 2nd codon positions? (display the legend on the plot to help with your analysis).



### Analysing the posterior estimate quality

Two very important summary statistics that we should pay attention to are the Auto-Correlation Time (ACT) and the Effective Sample Size (ESS). ACT is the average number of states in the MCMC chain that two samples have to be separated by for them to be uncorrelated, i.e. for them to be independent samples from the posterior. The ACT is estimated from the samples in the trace (excluding the burn-in). The ESS is the number of independent samples that the trace is equivalent to. This is calculated as the chain length (excluding the burn-in) divided by the ACT.

The ESS is in general regarded as a quality-measure of the resulting sample sequence. It is unclear how to determine exactly how large should the ESS be for an analysis to be trustworthy. In general, an ESS of 200 is considered high enough to make the analysis useful. However, this is an arbitrary number and you should always use your own judgment to decide if the analysis has converged or not. As you can see in [Figure 14](#fig:tracer_bad), ESS values below 100 are coloured in red, which means that we should not trust the value of the statistics, and ESS values between 100 and 200 are coloured in yellow. In our run (with a burn-in of 10%), seven parameters have an ESS below 100, the lowest being **kappa.3rdpos** with an ESS of about 40, and five more (two parameters, the prior and two tree likelihoods) have an ESS between 100 and 200.

If a lot of statistics have red or yellow coloured ESS values, we have not sufficiently explored the posterior space. This is most likely a result of the chain not running long enough. Try running the same analysis as before, but with a longer chain. 

Note that BEAUti 2.8 can only load XML files that were made with BEAUti 2.8. If you try to load a file made with an earlier version of BEAUti (for example the XML files of the BEAST 2.7 version of this tutorial), BEAUti refuses it with a warning headed "Can't open a BEAST 2 analysis". BEAST 2.8 itself can still run most of these files.

> First load the XML configuration file into BEAUti again by pressing **File > Load** and select the `primate-mtDNA.xml` file. Within BEAUti, go to the **MCMC** tab:
>
> - Change the **Chain Length** to **10'000'000**.
> - Expand the **tracelog** options and change **Log Every** to **1'000**.
> - Expand the **treelog.t:tree** options and change the **File Name** to `primate-mtDNA_long.trees`, in order to not overwrite the trees of the previous analysis.
>
> Save the file under the name `primate-mtDNA_long.xml` using **File > Save As**. Since the trace log is named after the XML file, it will be called `primate-mtDNA_long.log`.
>
> Run BEAST2 again with the updated configuration file and the same seed of **777**. 

This will take a bit more time (about 5 minutes on our computer). [Figure 16](#fig:tracer_better) shows the estimates from a longer run. In this case all parameters have ESS values larger than 200 (the lowest is again **kappa.3rdpos**, with an ESS of about 420). Remember that MCMC is a stochastic algorithm, so your numbers will not be exactly the same as those depicted in the figure, even if you use the same seed.

<figure>
	<a id="fig:tracer_better"></a>
	<img src="figures/tracer_good.png">
	<figcaption>Figure 16: Tracer showing a summary of the BEAST2 run with MCMC chain length of 10'000'000.</figcaption>
</figure>
<br>


Tracer also allows us to look for correlations between parameters under the **Joint Marginal** tab, as shown in [Figure 17](#fig:tracer_joint) for **Tree.height** and **clockRate**. When two parameters are highly correlated this can lead to poor convergence of the MCMC chain (more on this in later tutorials). 

<figure>
	<a id="fig:tracer_joint"></a>
	<img src="figures/tracer_joint.png">
	<figcaption>Figure 17: Correlation between the tree height and clock rate estimates.</figcaption>
</figure>
<br>

We can also look at correlations between more than two parameters.

> Select all 4 mutation rates again
> 
> - Navigate to the **Joint Marginal** tab
> - Check **Show points**

The panel should look like [Figure 18](#fig:tracer_covariance). The ellipses represent the covariance between pairs of parameters and make it easy to identify which pairs are correlated or anti-correlated. Is there a strong correlation or anti-correlation between some of our mutation rate parameters?

<figure>
	<a id="fig:tracer_covariance"></a>
	<img src="figures/tracer_covariance.png">
	<figcaption>Figure 18: Correlations between the mutation rate parameters.</figcaption>
</figure>
<br>

> **Topic for discussion:** We have not explored the **Trace** tab in Tracer at all!
>
> The **Trace** tab is primarily a diagnostic tool for checking convergence to the posterior, assessing the length of the burn-in and whether or not the chain is mixing well. There is a good argument to be made for this being the _most important_ tab in the Tracer program and that it is the first tab users should look at. 
> 
> Have a look at the individual parameter traces in the **Trace** tab, in both the short and long log files. Can you figure out why ESS values for some parameters are higher than others? 
> 
> Do you think a burn-in of 10% is sufficient for this analysis?
>



### Analysing tree estimates

In addition to generating a sample of parameter estimates, BEAST2 also produces a posterior sample of phylogenetic time-trees. It's important to verify that these trees have also converged. However, this is a complex topic that requires a more detailed explanation. To keep things concise, we will skip it here. For more information, please refer to the [Tree ESS Tutorial](https://linguaphylo.github.io/tutorials/tree-ess/). 

The trees we obtained from the analysis need to be summarised too before any conclusions about the quality of the posterior estimate can be made. One way to summarise them is by using the program TreeAnnotator. The _maximum clade credibility_ tree (MCC) is the default summary method in TreeAnnotator. To produce MCC trees TreeAnnotator takes the set of trees and finds the best supported tree by maximising the product of the posterior clade probabilities. It will then annotate this representative summary tree with the mean ages of all the nodes and the corresponding 95% HPD ranges as well as the posterior clade probability for each node. A new point estimate, based on a _conditional clade distribution_ (CCD), has been proposed {% cite berling2025 --file Introduction-to-BEAST2/master-refs %}. It has been shown to outperform MCC in terms of accuracy (based on Robinson-Foulds distance to the true tree) and precision (how different are the point estimates calculated for replicate MCMC chains). CCD methods may produce a tree that would be well supported but has not been sampled during MCMC. This is beneficial for large trees and complex parameter regimes. Since both methods are still widely used, we show how to use them to summarise the posterior tree distribution. Here we summarise the trees of our first run, `primate-mtDNA.trees`, with both methods. **To save time, you may run just one method and compare it to the other using the example below.**

#### Producing MCC tree

> Open **TreeAnnotator**.
> 
> Make sure the **Burn in percentage:** is set to **10** (the default) to discard the first 10% of trees in the log file.

The next option, the **Posterior probability limit:**, specifies a limit such that if a node is found at less than this frequency in the sample of trees (i.e. has a posterior probability less than this limit), it will not be annotated. For example, setting it to 0.5 means that only nodes seen in the majority (more than 50%) of trees will be annotated. The default value is 0, which we will leave as is, and which means that TreeAnnotator will annotate all nodes.

> Leave the **Posterior probability limit:** at the default value of **0.0**.

For the **Target tree type:** option you can either choose a specific tree from a file or ask TreeAnnotator to find a tree in your sample. The default option which we will leave, **Maximum clade credibility tree**, finds the tree with the highest product of the posterior probability of all its nodes.

> Leave the **Target tree type:** at the default value of **Maximum clade credibility tree**.

Next, select **Mean heights** for the **Node heights:** (the default is **Common Ancestor heights**). This sets the heights (ages) of each node in the tree to the mean height across the entire sample of trees for that clade.

> Select **Mean heights** in the **Node heights:** drop-down menu.

Finally, we have to select the input tree log file and set an output file. 

> Click **Choose file...** next to **Input Tree File:** and choose `primate-mtDNA.trees`.
>
> Set the **Output File:** to `Primates.MCC.tree`.

The setup should look as shown in [Figure 19](#fig:treeannot). You can now run the program.

<figure>
	<a id="fig:treeannot"></a>
	<img style="width:80%;" src="figures/treeannot.png">
	<figcaption>Figure 19: TreeAnnotator MCC tree setup</figcaption>
</figure>
<br>

#### Producing CCD0 tree

To produce a CCD0 summary tree, TreeAnnotator needs the **CCD** package. CCD comes with BEAST 2.8: it is installed together with BEAST, so you normally only need to check that it is there.

> Open **BEAUti** and select **File > Manage Packages**.
> 
> Check that **CCD** is listed with a version number in the **Installed** column, as in [Figure 20](#fig:installCCD).
>
> If it is not installed (for example in a BEAST installation that did not come with the bundled packages), select **CCD** in the list and click **Install/Upgrade**.
> 
> Click **Close** and close BEAUti. If you had to install CCD, also close and reopen TreeAnnotator.

<figure>
	<a id="fig:installCCD"></a>
	<img style="width:80%;" src="figures/installCCD0.png">
	<figcaption>Figure 20: The CCD package in the BEAST 2 Package Manager</figcaption>
</figure>
<br>

Now you can proceed to make CCD0 tree:

> Open **TreeAnnotator**.
> 
> Repeat all the steps in TreeAnnotator as when making the MCC tree, except for **Target tree type:** and **Output File:**.
>
> For **Target tree type:** select **MAP (CCD0)** from the drop-down list. 
>
> Set the **Output File:** to `Primates.CCD0_MAP.tree`.

 The setup should look as shown in [Figure 21](#fig:treeannot_CCD). You can now run the program.

<figure>
	<a id="fig:treeannot_CCD"></a>
	<img style="width:80%;" src="figures/treeannot_CCD0.png">
	<figcaption>Figure 21: TreeAnnotator CCD0 tree setup</figcaption>
</figure>
<br>

TreeAnnotator can also be run from the command line, which is handy for large tree files or on a computer cluster. The `treeannotator` program is in the `bin` folder of your BEAST installation, and the two summary trees above can be made with:

```
treeannotator -burnin 10 -height mean primate-mtDNA.trees Primates.MCC.tree
treeannotator -burnin 10 -height mean -topology CCD0 primate-mtDNA.trees Primates.CCD0_MAP.tree
```


### Visualising the tree estimate

Finally, we can visualise the tree with one of the available pieces of software, such as FigTree.

#### Visualising the MCC tree

> Open **FigTree**. Use **File > Open** then locate and click on `Primates.MCC.tree`.
>
> - Expand **Trees** options, check **Order nodes** and select **decreasing** from the drop-down menu.
> - Expand the **Tip Labels** options and increase the **Font Size** until it is readable. 
> - Check the **Node Bars** checkbox, expand the options and select `height_95%_HPD` from the **Display** drop-down menu.
> - Check the **Node Labels** checkbox, expand the options and select `posterior` from the **Display** drop-down menu.
> - Increase the **Font Size** until it is readable.
> - Uncheck the **Scale Bar** checkbox.
> - Check the **Scale Axis** checkbox, expand the options, check **Reverse axis** and increase the **Font Size**.
>


<figure>
	<a id="fig:figtree_MCC"></a>
	<img src="figures/figtree.png">
	<figcaption>Figure 22: FigTree visualisation of the estimated MCC tree.</figcaption>
</figure>
<br>

Your tree should now look something like [Figure 22](#fig:figtree_MCC). We first ordered the tree nodes. Because there are many ways to draw the same tree ordering nodes makes it easier for us to compare different trees to each other. The node bars we added represent the 95% HPD interval for the age of each node in the tree, as estimated by the BEAST2 analysis. The node labels we added gives the posterior probability for a node in the posterior set of trees (that is, the trees logged in the tree log file, after discarding the burn-in). We can also use FigTree to display other statistics, such as the branch lengths, the 95% HPD interval of a node etc. The exact statistics available will depend on the model used.

#### Visualising CCD0 tree

To visualise the CCD0 tree, follow the same steps as above, but open the `Primates.CCD0_MAP.tree` at the first step. [Figure 23](#fig:figtree_CCD) shows the resulting tree.

<figure>
	<a id="fig:figtree_CCD"></a>
	<img src="figures/figTree_CCD.png">
	<figcaption>Figure 23: FigTree visualisation of the estimated CCD0 tree.</figcaption>
</figure>
<br>


> **Topics for discussion:** The posterior probabilities tell us which clades are highly supported and the node bars tell us how confident we are about their divergence times. 
>
> - Are all clades well-supported? How about their ages?
> - Look at the 95% HPD interval for the age of the apes (_Hylobates, Pongo, Gorilla, Pan_ and _Homo sapiens_). Does the estimated age agree with your prior knowledge?
> - What about the divergence time between old-world and new-world monkeys? (_Saimiri sciureus_ is the only new-world monkey in this dataset).
> - One of the CCD0 summary method advantages is that it can evaluate tree topologies that were not sampled during the MCMC. In which scenario would the MCC and CCD0 trees be (almost) the same? Does it then make sense that for our dataset the MCC and CCD0 summary tree topologies and clade posterior supports are practically identical?


### Visualising tree posteriors (optional)

The MCC tree is one way of summarising the posterior distribution of trees as a single tree, annotated with extra information on some nodes to represent the uncertainty in the tree estimates. Just as summarising the posterior distributions of a continuous parameter as a median and confidence interval throws away a lot of information (such as the shape of the distribution) a lot of information is lost when summarising a set of trees as an MCC tree. However, it is significantly more difficult to visualise the set of posterior trees.

One possibility is to use the program **DensiTree**. DensiTree does not need a summary tree (so we do not need to run TreeAnnotator prior to using DensiTree) to be able to visualise the estimates. 


> Open **DensiTree**. Use **File > Load** then locate and click on `primate-mtDNA.trees`.
> 
> Expand the **Show** options and check the **Consensus Trees** checkbox.
> 

You should now see many lines corresponding to all the individual trees sampled by your MCMC chain. You can also clearly see a pattern across all of the posterior trees. 

> In order to see the support for the topology, select the **Central** view mode. 
>
> Now expand the **Clades** menu, check the **Show clades** checkbox and the **text** checkbox for the **Support**. 

The tree should look as shown in [Figure 24](#fig:densitree).


<figure>
	<a id="fig:densitree"></a>
	<img src="figures/densitree.png">
	<figcaption>Figure 24: DensiTree visualisation of the tree sample.</figcaption>
</figure>
<br>

You can also view all of the different clades and their posterior probabilities by selecting **Help > View clades**. In this particular run there is little uncertainty in the tree estimate with respect to clade grouping, as almost every clade has 100% support.


> **Topics for discussion:** The Yule model for speciation has one parameter (`birthRateY.t:tree`, logged as **birthRateY**), representing the speciation rate. This model assumes that there is no extinction and thus that all taxa are sampled.
>
> - What are the units for **birthRateY**? From your analysis, can you figure out the average time it takes for a speciation event to occur? (Have a look at the tracelog).
> - Is the Yule model an appropriate model to use here?
> - In the dataset there is a much larger sampling proportion for the great apes (4/8 extant species) than for lemurs, tarsiers and new-world monkeys (one species each). Do you think unequal sampling proportions are an issue?
> 

----

# Acknowledgment

The content of this tutorial is based on the [Divergence Dating Tutorial with BEAST 2.0](https://github.com/CompEvol/beast2/blob/v2.4.0/doc/tutorials/DivergenceDating/DivergenceDatingTutorialv2.0.3.pdf) tutorial by Drummond, Rambaut, and Bouckaert.

# Useful Links

- [Bayesian Evolutionary Analysis with BEAST 2](https://www.beast2.org/book/) {% cite BEAST2book2014 --file Introduction-to-BEAST2/master-refs %}
- BEAST 2 website and documentation: [https://www.beast2.org/](https://www.beast2.org/)
- BEAST 2.8 releases: [https://github.com/CompEvol/beast3/releases](https://github.com/CompEvol/beast3/releases)
- BEAST 1 website and documentation: [https://beast.community](https://beast.community)
- Join the BEAST user discussion: [https://groups.google.com/g/beast-users](https://groups.google.com/g/beast-users)
- [Tree ESS Tutorial](https://linguaphylo.github.io/tutorials/tree-ess/)

---- 

# Relevant References

{% bibliography --cited --file Introduction-to-BEAST2/master-refs %}





