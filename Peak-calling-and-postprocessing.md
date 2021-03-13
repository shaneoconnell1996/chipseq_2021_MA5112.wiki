## Peak calling

We will now use a program called MACS (Model-based analysis of ChIP-Seq data) to call peaks. The original paper is well worth a read, with some very clear explanations of the way in which MACS works ([link here](https://genomebiology.biomedcentral.com/articles/10.1186/gb-2008-9-9-r137#Sec1)). The motivation behind this approach is that often we do not know the precise binding site of a read - we have pulled down a read of a certain size but do not know exactly what the offset is. A brief overview of a solution to this problem provided by MACS is as follows: 
* Given a _bandwidth_ size (usually half of the sonication fragment length), the model slides a window of size 2*bandwidth across the genome. 
* Within a given window, peaks enriched relative to a background (the control in this case, or a randomly generated peak distribution without a control file) are determined using a Poisson distribution-based model. 
* Once the enriched peaks are identified, 1,000 of the high quality peaks are taken aside. These 1,000 peaks are split into their positive and negative strands - peaks should typically have a bimodal distribution when decomposed in this way. 
* The average distance between the modes of the positive and negative reads (termed _d_) is calculated; finally, _d/2_ is used as the global offset for all peaks to be shifted towards, reflecting a more accurate estimate of the true binding site underneath a peak. 

For a more detailed discussion, read the paper which is very clear and well explained. 

We can run MACS with the following command: 

```
macs2 callpeak -t Oct4.processed.bam -c gfp.processed.bam -f BAM -g mm -n macs_out --call-summits -B
```

Here, the `-g` flag corresponds to the effective genome size, which, because of the model used to calculate enrichment, determines the significance of the p-values for different peaks. We choose `mm` because we are dealing with _Mus musculus_. The `--call-summits` flag tells MACS we want to use some more sophisticate signal processing information to calculate peak enrichment. Finally, `-B` signals that we would like to keep the fragment pileup in bedGraph format (which we could use for visualization if we wanted). 

## Postprocessing and quality control

Using our MACS outputs, we can determine various quality control outputs. For instance, we can calculate the fraction of reads in peaks - according to [this](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3431496/), for instance, over 5 percent indicates relatively good quality (but this is not a hard and fast rule). We can calculate the fraction of reads in peaks with the following: 

```
# firstly, prepare by converting the BAM file to a bed file
bedtools bamtobed -i Oct4.processed.bam | awk 'BEGIN{OFS="\t"}{$4="N";$5="1000";print $0}' > Oct4.tagAlign

# this just adds extra columns for the bedtools output - we can have a look with head later 

bedtools sort -i macs_out_peaks.narrowPeak | bedtools merge -i stdin | bedtools intersect -u -a Oct4.tagAlign -b stdin | wc -l 

```

This should spit out a number. We can take this number and divide it by the total number of reads (obtained by `wc -l Oct4.tagAlign`) to calculate the fraction of reads in peaks - you should see that it is not great! 

Next we can run the Rscript provided by MACS to view the cross-correlation plot with the following:

```
## after exiting the bash shell
module load R
Rscript macs_out_model.r 
```
The resulting pdf file can be examined to evaluate the cross-correlation plot, which should look something like this:

![](https://github.com/shaneoconnell1996/chipseq_2021_MA5112/blob/main/cross_correlation.png)

This shows us there appears to be one slightly large phantom peak, but otherwise a good enrichment of signal. 

## Visualization with IGV

We can use the interactive genome visualization suite provided by the Broad to examine the peak buildup ourselves - firstly, we need to create indices with samtools **after shelling back into the singularity container**. 

```
samtools index Oct4.processed.bam 
samtools index gfp.processed.bam
```

You can then move both bam files and bai files off the cluster and load them onto IGV. Here is an example of the output below:

![](https://github.com/shaneoconnell1996/chipseq_2021_MA5112/blob/main/example_igv.png)


If you are doing this yourself, bear in mind you need to zoom very far in to see anything. 
