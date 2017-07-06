This document outlines the bioinformatic steps used to isolate single copy nuclear introns of a desired size by use of a genome and two sets of transcriptome reads. When appropriate, the perl scripts and associated files are included in the corresponding numbered directory. In other cases, command syntax for external software, a bash command file, or a description of a process is given.

1. Genome Data Preparation

* a. CDS fasta files and genome annotation files were downloaded  from [www.citrusgenomedb.org ](www.citrusgenomedb.org ) -accessed August 2014
* b. mrna names were selected from the genome annotation file --
`grep 'mRNA' Csinensis_v1.0_gene.gff3 | awk '{print $9}' | awk 'BEGIN{FS= ";"}{print $4}'| sed 's/Parent=//' | sed 's/m.g/m/' > mrnaNames`
* b. Intron sizes were extracted by use of the genome annotation file -- `get_intron_size.pl`
* c. mrna names were associated with the intron sizes
`paste mrnaNames intronsize > mrnaIntronSize`
* d. Select single isoform genes from the the mrnaIntronSize file
`sort mrnaNames | uniq -c | sort | awk '<2' | awk '{print }' > singlemrnaNames`
`grep -f singlemrnaNames  mrnaIntronSize > singlemRNAintrons`
* e. The number of columns (i.e. each represent an intron size) were counted
`awk '{print NF}' singlemRNAintrons | sort -nu | tail -n 1`
##sort for mrna with introns of 500-1100 base pairs according to intron file for each column 
awk '$4>500&&$4<1000' singlemRNAintrons >> singlemRNAintrons_small  
awk '$5>500&&$5<1100' singlemRNAintrons >> singlemRNAintrons_small  
##Do this for as many columns as necessary

e. 

Select sequences that contain at least one intron of 500-1100 bps -- 

2. CDS sequences were filtered for single isoform mRNAs for ease of processing.
3. Of these single isoform mRNAs, those with introns of desired size (e.g. 500-1100bps) were selected to increase the chance that the markers would have sufficient characters but still be easily amplified by PCR.

* Extract intron sizes between each CDS for each mrna- [1a.SelectCitrusSeqs](https://github.com/joycechery/Sapindaceae/blob/master/1a.SelectCitrusSeqs) & [1b.get_intron_size.pl](https://github.com/joycechery/Sapindaceae/blob/master/1b.get_intron_size.pl)

* Select the sequences - [SelectSeq.pl](https://github.com/josephhughes/Sequence-manipulation/blob/master/SelectSeq.pl)

## Transcriptome Reads Preparation
4. Downloaded paired end reads of Dimocarpus lognan, the phylogenetically closest transcriptome to the target group from  using the NCBI [http://www.ncbi.nlm.nih.gov/](http://www.ncbi.nlm.nih.gov/) SRA Toolkit v.2.4.5-2.

5.Clean reads to remove adapters, low-complexity sequences, contamination, and PCR duplicates using protocol in (Singhal, 2013).

* [2a. ProcessTranscriptome Read Names for (scrubReads]https://github.com/joycechery/Sapindaceae/blob/master/2a.%20ProcessTranscriptome%20Read%20Names%20for%20scrubReads)
* [scrubreads.pl](https://github.com/joycechery/Sapindaceae/blob/master/2a.%20ProcessTranscriptome%20Read%20Names%20for%202-scrubReads)
## Align transcriptome to Genome

6. Align cleaned transcriptome reads to selected genome mRNAs using NovoAlign v3.01 (http://novocraft.com) with -t 480 to allow highly divergent sequences to map. PCR duplicates are additionally removed by identical mapping location using MarkDuplicates in Picard. 
7. Call SNPs using SAMtools v0.1.19 (Li et al., 2009) and generate new consensus based on SNPs called (Sass et al., 2016). 
8. Align transcriptome reads to the new consensus sequences created from the first alignment using NovoAlign –t 90.
9. Call SNPs again and generate a final consensus sequence to serve as a pseudo- reference from which primers to be designed. 
[AlignFix.pl](https://github.com/joycechery/Sapindaceae/blob/master/3.AlignFix))
***
