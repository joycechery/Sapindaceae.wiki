This document outlines the bioinformatic steps used to isolate single copy nuclear introns of a desired size by use of a genome and two sets of transcriptome reads. When appropriate, the perl scripts and associated files are included in the corresponding numbered directory. In other cases, command syntax for external software, a bash command file, or a description of a process is given.

# Genome Data Preparation

1. CDS fasta file and genome annotation files were downloaded  from [www.citrusgenomedb.org ](www.citrusgenomedb.org )
2. CDS sequences were filtered for single isoform mRNAs for ease of processing

* Extract intron sizes between each CDS for each mrna - [1a.SelectCitrusSeqs](https://github.com/joycechery/Sapindaceae/blob/master/1a.SelectCitrusSeqs)
* Select the sequences - [selectseq.pl]
(https://github.com/josephhughes/Sequence-  manipulation/blob/master/SelectSeq.pl))