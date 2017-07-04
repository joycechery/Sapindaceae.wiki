This document outlines the bioinformatic steps used to isolate single copy nuclear introns of a desired size by use of a genome and two sets of transcriptome reads. When appropriate, the perl scripts and associated files are included in the corresponding numbered directory. In other cases, command syntax for external software, a bash command file, or a description of a process is given.

# Genome Data Preparation

1. CDS fasta files and genome annotation files were downloaded  from [www.citrusgenomedb.org ](www.citrusgenomedb.org )
2. CDS sequences were filtered for single isoform mRNAs for ease of processing.
3. Of these single isoform mRNAs, those with introns of desired size (e.g. 500-1100bps) were selected to increase the chance that the markers would have sufficient characters but still be easily amplified by PCR

* Extract intron sizes between each CDS for each mrna - [1a.SelectCitrusSeqs]
(https://github.com/joycechery/Sapindaceae/blob/master/1a.SelectCitrusSeqs) + 
[1b.get_intron_size.pl]
(https://github.com/joycechery/Sapindaceae/blob/master/1b.get_intron_size.pl)

* Select the sequences - [SelectSeq.pl](https://github.com/josephhughes/Sequence-manipulation/blob/master/SelectSeq.pl)

