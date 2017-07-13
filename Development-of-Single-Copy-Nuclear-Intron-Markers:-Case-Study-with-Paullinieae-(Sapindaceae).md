This document outlines the bioinformatic pipeline to isolate single copy nuclear introns of a desired size by use of a genome and two sets of transcriptome reads as described in Chery et al.(2017) followed by the primer design and primer testing protocol. When appropriate, the perl scripts are included in the corresponding directory. In other cases, command syntax for external software, a bash command file, or a description of a process is given. 

### **1. Genome Data Preparation**

* a. CDS fasta files and genome annotation files were downloaded  from [www.citrusgenomedb.org ](www.citrusgenomedb.org ) -accessed August 22, 2015.

* b. mrna names were selected from the genome annotation file 

`grep 'mRNA' Csinensis_v1.0_gene.gff3  |  awk '{print $9}' | awk 'BEGIN{FS= ";"}{print $4}' | sed 's/Parent=//'|  sed 's/m.g/m/'  > mrnaNames`

* c. Intron sizes were extracted by use of the genome annotation file 

`perl get_intron_size.pl Csinensis_v1.0_gene.gff3 > intronsize`

--`get_intron_size.pl`
* d. mrna names were associated with the intron sizes

 `paste mrnaNames intronsize > mrnaIntronSize`

* e. Select single isoform genes from the the mrnaIntronSize file

`sort mrnaNames | uniq -c | sort | awk '$1<2' | awk '{print $2}' > singlemrnaNames`

`grep -f singlemrnaNames  mrnaIntronSize > singlemRNAintrons`

* f. The number of columns (i.e. each represent an intron size) were counted

`awk '{print NF}' singlemRNAintrons | sort -nu | tail -n 1`

* g. Each column was searched for introns between 500-1100bps in length. 

`awk '$4>500&&$4<1000' singlemRNAintrons >> singlemRNAintrons_small`  

`awk '$5>500&&$5<1100' singlemRNAintrons >> singlemRNAintrons_small` 

* h. Sorted through the list of mrnas with introns of 500-1100bps to generate a list of sequence names to align transcriptome reads to in the next steps.

`sort singlemRNAintrons_small | uniq | awk '{print $1}' > singlemRNAintrons_small_uniq`

* i. The genome CDS fasta file was converted from interleaved to sequential

`perl -MBio::SeqIO -e 'my $seqin = Bio::SeqIO->new(-fh => \*STDIN, -format => 'fasta'); while (my $seq = $seqin->next_seq) { print ">",$seq->id,"\n",$seq->seq,"\n"; }' < Csinensis_v1.0_cds.fa > Csinensis_v1.0_cds_seqs.fa`

* j. The mrna names were altered for ease of downstream processing

`awk '{FS ="|"}{print $1}' Csinensis_v1.0_cds_seqs.fa > Csinensis_v1.0_cds_orangeNames.fa`

* k. Sequences from the list of single isoforms with introns between 500-1100bps were selected.

--`selectSeqs.pl` http://raven.iab.alaska.edu/~ntakebay/teaching/programming/perl-scripts/perl-scripts.html

`perl selectSeqs.pl -in Csinensis_v1.0_cds_orangeNames.fa -out SelectedCitrusSeqs.fa -idfile singlemRNAintrons_small_uniq`
`mv InSelectedCitrusSeqs.fa SelectedCitrusSeqs.fa`

### **2. Transcriptome Read Processing** 
* a. The phylogenetically closest transcriptome to the Paullinieae, Dimocarpus lognan, paired end reads were downloaded from [http://www.ncbi.nlm.nih.gov/](http://www.ncbi.nlm.nih.gov/) and split using the NCBI SRA Toolkit v.2.4.5-2.

* b. Read names were fixed to run scrubreads.pl in the next step

`sed '/^@SRR412534/ s/SRR412534.[0-9]* //' SRR412534_1.fastq | sed '/^@A807H/ s/ length=90/\/1/g' | sed '/^+SRR412534/ s/.*/\+/' > JCSR_R1.fq`

`sed '/^@SRR412534/ s/SRR412534.[0-9]* //' SRR412534_2.fastq | sed '/^@A807H/ s/ length=90/\/2/g' | sed '/^+SRR412534/ s/.*/\+/' > JCSR_R2.fq`
 
* c. All reads were cleaned to remove adapters, low-complexity sequences, contamination, and PCR duplicates using protocol in (Singhal, 2013). This script removes PCR duplicates by removing all reads with identical sequences. The E.coli genome is used here as a negative filter.

--`scrubreads.sh`

--`2-scrubReads.pl` https://github.com/MVZSEQ/SCPP/blob/master/2-scrubReads.pl

### **3. Align transcriptome Reads to Genome**

This script was used to align clean transctiptome reads to the selected Citrus sinensis mrnas (single isoform mrnas with introns of 500-1100bps) using NovoAlign v3.01 (http://novocraft.com) with -t 480 to allow highly divergent sequences to map. PCR duplicates were additionally removed by identical mapping location using MarkDuplicates in Picard. 
SNPs were called using SAMtools v0.1.19. and new consensus were generated based on SNPs called (Sass et al., 2016). A second iteration aligned reads to the consensus sequences created from the first alignment using NovoAlign –t 90. The rate of multiple mapping is 0.5% in the first alignment and 0.2% in the second alignment. 
SNPs are called again to generate a set of final consensus sequences- these serve as puesdo-reference from which primers were designed.

--`AlignFix.sh`

--`AlignFix.pl` 

### 4. Filter Consensus Sequences
* a. Retain seqs after BLAST to remove paralogs and non nuclear genes

-- `BlastToRemove_Paralogs`

-- `BlastToRemove_nonnuclear`

* b. Remove genes with less than 20x average gene coverage.

* i. A list of consensus sequence names was created:

`grep '>' LocalBlastRemoveNCBIRemove.fa | sed 's/>//' > LocalBlastRemoveNCBIRemove_Names`

* ii. A coverage per position file from the .bam file produced by Alignfix was created:

`genomecov -ibam JCSR.new2.bam -d -split > JCSR.positioncoverage`

* iii. A coverage per position file for filtered consensus sequences was created:

`grep -f LocalBlastRemoveNCBIRemove_Names JCSR.positioncoverage > LocalBlastRemoveNCBIRemove_PositionCoverage`

* iv. An average gene coverage file was created:

-`AverageGeneCoverage.pl`

* v.  Genes with more than 20x average gene coverage were selected:

`awk '$2> 20' CoverageFile_PerGene > CoverageFile_MoreThan20x`

`awk '{print $1}' CoverageFile_MoreThan20x > 20Xgenes`

`perl selectSeqs.pl -in PlastidGenesRemoved.fa -out  LocalBlastRemoveNCBIRemove20XCov.fa  -idfile 20Xgenes`

`mv In LocalBlastRemoveNCBIRemove20XCov.fa .fa  LocalBlastRemoveNCBIRemove20XCov.fa .fa`

* c. All sequences were run through RepeatMasker using default settings except Search engine: rmblast:
[http://www.repeatmasker.org/cgi-bin/WEBRepeatMasker](http://www.repeatmasker.org/cgi-bin/WEBRepeatMasker).  Compile a list of gene names with hits "RepeatMaskerGenestoRemove"

`perl selectSeqs.pl -in LocalBlastRemoveNCBIRemove20XCov.fa -out  LocalBlastRemoveNCBIRemove20XCovOldRM.fa  -idfile RepeatMaskerGenestoRemove`

`mv NotLocalBlastRemoveNCBIRemove20XCovOldRM.fa LocalBlastRemoveNCBIRemove20XCovOldRM.fa`
grep '>' LocalBlastRemoveNCBIRemove20XCovOldRM.fa | 

* d. A gff3 genome annotation file was created for the final list of 46 sequences.
grep '>' LocalBlastRemoveNCBIRemove20XCovOldRM.fa | sed 's/>/g/' >  LocalBlastRemoveNCBIRemove20XCovOldRM_Names 




### 5. Primer Design
* a.	To verify that primer design regions were conserved across the desired phylogenetic breadth, Litchi chinensis transcriptome reads were mapped to the remaining consensus sequences using the Map to Reference tool in Geneious v8.0.4 low sensitivity and 2 iterations. Primers were designed using Primer3 v.0.4.0 (http://bioinfo.ut.ee/primer3-0.4.0/) at conserved CDS-CDS boundaries to target introns. The input sequence consisted of at least 30 nucleotides from the first CDS followed by 100 ‘X'’s (representing the unknown intron sequence), followed by at least 30 nucleotides of the second CDS. The X’s were excluded by use of the 'Excluded Region' option.

To design primers at the CDS-CDS boundaries, used intron sizes in "singlemRNAintrons_small" and CDS sizes within the mrna were generated:
--`parse_gff_to_bed.pl` https://github.com/chodon/zingiberales/blob/master/2MusaCDSprocess/parse_gff_to_bed.pl

### 6. Primer Testing
* a. DNA was extracted from silica material using CTAB (Doyle and Doyle, 1987).
* b. PCR temperature gradients (62-43°C) with a representative species were conducted to determine the optimal annealing temperature for each primer pair. PCR conditions: Phire hot start II DNA polymerase (Thermo Fisher Scientific, Pittsburgh, Pennsylvania); 5 minute initial denaturing step at 98°C, loci specific cycles of 5 seconds at 98°C, 5 seconds at loci-specific annealing temperature, and 20 seconds at 72°C and a final 1 minute 72 extension.
* c. Optimal PCR conditions were applied to all samples for each primer pair.
* d. PCR products that only yield a single band across all samples was sequenced on an Applied Biosystems 3730x DNA analyzer. 
* e. Reads were assembled and edited in Geneious v8.0.4 and aligned using MAFFT v7.271.
* f. Pairwise identity was calculated in Geneious v8.0.4 and parsimony informative sites were calculated in PAUP* 4.0b10. 

### 7. Phylogenetic Analysis
* a. A concatenated alignment of all loci was used to generate phylogenetic hypotheses under maximum likelihood GTR sequence evolution model in RAxML-HPC on XSEDE 8.2.8 (https://www.phylo.org/portal2/home.action). Support was evaluated with 100 bootstrap replicates.
* b. An ASTRAL- II analysis was run using statistically binned gene trees generated in RAxML using the GTRGAMMA model and 1000 bootstraps.

 --`ASTRAL-II`
