Description of the bioinformatic pipeline used to isolate single-copy nuclear introns of a desired size by use of a genome and two sets of transcriptome reads (Chery et al., 2017), followed by the primer design and primer testing protocols. All scripts are included in the corresponding directory on https://github.com/joycechery/Sapindaceae or the link is provided in the appendix text. In addition, command syntax for external software, a bash command file, and a description of a process are given.

### 1. Genome Data Preparation:
_The following commands and scripts select mRNAs that contain introns of a desired size from the genome coding sequence (CDS) file._ 
* a. Download CDS fasta files and genome annotation files from [www.citrusgenomedb.org](www.citrusgenomedb.org) 
* b. Select mrna names from the genome annotation file: 

`grep 'mRNA' Csinensis_v1.0_gene.gff3 | awk '{print $9}' | awk 'BEGIN{FS= ";"}{print $4}' | sed 's/Parent=//'| sed 's/m.g/m/' > mrnaNames`

•	c. Extract intron sizes by use of the genome annotation file:

`perl get_intron_size.pl Csinensis_v1.0_gene.gff3 > intronsize`

`-get_intron_size.pl` (https://gist.github.com/baihezimu/4163862)

•	d. Associate mRNA names with their intron sizes:

`paste mrnaNames intronsize > mrnaIntronSize`

•	e. Select single isoform genes from the “mrnaIntronSize”:

`sort mrnaNames | uniq -c | sort | awk '$1<2' | awk '{print $2}' > singlemrnaNames`

`grep -f singlemrnaNames mrnaIntronSize > singlemRNAintrons`

•	f. Count the number of columns (i.e. each represent an intron size):

`awk '{print NF}' singlemRNAintrons | sort -nu | tail -n 1`

•	g. Search each column for introns between 500-1100bps in length: 

`awk '$4>500&&$4<1000' singlemRNAintrons >> singlemRNAintrons_small`

`awk '$5>500&&$5<1100' singlemRNAintrons >> singlemRNAintrons_small`...for as many columns as necessary

•	h. Sort through the list of mrnas with introns of 500-1100bps to generate a list of sequence names to align transcriptome reads to in the next steps: 

`sort singlemRNAintrons_small | uniq | awk '{print $1}' > singlemRNAintrons_small_uniq`

•	i. Convert the genome CDS fasta file from interleaved to sequential to be in the right format to run scripts in next steps: 

`perl -MBio::SeqIO -e 'my $seqin = Bio::SeqIO->new(-fh => \*STDIN, -format => 'fasta'); while (my $seq = $seqin->next_seq) { print ">",$seq->id,"\n",$seq->seq,"\n"; }' < Csinensis_v1.0_cds.fa > Csinensis_v1.0_cds_seqs.fa`

•	j. Alter mRNA names for ease of processing downstream: 

`awk '{FS ="|"}{print $1}' Csinensis_v1.0_cds_seqs.fa > Csinensis_v1.0_cds_orangeNames.fa`

•	k. Select sequences from the list of single isoform mRNAs with introns between 500-1100bps:

`-selectSeqs.pl` (http://raven.iab.alaska.edu/~ntakebay/teaching/programming/perl-scripts/perl-scripts.html)

`perl selectSeqs.pl -in Csinensis_v1.0_cds_orangeNames.fa -out SelectedCitrusSeqs.fa -idfile singlemRNAintrons_small_uniq`

`mv InSelectedCitrusSeqs.fa SelectedCitrusSeqs.fa`

### 2. Transcriptome Read Processing:
_The following commands and scripts clean the transcriptome reads._

•	a. Download the paired end reads of the phylogenetically closest transcriptome to the Paullinieae, _Dimocarpus longan_ from http://www.ncbi.nlm.nih.gov/ and split using the NCBI SRA Toolkit v.2.4.5-2.

•	b. Fix read names to run `2-scrubReads.pl` in the next step:

`sed '/^@SRR412534/ s/SRR412534.[0-9]* //' SRR412534_1.fastq | sed'/^@A807H/ s/length=90/\/1/g' | sed '/^+SRR412534/ s/.*/\+/' > JCSR_R1.fq`

`sed '/^@SRR412534/ s/SRR412534.[0-9]* //' SRR412534_2.fastq |sed'/^@A807H/ s/length=90/\/2/g' | sed '/^+SRR412534/ 
 s/.*/\+/' > JCSR_R2.fq`

•	c. Clean all reads to remove adapters, low-complexity sequences, contamination, and PCR duplicates using the protocol in Singhal (2013). This script removes PCR duplicates by removing all reads with identical sequences. Download NC_012947.1 Escherichia coli from GenBank as a negative filter. Required files:

`–adapters.fa` and `library.txt` (https://github.com/joycechery/Sapindaceae/tree/master/TranscriptomeProcessing)

`–scrubReads.sh` (https://github.com/joycechery/Sapindaceae/blob/master/TranscriptomeProcessing/scrubReads.sh)

`–2-scrubReads.pl` (https://github.com/MVZSEQ/SCPP/blob/master/2-scrubReads.pl)

### 3. Align transcriptome reads to genome:
_This script is used to align cleaned transcriptome reads to the selected _Citrus sinensis_ mRNAs (single isoform mRNAs with introns of 500–1100 bp) using NovoAlign version 3.01 (Novocraft Technologies, Petaling Jaya, Selangor, Malaysia; http://novocraft.com) with -t 480 to allow highly divergent sequences to map. PCR duplicates are additionally removed by identical mapping location using MarkDuplicates in Picard (Picard, Broad Institute, Cambridge, Massachusetts, USA; http://broadinstitute.github.io/picard/). Single-nucleotide polymorphisms (SNPs) are called using SAMtools version 0.1.19 (Li et al., 2009), and new consensuses are generated based on SNPs called. A second iteration aligned reads to the first alignment consensus sequences using NovoAlign -t 90. The rate of multiple mapping is 0.5% in the first alignment and 0.2% in the second alignment with these data. SNPs are called again to generate a set of final consensus sequences; these serve as a
pseudoreference from which primers are designed._

`-AlignFix.sh`
(https://github.com/joycechery/Sapindaceae/blob/master/AlignReadstoCDS/AlignFix.sh)

`-AlignFix.pl` (https://github.com/joycechery/Sapindaceae/blob/master/AlignReadstoCDS/AlignFix.pl)

### 4. Filter Pseudoreference Sequences: 
_The following commands and scripts filter the pseudoreferences to (1) retain only sequences that BLAST to self, (2) have at least 20× average gene coverage, and (3) remove sequences with hits to RepeatMasker._

•	a. Retain only sequences that exclusively BLAST to self: 

-- `BlastToRemove_Paralogs` (https://github.com/joycechery/Sapindaceae/blob/master/FilterSequences/BlastToRemove_Paralogs)

•	b. Remove sequences that have BLAST hits to ribosomal, plastid, chloroplast, mitochondrial or transposons:

-- `BlastToRemove_nonnuclear`
(https://github.com/joycechery/Sapindaceae/blob/master/FilterSequences/BlastToRemove_nonnuclear)

•	c. Removed genes with less than 20x average gene coverage

i. Create a list of pseudoreferences names:

`grep '>' LocalBlastRemoveNCBIRemove.fa | sed 's/>//' > LocalBlastRemoveNCBIRemove_Names`

ii. Create a coverage-per-position file from the .bam file produced by “Alignfix.pl”:

`module load bedtools/2.22.1`

`bedtools genomecov -ibam JCSR.new2.bam -d -split > JCSR.positioncoverage`

iii. Create a coverage-per-position file for filtered pseudoreference sequences:

`grep -f LocalBlastRemoveNCBIRemove_Names JCSR.positioncoverage > LocalBlastRemoveNCBIRemove_PositionCoverage`

iv. Create an average gene coverage file:

-`AverageGeneCoverage.pl`
(https://github.com/joycechery/Sapindaceae/blob/master/FilterSequences/AverageGeneCoverage.pl)
	
v. Select genes with more than 20x average gene coverage: 

`awk '$2> 20' CoverageFile_PerGene > CoverageFile_MoreThan20x`

`awk '{print $1}' CoverageFile_MoreThan20x > 20Xgenes`

`perl selectSeqs.pl -in LocalBlastRemoveNCBIRemove.fa –out LocalBlastRemoveNCBIRemove20XCov.fa -idfile 20Xgenes`

`mv InLocalBlastRemoveNCBIRemove20XCov.fa LocalBlastRemoveNCBIRemove20XCov.fa`

•	d. Run all sequences through RepeatMasker using default settings except search engine (rmblast available at: http://www.repeatmasker.org/cgi-bin/
WEBRepeatMasker). Compile a list of gene names with hits “RepeatMaskerGenestoRemove” and remove them:

`perl selectSeqs.pl -in LocalBlastRemoveNCBIRemove20XCov.fa -out LocalBlastRemoveNCBIRemove20XCovRM.fa -idfile RepeatMaskerGenestoRemove`

`mv NotLocalBlastRemoveNCBIRemove20XCovRM.fa LocalBlastRemoveNCBIRemove20XCovRM.fa`


### 5. Primer Design:

_To verify that primer design regions are conserved across the desired phylogenetic breadth, _Litchi chinensis_ transcriptome reads are mapped to the filtered pseudoreferences using the Map to Reference tool in Geneious version 8.0.4 (low sensitivity and two iterations) (Biomatters Ltd., Auckland, New Zealand). This second alignment is optional, and if users choose to do so, it is recommended to clean the transcriptome reads prior to mapping. Primers are designed using Primer3 version 0.4.0 (http://bioinfo.ut.ee/primer3-0.4.0/; Koressaar and Remm, 2007; Untergasser et al., 2012) at conserved CDS–CDS boundaries to target introns. The input sequences consist of at least 30 nucleotides from the first CDS followed by 100 Xs (representing the unknown intron sequence), followed by at least 30 nucleotides of the second CDS. The Xs are excluded by use of the “Excluded Region” option._

To design primers at the CDS–CDS boundaries, intron sizes from “singlemRNAintrons_small” were used and CDS sizes within each mRNA are extracted:

--`parse_gff_to_bed.pl`
(https://github.com/chodon/zingiberales/blob/master/2MusaCDSprocess/parse_gff_to_bed.pl)

### 6. Primer Testing: 

•	a. Extract DNA from silica material using CTAB (Doyle and Doyle, 1987). 

•	b. Conduct PCR temperature gradients (62-43°C) with a representative species to determine the optimal annealing temperature for each primer pair. PCR conditions: Phire hot start II DNA polymerase (Thermo Fisher Scientific, Pittsburgh, Pennsylvania); 5 minute initial denaturing step at 98°C, loci specific cycles of 5 seconds at 98°C, 5 seconds at loci-specific annealing temperature, and 20 seconds at 72°C and a final 1 minute 72 extension.

•	c. Apply optimal PCR conditions to all samples.

•	d. Only Sequence PCR products that yield a single band across all samples. Sequencing was done on a Biosystems 3730x DNA analyzer.

•	e. Assemble and edit Sanger reads in Geneious version 8.0.4 and align using MAFFT version 7.271.

•	f. Calculate pairwise identity in Geneious version 8.0.4 and calculate parsimony informative sites in PAUP* 4.0b10 (Swofford, 2002).

### 7. Phylogenetic Analysis

•	a. A concatenated alignment of all loci was used to generate phylogenetic hypotheses under maximum likelihood GTR sequence evolution model in RAxML-HPC on XSEDE 8.2.8 (https://www.phylo.org/portal2/home.action). Support was evaluated with 100 bootstrap replicates.

•	b. An ASTRAL- II analysis was run using statistically binned gene trees generated in RAxML using the GTRGAMMA model and 1000 bootstraps.

--`ASTRAL-II-Commands`
(https://github.com/joycechery/Sapindaceae/blob/master/ASTRAL-II/ASTRAL-II-Commands)

