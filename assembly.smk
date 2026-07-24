import os, sys, glob, pandas

############# --- INPUT VARIABLES --- #############
### --- Change file paths here to your data --- ###
##### --- Full filepath starting with "/"" --- ####
### --- No slashes at the end of a filepath --- ###

# from the experiment - bam file
hifi_reads="/home/tmathieu/w23/PB1317_W23_Maize_HiFiv3_LBSS12kbCO_Revio-SPRQ_cell1/r84066_20251114_193203_1_C01_CCSdata/hifi_reads/m84066_251114_234845_s3.hifi_reads.bam"

#retrieved from  https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/902/167/145/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0/
#reference="/home/tmathieu/w23/resources/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_genomic.fna"
#annotation="/home/tmathieu/w23/resources/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_genomic.gff"
# replaced the files with maizegdb versions of the genes
reference="/home/tmathieu/w23/resources/Zm-B73-REFERENCE-NAM-5.0.fa"
annotation="/home/tmathieu/w23/resources/Zm-B73-REFERENCE-NAM-5.0_Zm00001eb.1.gff3"
refAssemblyReport="/home/tmathieu/w23/resources/GCF_902167145.1_Zm-B73-REFERENCE-NAM-5.0_assembly_report.txt"

#repeat masker files - gunzipped 0 and cc in this folder
#https://www.dfam.org/releases/current/families/FamDB/
famdbDir = "/home/tmathieu/w23/resources/famdb_dir"
phasisLink = "https://github.com/blakemeyerslab/Phasis.git"

#srna input - retrieved from illumina - https://support-docs.illumina.com/SHARE/AdapterSequences/Content/TruSeq-SmallRNA.htm
srnaAdapter3prime = "TGGAATTCTCGGGTGCCAAGG"
srnaAdapter5prime = "GUUCAGAGUUCUACAGUCCGACGAUC"

chloroplastTrnaLink = "https://bioinformatics.um6p.ma/PltRNAdb/data/download/Zea_mays.Chloroplast.fa.gz"
mitoTrnaLink = "https://bioinformatics.um6p.ma/PltRNAdb/data/download/Zea_mays.Mitochondrial.fa.gz"
nuclearTrnaLink = "https://bioinformatics.um6p.ma/PltRNAdb/data/download/Zea_mays.Nuclear.fa.gz"
PltRNAdbLink = "https://bioinformatics.um6p.ma/PltRNAdb/data/download"
rrnaSsuLink = "https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz"
rrnaLsuLink = "https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz"
genomeTypeList = ["Chloroplast", "Mitochondrial", "Nuclear"]

#downloaded and filtered from miRbase.org
knownMiRNA = "/home/tmathieu/w23/resources/matureZeamaysMiRNA.fa"

SAMPLE = ["w23-hifi"]
clade = "poales_odb12" #for BUSCO -> need to look this up in advance
# using these for removing contamination
compleasmClade = "poales"
taxID = "4577"
species = "Zea mays"
species_short = "maize"
species_underscore = species.replace(" ", "_")
species_file_name = "Zea_mays_W23"
helixer_lineage = "land_plant"
genecad_model = "plant" #or animal for vertebrates

#for running spec processes
mem_mb_spec=160000
runtime_spec=2880

# for kmer analysis - looks to be the standard choice, 
# made it a variable in case changing it in the future is desired
kmer = 21

#fastq data
rnaListSingle = "/home/tmathieu/w23/resources/rnaListSingle.txt"
rnaListPaired = "/home/tmathieu/w23/resources/rnaListPaired.txt"
smallRnaList = "/home/tmathieu/w23/resources/smallRnaList.txt"

#braker packages - 
javaBin = "/quobyte/bcmeyersgrp/tell/.conda/envs/java-1-8/bin"
gushrBin = "/home/tmathieu/subGenome/gushr/GUSHR"
genemarkBin = "/home/tmathieu/subGenome/GeneMark-ETP/bin"

#phases
PHASES = ['21', '24']

###################### --- PIPELINE--- #######################
### --- Don't change unless you know what you're doing --- ###

### Using this tutorial https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9254108/

#get resource info
TOTAL_THREADS = int(config.get("total_threads", 1))
TOTAL_MEM_MB = int(config.get("mem_mb_total", 0))  # from SLURM
if TOTAL_MEM_MB == 0:
    TOTAL_MEM_MB = 200000

mainDir = os.getcwd()

# get single RNA ids from srafile
with open(rnaListSingle, 'r') as file:
    a = list(file)

SINGLERNASAMPLES = [item.rstrip() for item in a]

print(SINGLERNASAMPLES)

# get paired RNA ids from srafile
with open(rnaListPaired, 'r') as file:
    a = list(file)

PAIREDRNASAMPLES = [item.rstrip() for item in a]

print(PAIREDRNASAMPLES)

COMBINEDRNASAMPLES = SINGLERNASAMPLES + PAIREDRNASAMPLES

print(COMBINEDRNASAMPLES)

# get smallRNA ids from srafile
with open(smallRnaList, 'r') as file:
    b = list(file)

SMALLRNASAMPLES = [item.rstrip() for item in b]

#setting file names
sampleOutputDir = os.path.join(mainDir, "output_{sample}")

fastqDir= os.path.join(mainDir, "fastq")
fastq = os.path.join(fastqDir, "{sample}.fastq")
preassemblyDir = os.path.join(mainDir, "preassembly")
jellyfishCounts = os.path.join(preassemblyDir,"{sample}.jf")
jellyfishHisto = os.path.join(preassemblyDir,"{sample}.histo")
genomeScopeOutput = os.path.join(preassemblyDir,"{sample}_genomeScope_done.txt")
assemblyDir = os.path.join(mainDir, "assembly")
asm = os.path.join(assemblyDir, "{sample}.asm")
deNovogfa = os.path.join(asm + ".bp.p_ctg.gfa")
deNovoFa = os.path.join(asm + ".asm.bp.p_ctg.fa")
mapDir = os.path.join(mainDir, "map")
contigBam = os.path.join(mapDir, "{sample}.hifi_vs_contigs.bam")
contigBai = os.path.join(mapDir, "{sample}.hifi_vs_contigs.bam.bai")
mosPrefix = os.path.join(mapDir, "{sample}")
mosGz = os.path.join(mapDir, "{sample}.regions.bed.gz")
mosDist = os.path.join(mapDir, "{sample}.mosdepth.global.dist.txt")
contigCoverageTxt = os.path.join(mapDir, "{sample}.contig_coverage.txt")
splitReadsBam = os.path.join(mapDir, "{sample}.splitreads.bam")
kmerDir = os.path.join(mainDir, "merqury-{sample}")
merquryReport = os.path.join(kmerDir, "{sample}.merqury.qv")  # one of several outputs
graphDir = os.path.join(mainDir, "graph")
nucmerDir = os.path.join(mainDir, "nucmer")
compName = "b73vw23"
deltaFile = os.path.join(nucmerDir, compName + ".{sample}.delta")
deltaFilteredFile = os.path.join(nucmerDir, compName + ".{sample}.1delta")
deltaFilteredLog = os.path.join(nucmerDir, compName + ".{sample}.log")
dotPlot = os.path.join(nucmerDir, compName + ".{sample}.png")

minimapDir = os.path.join(mainDir, "minimap_{sample}")
minimapSam = os.path.join(minimapDir, "{sample}_aligned.sam")
syriOut = os.path.join(minimapDir, "syri.out")
syriVCF = os.path.join(minimapDir, "syri.vcf")
plotSrGenomes = os.path.join(minimapDir, "genomes.txt")
plotSrPDF = os.path.join(minimapDir, "ref_{sample}_alignment.pdf")
plotSrITXPDF = os.path.join(minimapDir, "ref_{sample}_alignment_itx.pdf")

gfaStats = os.path.join(graphDir, "{sample}.gfa_stats.txt")
deNovoAssemblyStatsTxt = os.path.join(assemblyDir, '{sample}.stats.txt')
length = os.path.join(assemblyDir, '{sample}.length.csv')
rscript = os.path.join(mainDir, 'scripts', 'coveragePlot.R')
plot = os.path.join(assemblyDir, '{sample}.coverage.pdf')
buscoGenomeDir = os.path.join(mainDir, "busco-{sample}-genome")
outputSummaryGenome = os.path.join(buscoGenomeDir, 'short_summary.specific.' + clade + '.busco-{sample}-genome.txt'),
fullTableGenome = os.path.join(buscoGenomeDir,'run_' + clade, 'full_table.tsv')
buscoGenomeCSV = os.path.join(buscoGenomeDir, 'busco_genome.csv')
buscoGenomePDF = os.path.join(mainDir, 'busco_genome.pdf')
buscoProtDir = os.path.join(mainDir, "busco-{sample}-prot")
outputSummaryProt = os.path.join(buscoProtDir, 'short_summary.specific.' + clade + '.busco-{sample}-prot.txt'),
fullTableProt = os.path.join(buscoProtDir,'run_' + clade, 'full_table.tsv')

#might delete later
compleasmDeNovoDir = os.path.join(sampleOutputDir, "compleasm1-de-novo")


buscoBothCSV = os.path.join(buscoProtDir, 'busco_both.csv')
buscoRscript = os.path.join(mainDir, 'scripts', 'busco.R')
buscoBothPDF = os.path.join(mainDir, 'busco_both.pdf')

resourcesDir = os.path.join(mainDir, 'resources')
chrNameList = os.path.join(resourcesDir , 'chromosome.name.list.txt'),
accessionList = os.path.join(resourcesDir , 'chr.accesssion.list.txt')
refCleaned = os.path.join(resourcesDir, 'B73v5_clean_ref_genome.fa')
refChr = os.path.join(resourcesDir, 'B73v5_chr_ref_genome.fa')
refChrOnly = os.path.join(resourcesDir, 'B73v5_chr_ref_genome_only.fa')
ragtagDir = os.path.join(mainDir, 'ragtag-{sample}')
ragtagFasta = os.path.join(ragtagDir, 'ragtag.correct.fasta')
ragtagScaffold = os.path.join(ragtagDir, 'ragtag.scaffold.fasta')
ragtagRenamedFasta = os.path.join(ragtagDir, '{sample}_rename.scaffold.fasta')
fastaChr = os.path.join(ragtagDir, '{sample}_chr.fasta')

contaminationDir = os.path.join(mainDir, "contamination-{sample}")
fcsgxReport = os.path.join(contaminationDir,"{sample}.taxonomy.rpt")
fcsgxSummary = os.path.join(contaminationDir,"{sample}.fcs_gx_report.txt")
gxdb = os.path.join(contaminationDir,"fcs_gx_db")
gxdbManifest = os.path.join(gxdb, "all.manifest")
tmpDir = os.path.join(contaminationDir,"tmp")
cleanAssembledFasta = os.path.join(contaminationDir, "cleaned_{sample}.fasta")
contaminationFasta = os.path.join(contaminationDir, "remove_contamination.fasta")
repeatMaskerDir = os.path.join(mainDir, "repeatmasker-{sample}")
rMLib = os.path.join(repeatMaskerDir, species_file_name + "-families.fa")
repeatMaskerFasta = os.path.join(repeatMaskerDir, "cleaned_{sample}.fasta.masked")
assembledFasta = os.path.join(repeatMaskerDir, "{sample}_softmasked.fasta")


transcriptomeDir = os.path.join(mainDir, "transcriptome")
liftonDir = os.path.join(transcriptomeDir, "lifton_{sample}")
liftoffGff = os.path.join(transcriptomeDir, "{sample}_liftoff.gff3")
unmapped = os.path.join(transcriptomeDir, "{sample}_unmapped.txt")
liftOffStats = os.path.join(transcriptomeDir, "{sample}_stats_liftoff.txt")
liftonGff = os.path.join(liftonDir, "{sample}_lifton.gff3")
unmappedLifton = os.path.join(liftonDir, "lifton_output", "stats", "unmapped_features.txt")
miniprotLifton = os.path.join(liftonDir, "lifton_output", "miniprot", "miniprot.gff3")
recoveryScript = os.path.join(mainDir, "scripts", "doublecheckLiftOnUnmapped.py3")
prerecoverLiftonGff = os.path.join(liftonDir, "{sample}_lifton_prerecovered.gff3")
recoverLiftonGff = os.path.join(liftonDir, "{sample}_lifton_recovered.gff3")
liftOverStats = os.path.join(transcriptomeDir, "{sample}_stats_liftover.txt")

rnaDir = os.path.join(mainDir, "rna_{sample}")
rnaSEFastqDir = os.path.join(rnaDir, "fastqsingle")
rnaPEFastqDir = os.path.join(rnaDir, "fastqpaired")
rnaTrimSEDir = os.path.join(rnaDir, "trimmed_single")
rnaTrimPEDir = os.path.join(rnaDir, "trimmed_paired")
rnaMapDir = os.path.join(rnaDir, "map")
rnaIndexDir = os.path.join(rnaDir, "star_index")
starIndexDone = os.path.join(rnaDir, "star_index.done")
rnaSingleFQ = os.path.join(rnaSEFastqDir, "{rna}.fastq")
rnaSingleTrimFQ = os.path.join(rnaTrimSEDir, "{rna}.trim.fastq")
rnaR1FQ = os.path.join(rnaPEFastqDir, "{rnapaired}_1.fastq")
rnaR2FQ = os.path.join(rnaPEFastqDir, "{rnapaired}_2.fastq")
rnaR1TrimFQ = os.path.join(rnaTrimPEDir, "{rnapaired}_1.trim.fastq")
rnaR2TrimFQ = os.path.join(rnaTrimPEDir, "{rnapaired}_2.trim.fastq")

rnaSingleFQStats = os.path.join(rnaDir, "stats", "se_{rna}_stats.txt")
rnaPaired1FQStats = os.path.join(rnaDir, "stats", "pe_{rnapaired}_1_stats.txt")
rnaPaired2FQStats = os.path.join(rnaDir, "stats", "pe_{rnapaired}_2_stats.txt")
maxReadLengthFile = os.path.join(rnaDir, "stats", "max_length.txt")
rnaMapDirSingle = os.path.join(rnaDir, "map-se")
mapPrefixSingle = os.path.join(rnaMapDirSingle, "{rna}.")
bamSingle = os.path.join(rnaMapDirSingle, "{rna}.sorted.bam")
baiSingle = os.path.join(rnaMapDirSingle, "{rna}.sorted.bam.bai")
rnaMapDirPaired = os.path.join(rnaDir, "map-pe")
mapPrefixPaired = os.path.join(rnaMapDirPaired, "{rnapaired}.")
bamPaired = os.path.join(rnaMapDirPaired, "{rnapaired}.sorted.bam")
baiPaired = os.path.join(rnaMapDirPaired, "{rnapaired}.sorted.bam.bai")
combinedBAM = os.path.join(rnaMapDir, "{allrna}.sorted.bam")
stringtieDir = os.path.join(rnaMapDir, "stringtie")
gtf = os.path.join(stringtieDir, '{allrna}', '{allrna}_ST.gtf')
listGTF = os.path.join(stringtieDir, 'gtflist.txt')
summaryDir = os.path.join(rnaMapDir, "stringtieSummary-{sample}")
mergedGTF = os.path.join(summaryDir, 'merged_ST_1.gtf')
stringtieIndDir = os.path.join(rnaMapDir, "stringtieInd")
mergedGTFsE = os.path.join(stringtieIndDir, '{allrna}', '{allrna}_ST_MERGE.gtf')
gtfMergeIndDir = os.path.join(mainDir, "gtfMergeInd")
gtfMergeDir = os.path.join(mainDir, "gtfMerge")
gtfMerge = os.path.join(gtfMergeDir, 'all', 'all_ST_MERGE.gtf')
prepDEScript = os.path.join(mainDir, 'scripts', 'prepDE.py3')
countDir = os.path.join(mainDir,"counts")
geneCount = os.path.join(gtfMergeDir, 'merged_gene_count.csv'),
transcriptCount = os.path.join(gtfMergeDir, 'merged_transcript_count.csv')
geneCountInd = os.path.join(gtfMergeIndDir, 'mergedInd_gene_count.csv'),
transcriptCountInd = os.path.join(gtfMergeIndDir, 'mergedInd_transcript_count.csv')

braker = os.path.join(mainDir, 'braker_{sample}','braker.gtf')
aa = os.path.join(mainDir, 'braker_{sample}','braker.aa')

annotationMergeDir = os.path.join(mainDir, "annotation_merge")
brakerGff3 = os.path.join(annotationMergeDir, "{sample}.braker.gff3")
brakerOnlyGtf = os.path.join(annotationMergeDir, "{sample}.braker.annotated.gtf")
brakerUniqueIds = os.path.join(annotationMergeDir, "{sample}.braker.unique.ids.txt")
brakerUniqueGtf = os.path.join(annotationMergeDir, "{sample}.braker.unique.gtf")
finalW23Gff3 = os.path.join(annotationMergeDir, "{sample}.W23.consolidated.gff3")
w23B73ConversionCSV = os.path.join(annotationMergeDir, "{sample}.W23_B73v5_gene_conversions.csv")

# srna
srnaSeqDir = os.path.join(mainDir, "{sample}_sRNA")
srnaFastqDir = os.path.join(srnaSeqDir, "fastq")
srnaFastq = os.path.join(srnaFastqDir, "{srna}.fastq")
srnaTrimFastqDir = os.path.join(srnaSeqDir, "trimmed_fastq")
srnaTrimFastq = os.path.join(srnaTrimFastqDir, "{srna}.trim.fastq")
srnaCleanFastqDir = os.path.join(srnaSeqDir, "clean_fastq")
srnaCleanFastq = os.path.join(srnaCleanFastqDir, "{srna}.clean.fastq")

srnaRawFastqcDir = os.path.join(srnaSeqDir, "rawFastqc")
srnaRawFastqcReport = os.path.join(srnaRawFastqcDir, "{srna}_fastqc.html")
srnaTrimFastqcDir = os.path.join(srnaSeqDir, "trimFastqc")
srnaTrimFastqcReport = os.path.join(srnaTrimFastqcDir, "{srna}.trim_fastqc.html")
srnaNoContamFastqcDir = os.path.join(srnaSeqDir, "noContamFastqc")
srnaNoContamFastqcReport = os.path.join(srnaNoContamFastqcDir, "{srna}.clean_fastqc.html")

trnaLink = os.path.join(PltRNAdbLink, species_underscore + ".{genomeType}.fa.gz")
srnaResourcesDir = os.path.join(mainDir, "srnaResources")
trnaFaGz = os.path.join(srnaResourcesDir, species_underscore + ".{genomeType}.fa.gz")
rrnaSsuFaGz = os.path.join(srnaResourcesDir, "SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz")
rrnaLsuFaGz = os.path.join(srnaResourcesDir, "SILVA_138.2_LSURef_NR99_tax_silva.fasta.gz")
rnaFaGz = os.path.join(srnaResourcesDir, "combo_rrna_trna.fa.gz")

rnaBowtieBt2prefix = os.path.join(srnaResourcesDir, "rna")

srnaBowtieBt2prefix = os.path.join(srnaSeqDir, "srna")
suffix=[".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"]
srnaAlignDir = os.path.join(srnaSeqDir, "align")
srnaAlignSam = os.path.join(srnaAlignDir, "{srna}.align.sam")
srnaAlignBam = os.path.join(srnaAlignDir, "{srna}.sorted.bam")
srnaAlignFastq = os.path.join(srnaAlignDir, "{srna}.fastq")
srnaAlignTag = os.path.join(srnaAlignDir, "{srna}.tag")
shortstackDNMiRnaDir = os.path.join(srnaSeqDir, "shortstack_dir")
shortStackDNMiRnaBam = os.path.join(shortstackDNMiRnaDir, "merged.bam")
shortstackKnownMiRnaDir = os.path.join(srnaSeqDir, "shortstack_dir_known")
shortStackKnownMiRnaBam = os.path.join(shortstackKnownMiRnaDir, "merged.bam")
phasisDir = os.path.join(mainDir, "Phasis")
phasisInstallDone = os.path.join(phasisDir, "phasisInstalled.txt")
phasisFastqToTag = os.path.join(phasisDir, "support_scripts", "fastqToTag.py")
phasisOutputDir = os.path.join(srnaSeqDir, "{phase}_phasis_output")
phasisGff = os.path.join(phasisOutputDir, "{phase}_PHAS.gff")

rule all:
  input:
    expand(deNovoAssemblyStatsTxt, sample = SAMPLE),
    expand(length, sample=SAMPLE),
    expand(plot, sample=SAMPLE),
    buscoBothPDF,
    expand(contigBam, sample=SAMPLE),
    expand(contigCoverageTxt, sample=SAMPLE),
    expand(mosGz, sample=SAMPLE),
    expand(splitReadsBam, sample=SAMPLE),
    expand(merquryReport, sample=SAMPLE),
    expand(gfaStats, sample=SAMPLE),
    #expand(dotPlot, sample=SAMPLE),
    expand(genomeScopeOutput, sample=SAMPLE),
    expand(plotSrPDF, sample=SAMPLE),
    expand(plotSrITXPDF, sample=SAMPLE),
    expand(liftOffStats, sample=SAMPLE),
    expand(liftOverStats, sample=SAMPLE),
    geneCount,
    transcriptCount,
    geneCountInd,
    transcriptCountInd,
    expand(brakerUniqueGtf, sample=SAMPLE),
    expand(srnaRawFastqcReport, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(srnaTrimFastqcReport, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(srnaNoContamFastqcReport, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(shortStackKnownMiRnaBam, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(shortStackDNMiRnaBam, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(phasisGff, sample = SAMPLE, phase = PHASES),

# ***************************************************
# ***************************************************
# **                                               **
# **                  Assembly                     **
# **                                               **
# ***************************************************
# ***************************************************
rule bam_to_fastq:
  conda: "env/bam_to_fastq.yaml"
  threads: 4
  input:
    bam = hifi_reads
  output:
    fastq = protected(fastq)
  shell: '''
    samtools fastq -@ {threads} {input.bam} > {output.fastq}
  '''

# kmer counting pre-assembly to get a histogram for genomescope
rule jellyfishCount:
  resources:
    mem_mb=300000
  conda: "env/jellyfish.yaml"
  threads: min(16, TOTAL_THREADS)
  input:
    fastq = fastq
  params:
    preassemblyDir = preassemblyDir,
    kmer = kmer
  output:
    jellyfishCounts = jellyfishCounts
  shell: '''
    jellyfish count -C -m {params.kmer} -s {resources.mem_mb} -t {threads} {input.fastq} -o {output.jellyfishCounts}
  '''

# kmer counting pre-assembly to get a histogram for genomescope
rule jellyfishHistogram:
  conda: "env/jellyfish.yaml"
  threads: min(8, TOTAL_THREADS)
  input:
    counts = jellyfishCounts
  params:
    preassemblyDir = preassemblyDir
  output:
    histo = jellyfishHisto
  shell: '''
    jellyfish histo -t {threads} {input.counts} > {output.histo}
  '''

rule genomeScope:
  conda: "env/genomescope2.yaml"
  input:
    histo = jellyfishHisto
  params:
    preassemblyDir = preassemblyDir,
    kmer = kmer
  output:
    genomeScopeOutput = genomeScopeOutput
  shell: '''
    genomescope2 -i {input.histo} -o {params.preassemblyDir} -k {params.kmer}

    echo "GenomeScope Analysis Done!" > {output.genomeScopeOutput}
  '''

#this is de novo assembly, without a reference, we use the unzipped fastq files here, but this does not use the quality scores
rule initial_assembly:
  resources:
    mem_mb=300000
  conda: "env/initial_assembly.yaml"
  threads: TOTAL_THREADS
  input:
    fastq = fastq
  params:
    assemblyDir = assemblyDir,
    asm = asm
  output:
    deNovogfa = protected(deNovogfa)
  shell: '''
    mkdir -p {params.assemblyDir}

    #de novo assembly
    hifiasm -o {params.asm} -l 0 -t {threads} {input.fastq}
  '''

rule de_novo_gfa_to_fa:
  input:
    deNovogfa = deNovogfa
  output:
    deNovoFa = protected(deNovoFa)
  shell: '''
    #convert the output gfa file to a traditional fasta file
    awk '/^S/{{print ">"$2;print $3}}' {input.deNovogfa} > {output.deNovoFa}
  '''

# align reads to contigs
rule map_hifi_to_contigs:
  resources:
    mem_mb=300000
  conda: "env/map_hifi.yaml"  
  threads: min(16, TOTAL_THREADS)
  input:
    reads = fastq,
    contigs = deNovoFa
  params:
    mapDir = mapDir
  output:
    bam = protected(contigBam),
    bai = contigBai
  shell: '''
      mkdir -p {params.mapDir}

      pbmm2 align --preset CCS -j {threads} \
        {input.contigs} {input.reads} \
      | samtools sort -@ {threads} -o {output.bam}

      samtools index {output.bam}
  '''

rule contig_coverage_summary:
  conda: "env/map_hifi.yaml" 
  input:
    bam = contigBam,
    bai = contigBai
  output:
    txt = contigCoverageTxt
  shell: '''
    # coverage summary
    samtools coverage {input.bam} > {output.txt}
  '''

rule mosdepth_windows:
  conda: "env/map_hifi.yaml" 
  threads: min(8, TOTAL_THREADS)
  input:
    bam = contigBam,
    bai = contigBai
  params:
    prefix = mosPrefix,
    window = 10000
  output:
    mosGz = mosGz,
    mosDist = mosDist
  shell: '''
    mosdepth -t {threads} -b {params.window} {params.prefix} {input.bam}
  '''

# 
rule extract_splitreads:
  conda: "env/map_hifi.yaml" 
  threads: min(8, TOTAL_THREADS)
  input:
    bam = contigBam,
    bai = contigBai
  output:
    splitBam = splitReadsBam
  shell: '''
    # pull out the split reads
    samtools view -@ {threads} -bh -f 0x800 {input.bam} \
      | samtools sort -@ {threads} -o {output.splitBam}

    samtools index {output.splitBam}
  '''

rule merqury_qc:
  resources:
    mem_mb=300000
  conda: "env/merqury.yaml"
  threads: min(16, TOTAL_THREADS)
  input:
    reads = fastq,
    contigs = deNovoFa
  params:
    kmerDir = kmerDir
  output:
    qv = merquryReport
  shell: '''
    mkdir -p {params.kmerDir}
    cd {params.kmerDir}

    # build kmer database
    meryl count k=21 threads={threads} output read.k21.meryl {input.reads}

    # run merqury
    merqury.sh read.k21.meryl {input.contigs} {wildcards.sample}

    # checking file is not 0B and copy it for snakemake
    test -s {wildcards.sample}.qv && cp {wildcards.sample}.qv {output.qv}
  '''

rule gfa_basic_stats:
  conda: "env/gfa.yaml"  
  input:
    gfa = deNovogfa
  params:
    graphDir = graphDir
  output:
    stats = gfaStats
  shell: '''
    mkdir -p {params.graphDir}
    gfatools stat {input.gfa} > {output.stats}
  '''

#getting qualty stats and saving to a text file
rule de_novo_faassembly_stats:
  conda: 'env/assemblyStats.yaml'
  input:
    deNovoFa = deNovoFa
  output:
    deNovoAssemblyStatsTxt = deNovoAssemblyStatsTxt
  shell: '''
    assembly-stats {input.deNovoFa} > {output.deNovoAssemblyStatsTxt}
  '''

rule createCoverageTable:
  conda: "env/createCoverageTable.yaml"
  input:
    deNovoFa = deNovoFa
  output:
    length = length
  shell: '''
    #create csv file with headers
    echo "line,length,type,coverage" > {output.length}
    
    #subcommand
    LEN1=`bioawk -c fastx '{{sum+=length($seq)}}END{{print sum}}' {input.deNovoFa}`
    
    #adding length lines to csv we created
    cat {input.deNovoFa} | bioawk -c fastx -v line="HIFI" '{{print line","length($seq)","length ($seq)}}' | sort -k3rV -t "," | awk -F "," -v len="$LEN1" -v type="contig" 'OFS=","{{print $1,$2,type,(sum+0)/len; sum+=$3 }}' >> {output.length}
  '''

rule createCoveragePlot:
  conda: "env/createCoveragePlot.yaml"
  input:
    length = length
  params:
    rscript = rscript
  output:
    plot = plot
  shell: '''
    Rscript {params.rscript} \
      {input.length} \
      {output.plot}
  '''

rule BUSCOanalysisGenome:
  resources:
    mem_mb=200000,
    runtime=2880,
    cpus_per_task=24
  threads: 24
  conda: "env/BUSCOanalysis.yaml"
  input:
    deNovoFa = deNovoFa
  params:
    clade = clade
  output:
    full_table = protected(fullTableGenome),
    outputSummary = protected(outputSummaryGenome)
  shell: '''
    export _JAVA_OPTIONS="-Xmx48g"

    busco -c {threads} --metaeuk \
      --metaeuk_parameters="--disk-space-limit=1000M,--remove-tmp-files=1" \
      --metaeuk_rerun_parameters="--disk-space-limit=1000M,--remove-tmp-files=1" \
      -i {input.deNovoFa} \
      -o busco-{wildcards.sample}-genome \
      -m genome \
      -f \
      -l {params.clade}
  '''

rule parseBUSCOGenome:
  input:
    full_table = fullTableGenome,
    outputSummary = outputSummaryGenome
  params:
    buscoDir = buscoGenomeDir
  output:
    buscoCSV = buscoGenomeCSV
  shell: '''
    echo "Strain,Complete_single_copy,Complete_duplicated,Fragmented,Missing" > {output.buscoCSV}

    cat {input.outputSummary} | grep "(S)" | awk -v strain="{wildcards.sample}-genome" '{{print strain","$1}}' > {params.buscoDir}/complete_single.txt

    cat {input.outputSummary} | grep "(D)" | awk '{{print $1}}' > {params.buscoDir}/complete_duplicated.txt

    cat {input.outputSummary} | grep "(F)" | awk '{{print $1}}' > {params.buscoDir}/fragmented.txt

    cat {input.outputSummary} | grep "(M)" | awk '{{print $1}}' > {params.buscoDir}/missing.txt

    paste -d "," {params.buscoDir}/complete_single.txt {params.buscoDir}/complete_duplicated.txt {params.buscoDir}/fragmented.txt {params.buscoDir}/missing.txt >> {output.buscoCSV}

    rm {params.buscoDir}/complete_single.txt {params.buscoDir}/complete_duplicated.txt {params.buscoDir}/fragmented.txt {params.buscoDir}/missing.txt
  '''

# gets txt file with GCF ids to chr numbers
rule chrNames:
  input:
    refAssemblyReport = refAssemblyReport
  output:
    chrNameList = chrNameList,
    accessionList = accessionList
  shell: '''
    grep "^chr" {input.refAssemblyReport} | awk '{{ print $1 }}' > {output.chrNameList}
    grep "^chr" {input.refAssemblyReport} | awk '{{ print $7, $1 }}'  | sed 's/\\s/\\t/g' > {output.accessionList}
  '''

rule renameChrs:
  conda: 'env/seqkit.yaml'
  input:
    accessionList = accessionList,
    ref = reference
  output:
    refChr = refChr
  shell: '''
    seqkit replace \
      -p "^(\\S+)" \
      -r "{{kv}}" \
      --keep-untouch \
      -k {input.accessionList} \
      {input.ref} > {refChr}
  '''

# separates misassemblies 
rule correct:
  resources:
    mem_mb=50000
  conda: "env/ragtag.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    deNovoFa = deNovoFa,
    ref = refChr
  params:
    ragtagDir = ragtagDir
  output:
    ragtagFasta = ragtagFasta
  shell: '''
    mkdir -p {params.ragtagDir}

    # this ensures that all the code for this step is run again
    rm -f {params.ragtagDir}/ragtag.correct.* 

    ragtag.py correct \
      -t {threads} \
      -u \
      -o {params.ragtagDir} \
      {input.ref} \
      {input.deNovoFa}
  '''

# This uses the reference genome to make scaffolds out of the contigs - assembling contigs into bigger contigs (the scaffolds)
rule scaffold:
  resources:
    mem_mb=50000
  conda: "env/ragtag.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    ragtagFasta = ragtagFasta,
    ref = refChr
  params:
    ragtagDir = ragtagDir
  output:
    ragtagScaffold = ragtagScaffold
  shell: '''
    # this ensures that all the code for this step is run again
    rm -f {params.ragtagDir}/ragtag.scaffold.*

    ragtag.py scaffold \
      -t {threads} \
      -u \
      -o {params.ragtagDir} \
      {input.ref} \
      {input.ragtagFasta}
  '''

rule removeRagTag:
  input:
    ragtagScaffold = ragtagScaffold
  output:
    ragtagRenamedFasta = ragtagRenamedFasta
  shell: '''
    sed 's/_RagTag//g' {input.ragtagScaffold} > {output.ragtagRenamedFasta}
  '''

# takes a long time to download the files
rule downloadContaminationDB:
  resources:
    mem_mb=500000
  conda: "env/fcs-gx.yaml"
  threads: min(16, TOTAL_THREADS)
  params:
    contaminationDir = contaminationDir,
    gxdb = gxdb,
    tmpdir = tmpDir
  output:
    gxdbManifest = gxdbManifest
  shell: '''
    mkdir -p {params.gxdb} {params.tmpdir} {params.contaminationDir}

    export TMPDIR="{params.tmpdir}"
    export TMP="{params.tmpdir}"
    export TEMP="{params.tmpdir}"

    sync_files.py get \
      --mft=https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/latest/all.manifest \
      --dir={params.gxdb}
  '''

# this step is extremely memory intensive. it has to load the files 
# required about 20GB RAM
rule removeContamination:
  resources:
    mem_mb=300000
  conda: "env/fcs-gx.yaml"
  threads: min(16, TOTAL_THREADS)
  input:
    scaffold = ragtagRenamedFasta,
    gxdbManifest = gxdbManifest
  params:
    contaminationDir = contaminationDir,
    taxID = taxID,
    species= species,
    gxdb = gxdb,
    tmpdir = tmpDir
  output:
    fcsgxReport = protected(fcsgxReport),
    fcsgxSummary = protected(fcsgxSummary)
  shell: '''
    export TMPDIR="{params.tmpdir}"
    export TMP="{params.tmpdir}"
    export TEMP="{params.tmpdir}"

    run_gx.py \
      --fasta {input.scaffold} \
      --gx-db {params.gxdb}/all \
      --out-dir {params.contaminationDir} \
      --tax-id {params.taxID} \
      --species "{params.species}" \
      --out-basename "{wildcards.sample}"

    echo "Contamination report done!" >> {output.fcsgxReport}
  '''

rule removeContaminationFromFasta:
  conda: "env/fcs-gx.yaml"
  input:
    fasta = ragtagRenamedFasta,
    fcsgxSummary = fcsgxSummary
  output:
    clean = cleanAssembledFasta,
    contam = contaminationFasta
  shell: '''
    gx clean-genome \
      --input {input.fasta} \
      --action-report {input.fcsgxSummary} \
      --output {output.clean} \
      --contam-fasta-out {output.contam}
  '''

rule repeatModeler:
  conda: "env/repeatModeler.yaml"
  resources:
    mem_mb=200000,
    runtime=5760,
    cpus_per_task=28
  threads: 20
  input:
    genomein = cleanAssembledFasta
  params:
    species = species_file_name,
    repeatMaskerDir = repeatMaskerDir
  output:
    lib = protected(rMLib)
  shell: '''
    BuildDatabase -name {params.repeatMaskerDir}/{params.species} {input.genomein}

    RepeatModeler -database {params.repeatMaskerDir}/{params.species} \
      -threads {threads} -LTRStruct 

    rm_dir=$(ls -dt RM_* | head -n 1)
    cp $rm_dir/consensi.fa {params.repeatMaskerDir}/{params.species}-families.fa
    cp $rm_dir/families.stk {params.repeatMaskerDir}/{params.species}-families.stk
    cp $rm_dir/rmod.log {params.repeatMaskerDir}/{params.species}-rmod.log
  '''

rule repeatMasker:
  resources:
    mem_mb=200000,
    runtime=5760,
    cpus_per_task=28
  conda: "env/repeatMasker.yaml"
  threads: 28
  input:
    genomein = cleanAssembledFasta,
    lib = rMLib
  params:
    species = species_short,
    outputDir = repeatMaskerDir
  output:
    genomeout = repeatMaskerFasta
  shell: '''
    RepeatMasker -lib {input.lib} \
      -pa {threads} \
      -dir {params.outputDir} \
      {input.genomein}
  '''

rule copySoftMask:
  input:
    repeatMaskerFasta
  output:
    assembledFasta
  shell: '''
    cp {input} {output}
  '''

rule chrOnlySample:
  conda: "env/seqkit.yaml"
  input:
    ref = refChr,
    genome = assembledFasta
  output:
    genomechr = fastaChr
  shell: '''
    comm -12 \
      <(seqkit seq -n {input.ref} | sort) \
      <(seqkit seq -n {input.genome} | sort) \
      > shared_names.txt

    grep "^chr" shared_names.txt > shared_names_chr.txt

    seqkit grep -f shared_names_chr.txt {input.genome} > {output.genomechr}
  '''

rule chrOnlyRef:
  conda: "env/seqkit.yaml"
  input:
    ref = refChr
  output:
    refChrOnly = refChrOnly
  shell: '''
    seqkit seq -n {input.ref} | sort > ref_names.txt

    grep "^chr" ref_names.txt > ref_names_chr.txt

    seqkit grep -f ref_names_chr.txt {input.ref} > {output.refChrOnly}
  '''

rule minimapForTranslocationAnalysis:
  resources:
    mem_mb=300000,
    runtime=runtime_spec,
    cpus_per_task=12
  conda: "env/minimap.yaml"
  threads: 12
  input:
    ref = refChrOnly,
    target = fastaChr
  params:
    minimapDir = minimapDir
  output:
    sam = minimapSam
  shell: '''
    mkdir -p {params.minimapDir}

    minimap2 -ax asm5 -t {threads} --eqx {input.ref} {input.target} > {output.sam}
  '''

#syriVCF = syriVCF
rule syri:
  resources:
    mem_mb=160000,
  conda: "env/syri.yaml"
  threads: min(16, TOTAL_THREADS)
  input:
    sam = minimapSam,
    ref = refChrOnly,
    genome = fastaChr
  params:
    outDir = minimapDir
  output:
    syriOut = syriOut
  shell: '''
    syri -c {input.sam} -r {input.ref} -q {input.genome} -k -F S --dir {params.outDir}
  '''

rule PlotSRPrepDocument:
  input:
    ref = refChr,
    genome = fastaChr
  output:
    plotSrGenomes = plotSrGenomes
  shell: '''
echo #file name  tags > {output.plotSrGenomes}
echo {input.ref}\\\tref\\\tlw:1.5 >> {output.plotSrGenomes}
echo {input.genome}\\\t{wildcards.sample}\\\tlw:1.5 >> {output.plotSrGenomes}
  '''

rule plotSR:
  conda: "env/syri.yaml"
  input:
    syriOut = syriOut,
    plotSrGenomes = plotSrGenomes,
    ref = refChr
  params:
    outDir = minimapDir
  output:
    plotSrPDF = plotSrPDF,
    plotSrITXPDF = plotSrITXPDF
  shell: '''
    plotsr --sr {input.syriOut} --genomes {input.plotSrGenomes} -o {output.plotSrPDF}
    plotsr --itx --sr {input.syriOut} --noinv --notr --nodup --genomes {input.plotSrGenomes} -o {output.plotSrITXPDF}

    chrnum=($(grep "^>chr" {input.ref} | sort | uniq | sed 's/>//g'))

    for chr in "${{chrnum[@]}}"; do
       plotsr --chr ${{chr}} --sr {input.syriOut} --genomes {input.plotSrGenomes} -o {params.outDir}/{wildcards.sample}_synteny_${{chr}}.pdf
    done
  '''

# ***************************************************
# ***************************************************
# **                                               **
# **                 Annotation                    **
# **                                               **
# ***************************************************
# ***************************************************
rule liftOff:
  resources:
    mem_mb=50000,
    runtime=4320
  conda: "env/liftoff.yaml"
  input:
    gff = annotation,
    ref = reference,
    target = assembledFasta
  output:
    gff = liftoffGff,
    unmapped = unmapped
  shell: '''
    liftoff -g {input.gff} -o {output.gff} -u {output.unmapped} {input.target} {input.ref} 
  '''

rule liftOffStats:
  conda: "env/gffutil.yaml"
  input:
    gff = liftoffGff,
    unmapped = unmapped
  output:
    liftOffStats = liftOffStats
  shell: '''
    genes=$(awk '$0 !~ /^#/ && $3 == "gene"' {input.gff} | wc -l)
    unmapped=$(wc -l {input.unmapped})

    echo "Counts for {input.gff}" > {output.liftOffStats}
    echo "- genes: ${{genes}}" >> {output.liftOffStats}
    echo "- unmapped : ${{unmapped}}" >> {output.liftOffStats}
  '''

rule liftOn:
  resources:
    mem_mb=50000,
    runtime=4320
  conda: "env/lifton.yaml"
  input:
    gff = annotation,
    ref = reference,
    target = assembledFasta,
    liftoffGff = liftoffGff
  output:
    unmapped = unmappedLifton,
    gff = liftonGff
  shell: '''
    lifton -g {input.gff} -o {output.gff} \
      -L {input.liftoffGff} \
      {input.target} {input.ref} 
  '''

rule recoverGenesForLifton:
  conda: "env/recovery.yaml"
  input:
    gff = liftonGff,
    unmapped = unmappedLifton,
    annotation = annotation
  params:
    recoveryScript = recoveryScript,
    miniprotLifton = miniprotLifton,
    liftonDir = liftonDir
  output:
    prerecoverLiftonGff = prerecoverLiftonGff
  shell: '''
    python3 {params.recoveryScript} \
      {input.unmapped} \
      {params.miniprotLifton} \
      {input.gff} \
      {input.annotation} \
      {params.liftonDir} \
      {output.prerecoverLiftonGff}
  '''

rule cleanGff:
  conda: "env/gffutil.yaml"
  input:
    prerecoverLiftonGff = prerecoverLiftonGff
  output:
    recoverLiftonGff = recoverLiftonGff
  shell: '''
    gffread -F --keep-genes {input.prerecoverLiftonGff} -o {output.recoverLiftonGff}
  '''

# altered awk statements because lifton makes gff slighty differently from liftoff
rule liftOverStats:
  input:
    liftoffGff = liftoffGff,
    liftoffUnmapped = unmapped,
    liftonGff = liftonGff,
    liftonUnmapped = unmappedLifton,
    prerecoverLiftonGff = prerecoverLiftonGff,
    recoverLiftonGff = recoverLiftonGff
  output:
    liftOverStats = liftOverStats
  shell: '''
    echo "===============================================" > {output.liftOverStats}
    echo "Step 1: LiftOff Stats" >> {output.liftOverStats}
    liftoffMappedFeatures=$(awk '$0 !~ /^#/ && $3 == "gene"' {input.liftoffGff} | awk -F '\\t' '{{ print $9 }}' | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | sort | uniq | wc -l)
    echo "Mapped Features: $liftoffMappedFeatures" >> {output.liftOverStats}
    liftoffUnmappedFeatures=$(wc -l {input.liftoffUnmapped})
    echo "Mapped Features: $liftoffUnmappedFeatures >> {output.liftOverStats}
    liftoffMappedTranscripts=$(awk '$0 !~ /^#/ && $3 == "mRNA"' {input.liftoffGff} | awk -F '\\t' '{{ print $9 }}' | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | awk -F '_' ' BEGIN {{OFS="_"}} {{ print $1, $2 }}' | sort | uniq | wc -l)
    echo "Mapped Transcripts: $liftoffMappedTranscripts >> {output.liftOverStats}
    echo " " >> {output.liftOverStats}
    
    echo "===============================================" >> {output.liftOverStats}
    echo "Step 2: LiftOn Stats" >> {output.liftOverStats}
    liftonMappedFeatures=$(awk '$0 !~ /^#/ && $3 == "gene"' {input.liftonGff} | awk -F '\\t' '{{ print $9 }}' | grep -v "extra_copy_number" | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | sort | uniq | wc -l)
    echo "Mapped Features: $liftonMappedFeatures" >> {output.liftOverStats}
    liftonUnmappedFeatures=$(wc -l {input.liftonUnmapped})
    echo "Unmapped Features: $liftonUnmappedFeatures >> {output.liftOverStats}
    liftonMappedTranscripts=$(awk '$0 !~ /^#/ && $3 == "mRNA"' {input.liftonGff} | awk -F '\\t' '{{ print $9 }}' | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | awk -F '_' ' BEGIN {{OFS="_"}} {{ print $1, $2 }}' | sort | uniq | wc -l)
    echo "Mapped Transcripts: $liftonMappedTranscripts >> {output.liftOverStats}
    echo " " >> {output.liftOverStats}
    
    echo "===============================================" >> {output.liftOverStats}
    echo "Step 3: LiftOnCustomRecovery Stats" >> {output.liftOverStats}
    prerecoverLiftonMappedFeatures=$(awk '$0 !~ /^#/ && $3 == "gene"' {input.prerecoverLiftonGff} | awk -F '\\t' '{{ print $9 }}' | grep -v "extra_copy_number" | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | sort | uniq | wc -l)
    echo "Mapped Features: $prerecoverLiftonMappedFeatures" >> {output.liftOverStats}
    liftonPrerecoverMappedTranscripts=$(awk '$0 !~ /^#/ && $3 == "mRNA"' {input.prerecoverLiftonGff} | awk -F '\\t' '{{ print $9 }}' | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | awk -F '_' ' BEGIN {{OFS="_"}} {{ print $1, $2 }}' | sort | uniq | wc -l)
    echo "Mapped Transcripts: $liftonPrerecoverMappedTranscripts >> {output.liftOverStats}
    echo " " >> {output.liftOverStats}
    
    echo "===============================================" >> {output.liftOverStats}
    echo "Step 4: LiftOnCustomRecoveryPostGffread Stats" >> {output.liftOverStats}
    recoverLiftonMappedFeatures=$(awk '$0 !~ /^#/ && $3 == "gene"' {input.recoverLiftonGff} | awk -F '\\t' '{{ print $9 }}' | grep -v "extra_copy_number" | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | sort | uniq | wc -l)
    echo "Mapped Features: $recoverLiftonMappedFeatures" >> {output.liftOverStats}
    liftonRecoverMappedTranscripts=$(awk '$0 !~ /^#/ && $3 == "mRNA"' {input.recoverLiftonGff} | awk -F '\\t' '{{ print $9 }}' | awk -F ';' '{{ print $1 }}' | awk -F '=' '{{ print $2 }}' | awk -F '_' ' BEGIN {{OFS="_"}} {{ print $1, $2 }}' | sort | uniq | wc -l)
    echo "Mapped Transcripts: $liftonRecoverMappedTranscripts >> {output.liftOverStats}
    echo " " >> {output.liftOverStats}

    
  '''


rule downloadSingleTranscriptomeFASTQs:
  conda: "env/sra.yaml"
  threads: max(1, TOTAL_THREADS)
  params:
    rnaFastqDir = rnaSEFastqDir
  output:
    rnaSingleFQ = rnaSingleFQ
  shell: '''
    mkdir -p {params.rnaFastqDir}

    fasterq-dump {wildcards.rna} -O {params.rnaFastqDir}
  '''

rule downloadPairedTranscriptomeFASTQs:
  conda: "env/sra.yaml"
  threads: max(1, TOTAL_THREADS)
  params:
    rnaFastqDir = rnaPEFastqDir
  output:
    rnaR1FQ = rnaR1FQ,
    rnaR2FQ = rnaR2FQ
  shell: '''
    mkdir -p {params.rnaFastqDir}

    fasterq-dump {wildcards.rnapaired} -O {params.rnaFastqDir}
  '''

rule trimFASTQsSE:
  conda: "env/trim.yaml"
  input:
    rnaSingleFQ = rnaSingleFQ
  params:
    rnaTrimSEDir = rnaTrimSEDir
  output:
    rnaSingleTrimFQ = rnaSingleTrimFQ
  shell: '''
    fastp -i {input.rnaSingleFQ} -o {output.rnaSingleTrimFQ} -j {params.rnaTrimSEDir}/{wildcards.rna}.json -h {params.rnaTrimSEDir}/{wildcards.rna}.html
  '''

rule trimFASTQsPE:
  conda: "env/trim.yaml"
  input:
    rnaR1FQ = rnaR1FQ,
    rnaR2FQ = rnaR2FQ
  params:
    rnaTrimPEDir = rnaTrimPEDir
  output:
    rnaR1TrimFQ = rnaR1TrimFQ,
    rnaR2TrimFQ = rnaR2TrimFQ
  shell: '''
    fastp -i {input.rnaR1FQ} -I {input.rnaR2FQ} -o {output.rnaR1TrimFQ} -O {output.rnaR2TrimFQ} -j {params.rnaTrimPEDir}/{wildcards.rnapaired}.json -h {params.rnaTrimPEDir}/{wildcards.rnapaired}.html
  '''

rule OverhangCalculationSE:
  conda: "env/seqkit.yaml"
  input:
    rnaSingleFQ = rnaSingleTrimFQ
  output:
    rnaSingleFQStats = rnaSingleFQStats
  shell: '''
    seqkit stats -T {input.rnaSingleFQ} > {output.rnaSingleFQStats}
  '''

rule OverhangCalculationPE:
  conda: "env/seqkit.yaml"
  input:
    rnaR1TrimFQ = rnaR1TrimFQ,
    rnaR2TrimFQ = rnaR2TrimFQ
  output:
    rnaPaired1FQStats = rnaPaired1FQStats,
    rnaPaired2FQStats = rnaPaired2FQStats
  shell: '''
    seqkit stats -T {input.rnaR1TrimFQ} > {output.rnaPaired1FQStats}
    seqkit stats -T {input.rnaR2TrimFQ} > {output.rnaPaired2FQStats}
  '''

rule max_rna_read_length:
  input:
    se = expand(rnaSingleFQStats, sample = SAMPLE, rna = SINGLERNASAMPLES),
    pe_r1 = expand(rnaPaired1FQStats, sample = SAMPLE, rnapaired = PAIREDRNASAMPLES),
    pe_r2 = expand(rnaPaired2FQStats, sample = SAMPLE, rnapaired = PAIREDRNASAMPLES)
  output:
    maxlen = maxReadLengthFile
  shell: '''
    cat {input.se} {input.pe_r1} {input.pe_r2} \
      | awk 'BEGIN{{max=0}} NR>1 && $0 !~ /^file/ {{if ($8>max) max=$8}} END{{print max}}' \
      > {output.maxlen}
  '''

rule starIndexAnnotation:
  resources:
    mem_mb=mem_mb_spec,
    runtime=runtime_spec,
    cpus_per_task=16
  conda: "env/star.yaml"
  threads: 16
  input:
    genome = assembledFasta,
    gff = recoverLiftonGff,
    maxReadLengthFile = maxReadLengthFile
  params:
    rnaIndexDir = rnaIndexDir
  output:
    done = starIndexDone
  shell: '''
    mkdir -p {params.rnaIndexDir}

    maxlen=$( cat {input.maxReadLengthFile})
    sjdbOverhang=$((  $maxlen - 1 ))

    STAR \
      --runThreadN {threads} \
      --runMode genomeGenerate \
      --genomeDir {params.rnaIndexDir} \
      --genomeFastaFiles {input.genome} \
      --sjdbGTFfile {input.gff} \
      --sjdbOverhang $sjdbOverhang

    touch {output.done}
  '''

rule mapTranscriptomeStarSingle:
  resources:
    mem_mb=mem_mb_spec,
    runtime=runtime_spec,
    cpus_per_task=6
  conda: "env/star.yaml"
  threads: 6
  input:
    done = starIndexDone,
    genome = assembledFasta,
    reads = rnaSingleTrimFQ
  params:
    rnaMapDir = rnaMapDirSingle,
    rnaIndexDir = rnaIndexDir,
    mapPrefix = mapPrefixSingle
  output:
    bam = bamSingle,
    bai = baiSingle
  shell: '''
    mkdir -p {params.rnaMapDir}

    STAR \
      --runThreadN {threads} \
      --genomeDir {params.rnaIndexDir} \
      --readFilesIn {input.reads} \
      --outSAMtype BAM SortedByCoordinate \
      --outFileNamePrefix {params.mapPrefix}

    mv {params.mapPrefix}Aligned.sortedByCoord.out.bam {output.bam}
    samtools index {output.bam}
  '''

rule mapTranscriptomeStarPaired:
  resources:
    mem_mb=mem_mb_spec,
    runtime=runtime_spec,
    cpus_per_task=6
  conda: "env/star.yaml"
  threads: 6
  input:
    done = starIndexDone,
    genome = assembledFasta,
    r1 = rnaR1TrimFQ,
    r2 = rnaR2TrimFQ
  params:
    rnaMapDir = rnaMapDirPaired,
    rnaIndexDir = rnaIndexDir,
    mapPrefix = mapPrefixPaired
  output:
    bam = bamPaired,
    bai = baiPaired
  shell: '''
    mkdir -p {params.rnaMapDir}

    STAR \
      --runThreadN {threads} \
      --genomeDir {params.rnaIndexDir} \
      --readFilesIn {input.r1} {input.r2} \
      --outSAMtype BAM SortedByCoordinate \
      --outFileNamePrefix {params.mapPrefix}

    mv {params.mapPrefix}Aligned.sortedByCoord.out.bam {output.bam}
    samtools index {output.bam}
  '''

rule makeLinkedBAM:
  threads: min(1, TOTAL_THREADS)
  input:
    expand(bamSingle, sample=SAMPLE,rna = SINGLERNASAMPLES),
    expand(bamPaired, sample=SAMPLE,rnapaired = PAIREDRNASAMPLES)
  params:
    rnaMapDirSingle = rnaMapDirSingle,
    rnaMapDirPaired = rnaMapDirPaired,
    rnaMapDir = rnaMapDir
  output:
    bam = combinedBAM
  shell: '''
    mkdir -p {params.rnaMapDir}

    ln -sf {params.rnaMapDirSingle}/*.bam {params.rnaMapDir}/
    ln -sf {params.rnaMapDirPaired}/*.bam {params.rnaMapDir}/
  '''

rule stringtieAssemble:
  conda: "env/stringtie.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    bam = combinedBAM
  params:
    annotation = recoverLiftonGff,
    stringtieDir = stringtieDir
  output:
    gtf = gtf
  shell: '''
      mkdir -p {params.stringtieDir}/{wildcards.sample}

      stringtie \
        -B \
        -e \
        -p {threads} \
        -G {params.annotation} \
        -o {output.gtf} \
        {input.bam}
    '''

rule stringtieMerge:
  conda: "env/stringtie.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    expand(gtf, sample = SAMPLE, allrna = COMBINEDRNASAMPLES)
  params:
    listGTF = listGTF,
    annotation = recoverLiftonGff,
    stringtieDir = stringtieDir,
    summaryDir = summaryDir
  output:
    mergedGTF = mergedGTF
  shell: '''
      mkdir -p {params.summaryDir}

      ls {params.stringtieDir}/*/*.gtf > {params.listGTF}

      stringtie \
        --merge \
        -p {threads} \
        -m 0 \
        -G {params.annotation} \
        -o {output.mergedGTF} \
        {params.listGTF}

      rm {params.listGTF}
    '''

rule stringtieAssembleInd:
  conda: "env/stringtie.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    gtfMerge = gtfMerge,
    bam = combinedBAM
  params:
    stringtieIndDir = stringtieIndDir
  output:
    gtf = mergedGTFsE
  shell: '''
    mkdir -p {params.stringtieIndDir}

    stringtie \
      -B \
      -e \
      -p {threads} \
      -G {input.gtfMerge} \
      -o {output.gtf} \
      {input.bam}
    '''

rule stringtieAssembleWithMergedAnnotation:
  conda: "env/stringtie.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    mergedGTF = expand(mergedGTF, sample = SAMPLE),
    bam = expand(combinedBAM, sample = SAMPLE, allrna = COMBINEDRNASAMPLES)
  params:
    gtfMergeDir = gtfMergeDir
  output:
    gtf = gtfMerge
  shell: '''
    mkdir -p {params.gtfMergeDir}

    stringtie \
      -p {threads} \
      -e \
      -B \
      -G {input.mergedGTF} \
      -o {output.gtf} \
      {input.bam}
    '''

rule prepDEmerged:
  threads: min(4, TOTAL_THREADS)
  input:
    expand(gtfMerge, sample = SAMPLE, allrna = COMBINEDRNASAMPLES)
  params:
    countDir = gtfMergeDir,
    prepDE = prepDEScript
  output:
    geneCount = geneCount,
    transcriptCount = transcriptCount
  shell: '''
      mkdir -p {params.countDir}

      python3 {params.prepDE} \
        -i {params.countDir} \
        -g {output.geneCount} \
        -t {output.transcriptCount} \
        -s W23
    '''

rule prepDEmergedInd:
  threads: min(4, TOTAL_THREADS)
  input:
    expand(mergedGTFsE, sample = SAMPLE, allrna = COMBINEDRNASAMPLES)
  params:
    countDir = expand(stringtieIndDir, sample = SAMPLE),
    prepDE = prepDEScript
  output:
    geneCount = geneCountInd,
    transcriptCount = transcriptCountInd
  shell: '''
      python3 {params.prepDE} \
        -i {params.countDir} \
        -g {output.geneCount} \
        -t {output.transcriptCount} \
        -s W23
    '''

#adding braker and gene prediction/annotation
#takes like 2.5 days - probably depending on how much transcriptome we have
rule braker:
  resources:
    mem_mb=500000,
    runtime=6000,
    cpus_per_task=24
  conda: "env/braker.yaml"
  threads: 24
  input:
    genome = assembledFasta,
    bam = lambda wildcards: expand(combinedBAM, sample = SAMPLE, allrna = COMBINEDRNASAMPLES) 
  params: 
    javaBin = javaBin,
    gushrBin = gushrBin,
    genemarkBin = genemarkBin
  output:
    braker = protected(braker),
    aa = protected(aa)
  shell: '''
    mkdir -p {wildcards.sample}

    species_dir="$CONDA_PREFIX/config/species/{wildcards.sample}"
    rm -rf $species_dir

    bamFiles=( {input.bam} )
    bamInput=$(IFS=, ; echo "${{bamFiles[@]}}")

    echo $bamInput

    braker.pl --species={wildcards.sample} \
      --genome={input.genome} \
      --bam="$bamInput" \
      --UTR=on \
      --threads {threads} \
      --workingdir=braker_{wildcards.sample} \
      --verbosity=3 \
      --JAVA_PATH={params.javaBin} \
      --GUSHR_PATH={params.gushrBin} \
      --GENEMARK_PATH={params.genemarkBin}
  '''

rule BUSCOanalysisProt:
  resources:
    mem_mb=200000,
    runtime=2880,
    cpus_per_task=24
  threads: 24
  conda: "env/BUSCOanalysis.yaml"
  input:
    aa = aa
  params:
    clade = clade
  output:
    full_table = protected(fullTableProt),
    outputSummary = protected(outputSummaryProt)
  shell: '''
    export _JAVA_OPTIONS="-Xmx48g"

    busco -c {threads} --metaeuk \
      --metaeuk_parameters="--disk-space-limit=1000M,--remove-tmp-files=1" \
      --metaeuk_rerun_parameters="--disk-space-limit=1000M,--remove-tmp-files=1" \
      -i {input.aa} \
      -o busco-{wildcards.sample}-prot \
      -m prot \
      -f \
      -l {params.clade}
  '''

rule parseBUSCOProt:
  input:
    buscoGenomeCSV = buscoGenomeCSV,
    full_table = fullTableProt,
    outputSummary = outputSummaryProt 
  params:
    buscoDir = buscoProtDir
  output:
    buscoCSV = buscoBothCSV
  shell: '''
    if [ -e {output.buscoCSV} ]; 
    then echo "File exists. Nothing to do"; 
    else cp {input.buscoGenomeCSV} {output.buscoCSV}; 
    fi

    cat {input.outputSummary} | grep "(S)" | awk -v strain="{wildcards.sample}-prot" '{{print strain","$1}}' > {params.buscoDir}/complete_single.txt

    cat {input.outputSummary} | grep "(D)" | awk '{{print $1}}' > {params.buscoDir}/complete_duplicated.txt

    cat {input.outputSummary} | grep "(F)" | awk '{{print $1}}' > {params.buscoDir}/fragmented.txt

    cat {input.outputSummary} | grep "(M)" | awk '{{print $1}}' > {params.buscoDir}/missing.txt

    paste -d "," {params.buscoDir}/complete_single.txt {params.buscoDir}/complete_duplicated.txt {params.buscoDir}/fragmented.txt {params.buscoDir}/missing.txt >> {output.buscoCSV}

    rm {params.buscoDir}/complete_single.txt {params.buscoDir}/complete_duplicated.txt {params.buscoDir}/fragmented.txt {params.buscoDir}/missing.txt
  '''

rule buscoRscriptBoth:
  conda: "env/buscoRscript.yaml"
  input:
    buscoCSV = expand(buscoBothCSV, sample = SAMPLE)
  params:
    buscoRscript = buscoRscript
  output:
    buscoPDF = buscoBothPDF
  shell: '''
    Rscript {params.buscoRscript} \
      {input.buscoCSV} \
      {output.buscoPDF}
  '''

rule brakerGtfToGff3:
  conda: "env/gffutil.yaml"
  input:
    gtf = braker
  params:
    annotationMergeDir = annotationMergeDir
  output:
    gff3 = brakerGff3
  shell: '''
    mkdir -p {params.annotationMergeDir}

    gffread {input.gtf} -o {output.gff3}
  '''

rule gffcompare:
  conda: "env/gffutil.yaml"
  input:
    recoverLiftonGff = recoverLiftonGff,
    brakerGff3 = brakerGff3
  params:
    annotationMergeDir = annotationMergeDir
  output:
    brakerOnlyGtf = brakerOnlyGtf
  shell: '''
    gffcompare -r {input.recoverLiftonGff} \
      -o {params.annotationMergeDir}/{wildcards.sample}.braker \
      {input.brakerGff3}
  '''

rule gffFilter:
  conda: "env/gffutil.yaml"
  input:
    gtf = brakerOnlyGtf
  output:
    ids = brakerUniqueIds,
    uniqueGtf = brakerUniqueGtf
  shell: '''
    awk '$3=="transcript" && /class_code "u"/ {{
      match($0, /transcript_id "([^"]+)"/, a);
      print a[1]
    }}' {input.gtf} > {output.ids}

    awk '
      NR==FNR {{keep[$1]=1; next}}

      {{
        tid=""
        if (match($0, /transcript_id "([^"]+)"/, a)) {{
          tid=a[1]
        }}

        if (tid in keep) {{
          print
        }}
      }}
    ' {output.ids} {input.gtf} > {output.uniqueGtf}
  '''


# ***************************************************
# ***************************************************
# **                                               **
# **                    sRNA                       **
# **                                               **
# ***************************************************
# ***************************************************
# get the sRNA fastqs using fasterq-dump
rule downloadSrnaFASTQs:
  conda: "env/sra.yaml"
  threads: max(1, TOTAL_THREADS)
  params:
    fastqDir = srnaFastqDir
  output:
    fastq = srnaFastq
  shell: '''
    mkdir -p {params.fastqDir}

    fasterq-dump {wildcards.srna} -O {params.fastqDir}
  '''

rule srnaRawFastQC:
  conda: "env/fastqc.yaml"
  input:
    fastq = srnaFastq
  params:
    fastqcDir = srnaRawFastqcDir
  output:
    fastqcReport = srnaRawFastqcReport
  shell: '''
    mkdir -p {params.fastqcDir}

    fastqc -o {params.fastqcDir} {input.fastq}
  '''

#pick correct adapters
#trim fastqs for these adapters
#bioconda::cutadapt=5.2
#https://acsess.onlinelibrary.wiley.com/doi/10.1002/tpg2.70107
rule trimSrnaAdapters:
  conda: "env/cutadapt.yaml"
  input: 
    fastq = srnaFastq
  params:
    trimFastqDir = srnaTrimFastqDir,
    adapter3prime = srnaAdapter3prime,
    adapter5prime = srnaAdapter5prime
  output:
    trimmedFastq = srnaTrimFastq
  shell: '''
    mkdir -p {params.trimFastqDir}

    cutadapt \
      -a {params.adapter3prime} \
      -g {params.adapter5prime} \
      -m 18 -M 50 -j 0 --max-n 0 \
      -o {output.trimmedFastq} \
      {input.fastq}
  '''

#get quality metrics for trimmed fastqs
#bioconda::fastqc=0.12.1
rule srnaFastQC:
  conda: "env/fastqc.yaml"
  input:
    trimmedFastq = srnaTrimFastq
  params:
    fastqcDir = srnaTrimFastqcDir
  output:
    fastqcReport = srnaTrimFastqcReport
  shell: '''
    mkdir -p {params.fastqcDir}

    fastqc -o {params.fastqcDir} {input.trimmedFastq}
  '''

rule downloadTrna:
  params:
    trnaLink = trnaLink
  output:
    trnaFaGz = trnaFaGz 
  shell: '''
    wget -O {output.trnaFaGz} {params.trnaLink}
  '''

rule downloadRrna:
  params:
    rrnaSsuLink = rrnaSsuLink,
    rrnaLsuLink = rrnaLsuLink 
  output:
    rrnaSsuFaGz = rrnaSsuFaGz,
    rrnaLsuFaGz = rrnaLsuFaGz
  shell: '''
    wget -O {output.rrnaSsuFaGz} {params.rrnaSsuLink}
    wget -O {output.rrnaLsuFaGz} {params.rrnaLsuLink}
  '''

rule combineTrnaAndRrna:
  input:
    trnaFaGz = expand(trnaFaGz, genomeType = genomeTypeList),
    rrnaSsuFaGz = rrnaSsuFaGz,
    rrnaLsuFaGz = rrnaLsuFaGz
  output:
    rnaFaGz = rnaFaGz
  shell: '''
    cat {input.trnaFaGz} {input.rrnaLsuFaGz} {input.rrnaSsuFaGz} > {output.rnaFaGz}
  '''

rule buildTrnaAndRrnaIndex:
  conda: "env/bowtie.yaml"
  input:
    genome = rnaFaGz
  params:
    seqDir = srnaResourcesDir
  output:
    multiext(rnaBowtieBt2prefix, *suffix)
  shell: '''
    bowtie-build {input.genome} {params.seqDir}/rna
  '''

#aligning trna and rrna and then using the unaligned output
rule removeTrnaAndRrna:
  resources:
    mem_mb_spec=200000,
    runtime_spec=2880
  threads: 16
  conda: "env/bowtie.yaml"
  input:
    multiext(rnaBowtieBt2prefix, *suffix),
    trimmedFastq = srnaTrimFastq
  params:
    seqDir = srnaResourcesDir
  output:
    cleanFastq = srnaCleanFastq
  shell: '''
    bowtie -x {params.seqDir}/rna \
      -p {threads} \
      {input.trimmedFastq} \
      -q -n 0 \
      --un {output.cleanFastq}
  '''

rule srnaNoContamFastQC:
  conda: "env/fastqc.yaml"
  input:
    fastq = srnaCleanFastq
  params:
    fastqcDir = srnaNoContamFastqcDir
  output:
    fastqcReport = srnaNoContamFastqcReport
  shell: '''
    mkdir -p {params.fastqcDir}

    fastqc -o {params.fastqcDir} {input.fastq}
  '''

rule buildAlignIndex:
  conda: "env/bowtie.yaml"
  input:
    genome = assembledFasta
  params:
    seqDir = srnaSeqDir
  output:
    multiext(srnaBowtieBt2prefix, *suffix)
  shell: '''
    bowtie-build {input.genome} {params.seqDir}/srna
  '''

#align trimmed fastqs to 
#bioconda::bowtie=1.3.1
#https://acsess.onlinelibrary.wiley.com/doi/10.1002/tpg2.70107
#settings chosen based on above paper
#-q input files are fastq
#-N 0 must be a perfect match
#-k 1 reports only one alignment per read --should this be removed? logic for this?
#–no-1 mm-upfront - can't find this on help page
#–no-unal no sam files for unaligned
#–no-sq suppress @SG header lines? why?
#–norc - don't allow reverse complement
rule alignSrna:
  resources:
    mem_mb_spec=200000,
    runtime_spec=2880
  threads: 4
  conda: "env/bowtie.yaml"
  input:
    multiext(srnaBowtieBt2prefix, *suffix),
    cleanFastq = srnaCleanFastq
  params:
    seqDir = srnaSeqDir,
    alignDir = srnaAlignDir,
    sam = srnaAlignSam
  output:
    bam = srnaAlignBam,
    fastq = srnaAlignFastq
  shell: '''
    mkdir -p {params.alignDir}

    bowtie -x {params.seqDir}/srna \
      -p {threads} \
      -n 0 -k 50 --no-unal \
      -q {input.cleanFastq} \
      -S {params.sam}

    samtools view -b {params.sam} | samtools sort -O bam -o {output.bam}
    samtools fastq -@ {threads} {params.sam} > {output.fastq}

    rm {params.sam}
  '''

rule shortStackDNMiRna:
  resources:
    mem_mb_spec=200000,
    runtime_spec=2880,
    cpus_per_task=24
  conda: "env/shortstack.yaml"
  threads: 24
  input: 
    bam = expand(srnaAlignBam, sample = SAMPLE, srna = SMALLRNASAMPLES),
    genome = assembledFasta
  params:
    shortstackDir = shortstackDNMiRnaDir
  output:
    shortStackDNMiRnaBam = shortStackDNMiRnaBam
  shell: '''
    rm -rf {params.shortstackDir}

    ShortStack --genomefile {input.genome} \
      --bamfile {input.bam} \
      --outdir {params.shortstackDir} \
      --threads {threads}
      --dn_mirna
  '''

rule shortStackKnownMiRna:
  resources:
    mem_mb_spec=200000,
    runtime_spec=2880,
    cpus_per_task=24
  conda: "env/shortstack.yaml"
  threads: 24
  input: 
    bam = expand(srnaAlignBam, sample = SAMPLE, srna = SMALLRNASAMPLES),
    genome = assembledFasta,
    knownMiRNA = knownMiRNA
  params:
    shortstackDir = shortstackKnownMiRnaDir
  output:
    shortStackKnownMiRnaBam = shortStackKnownMiRnaBam
  shell: '''
    rm -rf {params.shortstackDir}

    ShortStack --genomefile {input.genome} \
      --bamfile {input.bam} \
      --outdir {params.shortstackDir} \
      --threads {threads}
      --known_miRNAs {input.knownMiRNA}
  '''

rule installPHASIS:
  conda: "env/phasis_1.yaml"
  params:
    phasisDir = phasisDir,
    phasisLink = phasisLink
  output:
    done = phasisInstallDone
  shell: '''
    mkdir -p "{params.phasisDir}"
    git clone {params.phasisLink} "{params.phasisDir}"
    echo after git clone
    echo "PWD: $PWD"
    ls -ld "{params.phasisDir}"
    ls -la "{params.phasisDir}"
    python -m pip install -U pip
    python -m pip install -e {params.phasisDir}
    helpmessage="$(phasis -h)"
    echo "PHASIS installed!" > {output.done}
    echo $helpmessage >>{output.done}
  '''

rule getTagFilePhasis:
  conda: "env/phasis_1.yaml"
  input:
    done = phasisInstallDone,
    srnaAlignFastq = srnaAlignFastq
  params:
    phasisDir = phasisDir,
    phasisFastqToTag = phasisFastqToTag
  output:
    srnaAlignTag = srnaAlignTag
  shell: '''
    python3 {params.phasisFastqToTag} {input.srnaAlignFastq}
  '''

# phasis_lock=1 is just a resource I made up, 
# and I specify it in the command line
# I only want phasis to run one at a time, not in parallel
# I was having issues with running phasis through snakemake
rule runPhasis:
  resources:
    mem_mb_spec=500000,
    runtime_spec=5760,
    cpus_per_task=12,
    phasis_lock=1
  threads: 12
  conda: "env/phasis_1.yaml"
  input:
    srnaAlignTag = expand(srnaAlignTag, sample = SAMPLE, srna = SMALLRNASAMPLES),
    genome = assembledFasta
  params:
    phasisDir = phasisDir,
    phasisOutputDir = phasisOutputDir
  output:
    phasisGff = phasisGff
  shell: '''
    phasis -mindepth 1 \
      -phase {wildcards.phase} \
      -libformat T \
      -reference {input.genome} \
      --outdir {params.phasisOutputDir} \
      -cores {threads} \
      -maxhits 25 \
      -libs {input.srnaAlignTag}
  '''


rubyinstallScript = os.path.join(mainDir, 'scripts', 'ruby_install.sh')
rubyInstalled = os.path.join(mainDir, 'ruby_installed.txt')
phenogramScript = os.path.join(mainDir, 'scripts', 'ruby_install.sh')

rule installPhenogram:
  conda: "env/ruby.yaml"
  input:
    rubyinstallScript = rubyinstallScript
  output:
    rubyInstalled = rubyInstalled
  shell: '''
    bash {input.rubyinstallScript}

    echo "Ruby Installed and ready for phenogram!" > {output.rubyInstalled}
  '''

rule visualizePHASLociPhenogram:
  input:
    rubyInstalled = rubyInstalled,
    phenogramScript = phenogramScript
  output:

  shell: '''
    ruby {input.phenogramScript}
  '''