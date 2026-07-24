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
taxID = "4577"
species = "Zea mays"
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
repeatMaskerFasta = os.path.join(repeatMaskerDir, "cleaned_{sample}.fasta.masked")
assembledFasta = os.path.join(repeatMaskerDir, "{sample}_softmasked.fasta")


transcriptomeDir = os.path.join(mainDir, "transcriptome")
liftonDir = os.path.join(transcriptomeDir, "lifton_{sample}")
liftoffGff = os.path.join(transcriptomeDir, "{sample}_liftoff.gff3")
unmapped = os.path.join(transcriptomeDir, "{sample}_unmapped.txt")
liftOffStats = os.path.join(transcriptomeDir, "{sample}_stats.txt")
liftonGff = os.path.join(liftonDir, "{sample}_lifton.gff3")
unmappedLifton = os.path.join(liftonDir, "lifton_output", "stats", "unmapped_features.txt")
miniprotLifton = os.path.join(liftonDir, "lifton_output", "miniprot", "miniprot.gff3")
recoveryScript = os.path.join(mainDir, "scripts", "doublecheckLiftOnUnmapped.py3")
prerecoverLiftonGff = os.path.join(liftonDir, "{sample}_lifton_prerecovered.gff3")
recoverLiftonGff = os.path.join(liftonDir, "{sample}_lifton_recovered.gff3")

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
bowtie2suffix=[".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"]
bowtiesuffix=[".1.ebwt", ".2.ebwt", ".3.ebwt", ".4.ebwt", ".rev.1.ebwt", ".rev.2.ebwt"]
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
phasisFastqToTag = os.path.join(phasisDir, "Phasis", "fastqToTag.py")
phasisOutputDir = os.path.join(srnaSeqDir, "{phase}_phasis_output")
phasisCalls = os.path.join(phasisOutputDir, "{phase}_calls.tsv")

rule all:
  input:
    expand(srnaRawFastqcReport, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(srnaTrimFastqcReport, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(srnaNoContamFastqcReport, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(shortStackKnownMiRnaBam, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(shortStackDNMiRnaBam, sample = SAMPLE, srna = SMALLRNASAMPLES),
    expand(phasisCalls, sample = SAMPLE, phase = PHASES),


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
    multiext(rnaBowtieBt2prefix, *bowtiesuffix)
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
    multiext(rnaBowtieBt2prefix, *bowtiesuffix),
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
    multiext(srnaBowtieBt2prefix, *bowtiesuffix)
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
    multiext(srnaBowtieBt2prefix, *bowtiesuffix),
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
  conda: "env/python311.yaml"
  params:
    phasisDir = phasisDir,
    phasisLink = phasisLink
  output:
    done = phasisInstallDone
  shell: '''
    mamba install "numpy=1.26.4" "scikit-learn=1.3.0" -y 
    mamba install -c bioconda hisat2 samtools main::perl -y
    mkdir -p "{params.phasisDir}"
    git clone {params.phasisLink} "{params.phasisDir}"
    echo after git clone
    echo "PWD: $PWD"
    ls -ld "{params.phasisDir}"
    ls -la "{params.phasisDir}"
    if [ -f "{params.phasisDir}/setup.py" ]; then
        echo "setup.py exists in {params.phasisDir}"
    else
        echo "setup.py MISSING in {params.phasisDir}"
    fi
    python -m pip install -U pip
    python -m pip install -e {params.phasisDir}
    helpmessage="$(phasis -h)"
    echo "PHASIS installed!" > {output.done}
    echo $helpmessage >>{output.done}
  '''

rule getTagFilePhasis:
  conda: "env/python311.yaml"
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

rule runPhasis21:
  resources:
    mem_mb_spec=200000,
    runtime_spec=2880,
    cpus_per_task=12
  conda: "env/shortstack.yaml"
  threads: 12
  conda: "env/python311.yaml"
  input:
    srnaAlignTag = expand(srnaAlignTag, sample = SAMPLE, srna = SMALLRNASAMPLES),
    genome = assembledFasta
  params:
    phasisDir = phasisDir,
    phasisOutputDir = phasisOutputDir,
    phasisFastqToTag = phasisFastqToTag
  output:
    phasisCalls = phasisCalls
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

