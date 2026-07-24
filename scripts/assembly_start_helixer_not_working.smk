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

SAMPLE = ["w23-hifi"]
clade = "poales_odb12" #for BUSCO -> need to look this up in advance
# using these for removing contamination
taxID = "4577"
species = "Zea mays"
species_file_name = "Zea_mays_W23"
helixer_lineage = "land_plant"
genecad_model = "plant" #or animal for vertebrates

#for running gpu processes
mem_mb_gpu=16000
slurm_partition_gpu="gpu-a100"
slurm_account_gpu="genome-center-grp"
gres_gpu="--gres=gpu:1"
runtime_gpu=2880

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


transcriptomeDir = os.path.join(mainDir, "transcriptome")
liftoffGff = os.path.join(transcriptomeDir, "{sample}_liftoff.gff3")
unmapped = os.path.join(transcriptomeDir, "{sample}_unmapped.txt")
liftOffStats = os.path.join(transcriptomeDir, "{sample}_stats.txt")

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

braker = os.path.join(mainDir, '{sample}','braker.gtf')
aa = os.path.join(mainDir, '{sample}','braker.aa')

predictionsDir = os.path.join(mainDir, "predictions")
helixerGff = os.path.join(predictionsDir, "{sample}_helixer.gff3")
geneCadGff = os.path.join(predictionsDir, "{sample}_GeneCAD_final.gff")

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
    expand(ragtagRenamedFasta, sample=SAMPLE),
    expand(genomeScopeOutput, sample=SAMPLE),
    expand(fcsgxReport, sample=SAMPLE),
    expand(fcsgxSummary, sample=SAMPLE),
    expand(plotSrPDF, sample=SAMPLE),
    expand(plotSrITXPDF, sample=SAMPLE),
    expand(liftOffStats, sample=SAMPLE),
    expand(starIndexDone, sample=SAMPLE),
    expand(bamSingle, sample=SAMPLE,rna = SINGLERNASAMPLES),
    expand(bamPaired, sample=SAMPLE,rnapaired = PAIREDRNASAMPLES),
    geneCount,
    transcriptCount,
    geneCountInd,
    transcriptCountInd,
    expand(braker, sample = SAMPLE),
    expand(aa, sample = SAMPLE),
    expand(helixerGff, sample = SAMPLE),
    expand(geneCadGff, sample = SAMPLE),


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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.60)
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.90)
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.60)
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.85)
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.80)
  conda: "env/BUSCOanalysis.yaml"
  threads: min(10, TOTAL_THREADS)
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
    buscoGenomeCSV = buscoGenomeCSV,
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.80)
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.99)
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

rule chrOnlySample:
  conda: "env/seqkit.yaml"
  input:
    ref = refChr,
    genome = ragtagRenamedFasta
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
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.50)
  conda: "env/minimap.yaml"
  threads: min(16, TOTAL_THREADS)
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
    mem_mb = lambda wc: int(TOTAL_MEM_MB * 0.20)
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

rule liftOff:
  resources:
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.50)
  conda: "env/liftoff.yaml"
  threads: min(16, TOTAL_THREADS)
  input:
    gff = annotation,
    ref = reference,
    target = ragtagRenamedFasta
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
  conda: "env/star.yaml"
  threads: min(16, TOTAL_THREADS)
  input:
    genome = ragtagRenamedFasta,
    gff = liftoffGff,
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
  conda: "env/star.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    done = starIndexDone,
    genome = ragtagRenamedFasta,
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
  conda: "env/star.yaml"
  threads: min(4, TOTAL_THREADS)
  input:
    done = starIndexDone,
    genome = ragtagRenamedFasta,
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
    annotation = liftoffGff,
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
    annotation = liftoffGff,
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
  conda: "env/braker.yaml"
  threads: min(24, TOTAL_THREADS)
  input:
    genome = ragtagRenamedFasta,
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

    bamFiles=( {input.bam} )
    bamInput=$(IFS=, ; echo "${{bamFiles[@]}}")

    echo $bamInput

    braker.pl --species={wildcards.sample} \
      --genome={input.genome} \
      --bam="$bamInput" \
      --UTR=on \
      --threads {threads} \
      --workingdir={wildcards.sample} \
      --verbosity=3 \
      --JAVA_PATH={params.javaBin} \
      --GUSHR_PATH={params.gushrBin} \
      --GENEMARK_PATH={params.genemarkBin}
  '''

rule BUSCOanalysisProt:
  resources:
    mem_mb=lambda wc: int(TOTAL_MEM_MB * 0.80)
  conda: "env/BUSCOanalysis.yaml"
  threads: min(16, TOTAL_THREADS)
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

# ML for gene prediction
# best if you use a gpu
rule runHelixer:
  resources:
    mem_mb=mem_mb_gpu,
    slurm_partition=slurm_partition_gpu,
    slurm_account=slurm_account_gpu,
    gres=gres_gpu,
    runtime=runtime_gpu
  threads: min(16, TOTAL_THREADS)
  container: "docker://gglyptodon/helixer-docker:latest"
  input:
    fasta = ragtagRenamedFasta
  params:
    predictionsDir = predictionsDir,
    species_file_name = species_file_name,
    helixer_lineage = helixer_lineage
  output:
    gff = protected(helixerGff)
  shell: '''
    mkdir -p {params.predictionsDir}

    fetch_helixer_models.py

    Helixer.py \
      --lineage {params.helixer_lineage}\
      --fasta-path {input.fasta} \
      --gff-output-path {output.gff} \
      --species {params.species_file_name}
  '''

# best if you use a gpu
rule runGeneCAD:
  resources:
    mem_mb=mem_mb_gpu,
    slurm_partition=slurm_partition_gpu,
    slurm_account=slurm_account_gpu,
    gres=gres_gpu,
    runtime=runtime_gpu
  threads: min(16, TOTAL_THREADS)
  container: os.path.join(mainDir, "apptainer/images/genecad_v1_latest.sif")
  input:
    fasta = ragtagRenamedFasta
  params:
    predictionsDir = predictionsDir,
    genecad_model = genecad_model
  output:
    gff = protected(geneCadGff)
  shell: '''
    mkdir -p {params.predictionsDir}

    genecad predict \
      -i {input.fasta} \
      -o {params.predictionsDir} \
      -s {wildcards.sample} \
      -m {params.genecad_model}
  '''

rule renameGenesToW23:
  conda: "env/agat.yaml"
  input:
  output:
  shell: '''

  '''

#identifying syntenic regions
rule runDAGChainer:
  conda: "env/dagchainer.yaml"
  input:
  output:
  shell: '''

  '''