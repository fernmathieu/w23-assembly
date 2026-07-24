#!/usr/bin/env python3
import sys
import pandas as pd
import pyranges as pr


def getArgs():
	unmapped_file = sys.argv[1]
	miniprot_gff_file = sys.argv[2]
	lifton_gff_file = sys.argv[3]
	orig_file = sys.argv[4]
	output_path = sys.argv[5]
	return unmapped_file, miniprot_gff_file, lifton_gff_file, orig_file, output_path

def loadUnmapped(filepath):
	headers = ["gene", "type"]
	unmapped = pd.read_csv(filepath, sep="\t", names = headers)
	return unmapped

def loadgff(filepath):
	headers = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
	gff = pd.read_csv(
		filepath,
		sep="\t",
		comment="#",
		names=headers
	)

	attr = (
		gff["attributes"]
		.fillna("")
		.str.split(";")
		.explode()
		.str.split("=", n=1, expand=True)
	)
	attr.columns = ["key", "value"]
	attr["row"] = attr.index
	attr = attr.dropna(subset=["key", "value"])
	attr = attr.drop_duplicates(subset=["row", "key"])
	attr_df = attr.pivot(index="row", columns="key", values="value")
	attr_df.columns = [f"attr_{c}" for c in attr_df.columns]

	# join to main
	gff = gff.join(attr_df)

	# Convert numeric fields
	for col in ["attr_protein_identity", "attr_dna_identity"]:
		if col in gff.columns:
			gff[col] = pd.to_numeric(gff[col], errors="coerce")

	gff = gff[gff["type"] == "mRNA"]
	gff = gff.dropna(axis=1, how="all")
	return gff

def main():
	unmapped_file, miniprot_gff_file, lifton_gff_file, orig_file, output_path, = getArgs()
	unmapped = loadUnmapped(unmapped_file)
	miniprot = loadgff(miniprot_gff_file)
	lifton = loadgff(lifton_gff_file)
	orig = loadgff(orig_file)

	miniprot["target_gene"] = (miniprot["attr_Target"].str.split().str[0].str.replace("_T.*", "", regex=True))
	unmapped_expanded = unmapped.merge(miniprot,left_on="gene",right_on="target_gene",how="left")
	
	lifton = lifton[[
		"seqid",
		"start",
		"end",
		"attr_ID",
		"attr_Parent",
		"attr_mutation",
		"attr_protein_identity",
		"attr_dna_identity",
		"attr_status"
	]].rename(columns={
		"seqid": "lifton_seqid",
		"start": "lifton_start",
		"end": "lifton_end",
		"attr_ID": "lifton_transcript_id",
		"attr_Parent": "lifton_gene_id",
		"attr_mutation": "lifton_mutation",
		"attr_protein_identity": "lifton_protein_identity",
		"attr_dna_identity": "lifton_dna_identity",
		"attr_status": "lifton_status"
	})

	miniprot_for_overlap = unmapped_expanded.dropna(
		subset=["seqid", "start", "end"]
	).copy()

	lifton = lifton.dropna(
		subset=["lifton_seqid", "lifton_start", "lifton_end"]
	).copy()

	miniprot_for_overlap["start"] = miniprot_for_overlap["start"].astype(int) - 1
	miniprot_for_overlap["end"] = miniprot_for_overlap["end"].astype(int)

	lifton["lifton_start"] = lifton["lifton_start"].astype(int) - 1
	lifton["lifton_end"] = lifton["lifton_end"].astype(int)

	# putting overlap
	gr_miniprot = pr.PyRanges(
		miniprot_for_overlap.rename(columns={
			"seqid": "Chromosome",
			"start": "Start",
			"end": "End"
		})
	)

	gr_lifton = pr.PyRanges(
		lifton.rename(columns={
			"lifton_seqid": "Chromosome",
			"lifton_start": "Start",
			"lifton_end": "End"
		})
	)

	overlaps = gr_miniprot.join(gr_lifton).df

	orig_subset = orig[[
		"attr_Parent",
		"seqid",
		"start",
		"end"
	]].rename(columns={
		"attr_Parent": "orig_gene",
		"seqid": "orig_seqid",
		"start": "orig_start",
		"end": "orig_end"
	})

	replacement = orig[[
		"attr_Parent",
		"seqid",
		"start",
		"end"
	]].rename(columns={
		"attr_Parent": "rep_gene",
		"seqid": "rep_seqid",
		"start": "rep_start",
		"end": "rep_end"
	})

	overlaps = overlaps.merge(
		orig_subset,
		left_on="gene",
		right_on="orig_gene",
		how="left"
	)

	overlaps = overlaps.merge(
		replacement,
		left_on="lifton_gene_id",
		right_on="rep_gene",
		how="left"
	)

	overlaps_same_chr = overlaps[
		overlaps["Chromosome"] == overlaps["orig_seqid"]].copy()

	overlaps_no_same_chr = overlaps[
		overlaps["Chromosome"] != overlaps["orig_seqid"]].copy()

	overlaps_same_chr = overlaps_same_chr[
		overlaps_same_chr["orig_seqid"] != overlaps_same_chr["rep_seqid"]].copy()

	overlaps_same_chr["miniprot_length"] = overlaps_same_chr["End"].fillna(0).astype(int) - overlaps_same_chr["Start"].fillna(0).astype(int)
	overlaps_same_chr["lifton_length"] = overlaps_same_chr["End_b"].fillna(0).astype(int) - overlaps_same_chr["Start_b"].fillna(0).astype(int)
	overlaps_same_chr["orig_length"] = overlaps_same_chr["orig_end"].fillna(0).astype(int) - overlaps_same_chr["orig_start"].fillna(0).astype(int)
	overlaps_same_chr["rep_length"] = overlaps_same_chr["rep_end"].fillna(0).astype(int) - overlaps_same_chr["rep_start"].fillna(0).astype(int)

	overlaps_same_chr["attr_Identity"] = pd.to_numeric(
		overlaps_same_chr["attr_Identity"], errors="coerce"
	)

	overlaps_same_chr["lifton_protein_identity"] = pd.to_numeric(
		overlaps_same_chr["lifton_protein_identity"], errors="coerce"
	)

	better_miniprot = overlaps_same_chr[
		((overlaps_same_chr["attr_Identity"] > overlaps_same_chr["lifton_protein_identity"]) |
		(overlaps_same_chr["lifton_protein_identity"].isna())) &
		(overlaps_same_chr["attr_Identity"] >= 0.95) &
		(overlaps_same_chr["attr_Positive"] >= 0.95) &
		(overlaps_same_chr["attr_StopCodon"] == 1)]

	better_lifton = overlaps_same_chr[
		(overlaps_same_chr["attr_Identity"] < overlaps_same_chr["lifton_protein_identity"]) |
		(overlaps_same_chr["lifton_protein_identity"].isna())
	]

	equal = overlaps_same_chr[
		(overlaps_same_chr["attr_Identity"] == overlaps_same_chr["lifton_protein_identity"]) |
		(overlaps_same_chr["lifton_protein_identity"].isna())
	]

	print(len(better_miniprot))
	print(len(better_lifton))
	print(len(equal))

	overlaps.to_csv("overlaps.csv", index=False)
	overlaps_same_chr.to_csv("overlaps_same_chr.csv", index=False)
	better_miniprot.to_csv("better_miniprot.csv", index=False)
	better_lifton.to_csv("better_lifton.csv", index=False)
	equal.to_csv("equal.csv", index=False)
	overlaps_no_same_chr.to_csv("overlaps_no_same_chr.csv", index=False)

	print("After csv")

	for gene in unmapped["gene"]:

		if gene == "Zm00001eb356140":
			print(miniprot[miniprot["attr_Target"].str.contains(gene)])
			print(lifton[lifton["lifton_gene_id"] == gene])
			print(gene)



main()




