#!/usr/bin/env python3
import sys, os, re
import pandas as pd
import pyranges as pr


def getArgs():
	unmapped_file = sys.argv[1]
	miniprot_gff_file = sys.argv[2]
	lifton_gff_file = sys.argv[3]
	orig_file = sys.argv[4]
	output_path = sys.argv[5]
	out_gff_file = sys.argv[6]
	return unmapped_file, miniprot_gff_file, lifton_gff_file, orig_file, output_path, out_gff_file

def loadUnmapped(filepath):
	headers = ["gene", "type"]
	unmapped = pd.read_csv(filepath, sep="\t", names = headers)
	return unmapped

def loadgff(filepath, record_type):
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

	gff = gff[gff["type"] == record_type]
	gff = gff.dropna(axis=1, how="all")
	return gff

def loadFullGff(filepath):
	headers = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
	fullGff = pd.read_csv(
		filepath,
		sep="\t",
		comment="#",
		names=headers
	)

	return fullGff

def combineRecords(unmapped, miniprot, lifton, orig, output_path):
	miniprot["target_gene"] = (miniprot["attr_Target"].str.split().str[0].str.replace("_T.*", "", regex=True))
	miniprot["transcript"] = miniprot["attr_Target"].str.split().str[0]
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

	#save csvs for manual inspectio
	overlaps.to_csv(os.path.join(output_path, "overlaps.csv"), index=False)
	overlaps_same_chr.to_csv(os.path.join(output_path, "overlaps_same_chr.csv"), index=False)

	return overlaps_same_chr

def chooseTranscripts(overlaps_same_chr, output_path):
	better_miniprot = overlaps_same_chr[
		((overlaps_same_chr["attr_Identity"] > overlaps_same_chr["lifton_protein_identity"]) |
		(overlaps_same_chr["lifton_protein_identity"].isna())) &
		(overlaps_same_chr["attr_Identity"] >= pd.to_numeric(0.95)) &
		(overlaps_same_chr["attr_StopCodon"] == "1")]

	#move transcript ids to it's own df
	transcripts_chosen = better_miniprot[["transcript","lifton_transcript_id"]]
	transcripts_chosen = transcripts_chosen.drop_duplicates()

	#get unique list of ids to add ad ids to remove
	chosen_miniprot_ids = set(transcripts_chosen["transcript"])
	remove_lifton_ids = set(transcripts_chosen["lifton_transcript_id"])

	better_miniprot.to_csv(os.path.join(output_path, "better_miniprot.csv"), index=False)
	transcripts_chosen.to_csv(os.path.join(output_path, "transcripts_chosen.csv"), index=False)
	return chosen_miniprot_ids, remove_lifton_ids

def gatherAndCreateMiniprot(chosen_miniprot_ids, miniprot, miniprot_cds):
    miniprot = miniprot.copy()
    miniprot_cds = miniprot_cds.copy()

    # -------------------------
    # Select chosen mRNA rows
    # -------------------------
    miniprot["transcript"] = miniprot["attr_Target"].str.split().str[0]
    miniprot["gene_id"] = miniprot["transcript"].str.replace(
        r"_T\d+$", "", regex=True
    )

    chosen_miniprot = miniprot[
        miniprot["transcript"].isin(chosen_miniprot_ids)
    ].copy()

    chosen_miniprot["source"] = "miniprot_recovery"
    chosen_miniprot["miniprot_id"] = chosen_miniprot["attr_ID"]

    mrna_mask = chosen_miniprot["type"] == "mRNA"

    chosen_miniprot.loc[mrna_mask, "attributes"] = chosen_miniprot.loc[mrna_mask].apply(
        lambda row: (
            f"ID={row['transcript']}"
            f";Parent={row['gene_id']}"
            f";miniprot_id={row['miniprot_id']}"
            f";Rank={row['attr_Rank']}"
            f";Identity={row['attr_Identity']}"
            f";Positive={row['attr_Positive']}"
            f";StopCodon={row['attr_StopCodon']}"
            f";Target={str(row['attr_Target']).replace(' ', '_')}"
            f";source=miniprot_recovery"
        ),
        axis=1
    )

    # -------------------------
    # Select chosen CDS rows
    # -------------------------
    miniprot_cds["transcript"] = miniprot_cds["attr_Target"].str.split().str[0]
    miniprot_cds["gene_id"] = miniprot_cds["transcript"].str.replace(
        r"_T\d+$", "", regex=True
    )

    chosen_miniprot_cds = miniprot_cds[
        miniprot_cds["transcript"].isin(chosen_miniprot_ids)
    ].copy()

    chosen_miniprot_cds["source"] = "miniprot_recovery"

    chosen_miniprot_cds["attributes"] = chosen_miniprot_cds.apply(
        lambda row: (
            re.sub(
                r"Parent=[^;]+",
                f"Parent={row['transcript']}",
                row["attributes"]
            )
            + ";source=miniprot_recovery"
        ),
        axis=1
    )

    # -------------------------
    # Merge mRNA + CDS rows
    # -------------------------
    chosen_miniprot = pd.concat(
        [chosen_miniprot, chosen_miniprot_cds],
        ignore_index=True
    ).sort_values(["seqid", "start", "end", "type"])

    # -------------------------
    # Create one gene row per gene_id
    # -------------------------
    chosen_mrna = chosen_miniprot[
        chosen_miniprot["type"] == "mRNA"
    ].copy()

    gene_rows = chosen_mrna.groupby("gene_id").agg({
        "seqid": "first",
        "source": "first",
        "start": "min",
        "end": "max",
        "strand": "first"
    }).reset_index()

    gene_rows["type"] = "gene"
    gene_rows["score"] = "."
    gene_rows["phase"] = "."

    gene_rows["attributes"] = (
        "ID=" + gene_rows["gene_id"] +
        ";source=miniprot_recovery"
    )

    # Optional: match GFF column order if needed
    gene_rows = gene_rows[
        ["seqid", "source", "type", "start", "end",
         "score", "strand", "phase", "attributes"]
    ]

    print("after combine")
    print(chosen_miniprot.head())

    return chosen_miniprot, gene_rows


def main():
	unmapped_file, miniprot_gff_file, lifton_gff_file, orig_file, output_path, out_gff_file, = getArgs()
	unmapped = loadUnmapped(unmapped_file)
	miniprot = loadgff(miniprot_gff_file, "mRNA")
	lifton = loadgff(lifton_gff_file, "mRNA")
	orig = loadgff(orig_file, "mRNA")
	miniprot_cds = loadgff(miniprot_gff_file, "CDS")

	overlaps_final = combineRecords(unmapped, miniprot, lifton, orig, output_path)
	chosen_miniprot_ids, remove_lifton_ids = chooseTranscripts(overlaps_final, output_path)

	fullLifton = loadFullGff(lifton_gff_file)

	lifton_keep = fullLifton[
		~(	fullLifton["attributes"].isin(remove_lifton_ids))].copy()

	chosen_miniprot, miniprotGene, = gatherAndCreateMiniprot(chosen_miniprot_ids, miniprot, miniprot_cds)

	gff_cols = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]

	final_gff = pd.concat(
		[
			lifton_keep[gff_cols],
			miniprotGene[gff_cols],
			chosen_miniprot[gff_cols]
		],
		ignore_index=True
	)

	print(final_gff.head())

	final_gff = final_gff.sort_values(["seqid", "start", "end"])

	with open(out_gff_file, "w") as out:
		out.write("##gff-version 3\n")
		final_gff.to_csv(out, sep="\t", header=False, index=False)

if __name__ == "__main__":
	main()




