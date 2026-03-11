import polars as pl
import gff3_parser
import argparse
import pdb



def parse_args():
    parser = argparse.ArgumentParser(
        prog='parse_gene_exons',
        description='Retrieves exon regions for a particular gene from the GFF file',
    )

    parser.add_argument('--gff', required=True)
    parser.add_argument('--ensembl_id', required=True)
    parser.add_argument('--out', required=True)

    return parser.parse_args()


def parse_gff(path: str):
    pandas_df = gff3_parser.parse_gff3(path, parse_attributes = True)
    return pl.from_pandas(pandas_df)


def main():
    args = parse_args()
    gene_id = args.ensembl_id

    df = parse_gff(args.gff)

    # Get coding transcripts for gene_id
    transcripts_df = df \
        .filter(
            (pl.col("Type") == "mRNA") &
            (pl.col("Parent") == f"gene:{gene_id}") &
            (pl.col("biotype") == "protein_coding")
        ) \
        .select("transcript_id") \
        .with_columns(("transcript:" + pl.col("transcript_id")).alias("Parent")) \
        .select("Parent")

    # Get exons for found transcripts
    exons_df = df \
        .filter(pl.col("Type") == "exon") \
        .select(["Seqid", "Start", "End", "Parent", "exon_id"]) \
        .join(transcripts_df, how='inner', on="Parent")

    # Format output as bed
    out = exons_df \
        .with_columns("chr" + pl.col("Seqid")) \
        .select(["Seqid", "Start", "End", "exon_id"]) \
        .unique() \
        .rename({"Seqid": "chrom", "Start": "chromStart", "End": "chromEnd", "exon_id": "name"})

    out.write_csv(args.out, separator="\t")


if __name__ == "__main__":
    main()
