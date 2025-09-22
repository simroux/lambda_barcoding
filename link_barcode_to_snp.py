#!/usr/bin/env python3
"""
extract_barcode_alleles.py

A command‑line tool that reads an ONT alignment (SAM) file, extracts the
barcode and alleles at known SNP loci, and writes the results to a TSV file.

Usage:
    python extract_barcode_alleles.py -i reads.sam -o /path/to/output_dir
"""


### TODO 
# Create an index for the sam file if it doesn't exist already (pileup need id)
# Probably actually need to sort the sam into a bam, then index ?
# That should be relatively easy with pysam


import argparse
import csv
import pysam
import pandas as pd
import re
from pathlib import Path
import sys

def parse_arguments() -> argparse.Namespace:
    """Parse command‑line arguments."""
    parser = argparse.ArgumentParser(
        description="Extract barcode and SNP alleles from a SAM file."
    )
    parser.add_argument(
        "-i", "--input-sam",
        type=Path,
        required=True,
        help="Path to the input SAM file."
    )
    parser.add_argument(
        "-b", "--barcode",
        type=Path,
        required=False,
        default="barcode_location.tsv",
        help="Path to the tsv providing information on the barcode (default=barcode_location.tsv)."
    )
    parser.add_argument(
        "-s", "--snp",
        type=Path,
        required=True,
        help="Path to the tsv providing information on the snps (vcf-like four columns tsv: Chromosome, Position, Ref, Alt)."
    )
    parser.add_argument(
        "-o", "--output-dir",
        type=Path,
        required=True,
        help="Directory where the TSV result will be written."
    )
    return parser.parse_args()


def build_output_path(input_sam: Path, output_dir: Path) -> Path:
    """
    Construct the output TSV path.

    The output file name is derived from the input SAM file name
    (e.g. `sample.sam` → `sample.tsv`) and placed inside ``output_dir``.
    """
    output_dir.mkdir(parents=True, exist_ok=True)  # ensure folder exists
    output_name = input_sam.stem + ".tsv"          # strip extension, add .tsv
    return output_dir / output_name

def ensure_sorted_and_indexed(sam_path: Path) -> dict[Path, Path]:
    """
    Ensure a SAM/BAM file is coordinate‑sorted and indexed.

    Parameters
    ----------
    sam_path : Union[str, Path]
        Path to the input SAM (or BAM) file.

    Returns
    -------
    sorted_path : Path
        Path to the coordinate‑sorted BAM file (original file if it was already a
        sorted BAM; otherwise a new ``*_sorted.bam`` file).
    index_path : Path
        Path to the index file (``.bai``) for the sorted BAM.
    """

    # Output will always be BAM – easier to index.
    sorted_path = sam_path.with_name(sam_path.stem + "_sorted.bam")

    # Inspect the header to see if the file is already coordinate‑sorted.
    with pysam.AlignmentFile(str(sam_path), "r") as aln_file:
        header = aln_file.header
        is_coord_sorted = header.get("HD", {}).get("SO") == "coordinate"

    # If the input is already a sorted BAM, reuse it.
    if sam_path.suffix.lower() == ".bam" and is_coord_sorted:
        sorted_path = sam_path
    else:
        # Skip sorting if the sorted BAM already exists.
        if not sorted_path.is_file():
            # pysam.sort also converts SAM → BAM.
            print("converting sam file to sorted bam ..")
            pysam.sort("-o", str(sorted_path), str(sam_path))

    # Create an index for the sorted BAM if missing.
    index_path = Path(str(sorted_path) + ".bai")
    if not index_path.is_file():
        print("indexing ..")
        pysam.index(str(sorted_path))

    return sorted_path


def load_barcode_locations(tsv_path: Path) -> dict[int, dict[str, str]]:
    """
    Read ``barcode_location.tsv`` and return a dictionary.

    The TSV must contain the columns:
        Position, Coordinate_ref, Lowercase_ref, Uppercase_ref

    Returns
    -------
    dict[int, dict[str, str]]
        Mapping from Position (as int) → {
            "coordinate_ref": str,
            "lowercase_ref": str,
            "uppercase_ref": str,
            "context": str   # extracted sequence (see rules below)
        }
    """
    locations: dict[int, dict[str, str]] = {}
    with tsv_path.open("r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            # Skip rows that lack a valid integer Position
            try:
                pos = int(row["Position"])
            except (KeyError, ValueError):
                continue

            # ---- NEW: extract context based on Position ----
            if pos == 5:
                # last 10 nucleotides of Uppercase_ref
                seq = row.get("Uppercase_ref", "")
                context = seq[-10:] if len(seq) >= 10 else seq
            elif pos == 3:
                # first 10 nucleotides of Lowercase_ref
                seq = row.get("Uppercase_ref", "")
                context = seq[:10] if len(seq) >= 10 else seq
            else:
                context = ""  # no specific rule for other positions
            # ------------------------------------------------

            locations[pos] = {
                "coordinate_ref": row.get("Coordinate_ref", ""),
                "lowercase_ref":   row.get("Lowercase_ref", ""),
                "uppercase_ref":   row.get("Uppercase_ref", ""),
                "context":         context,
            }
    return locations

def load_snp_list(tsv_path: Path) -> dict[str, dict[int, dict[str, str]]]:
    """
    Read a tab‑delimited SNP list and return a dictionary keyed by
    chromosome and position.

    Expected columns: Chromosome, Position, Ref, Alt
    """
    snps: dict[str, dict[int, dict[str, str]]] = {}
    with tsv_path.open("r", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            chrom = row.get("Chromosome", "").strip()
            try:
                pos = int(row.get("Position", ""))
            except ValueError:
                continue  # skip malformed rows
            ref = row.get("Ref", "").strip()
            alt = row.get("Alt", "").strip()
            if not chrom or not ref or not alt:
                continue
            if chrom not in snps:
                snps[chrom] = {}
            snps[chrom][pos] = {"ref": ref, "alt": alt}
    return snps


def check_context_pattern(seq: str, ctx5: str, ctx3: str) -> bool:
    """
    Return True if ``seq`` contains the pattern:
        ctx5 + 20 arbitrary nucleotides + ctx3

    A match position is exact (no mismatches) and case‑insensitive. We'll allow up to 2 mismatches per context (ctx)
    """
    if not ctx5 or not ctx3:
        return False
    # print(f"{seq}")
    # print(f"{ctx5}")
    # print(f"{ctx3}")
    len5 = len(ctx5)
    len3 = len(ctx3)
    total_len = len5 + 20 + len3

    ## Looking for perfect matches
    # # Build a regex that looks for ctx5, then any 20 bases, then ctx3
    # pattern = f"{re.escape(ctx5.upper())}[ATCGN]{{20}}{re.escape(ctx3.upper())}"
    # return re.search(pattern, seq.upper()) is not None

    ## Allowing 2 mismatches for 10-base flanking sequences
    for i in range(len(seq) - total_len + 1):
        # ----- ctx5 with ≤2 mismatches -----
        segment5 = seq[i : i + len5]
        mismatches5 = sum(1 for a, b in zip(segment5, ctx5) if a != b)
        if mismatches5 > 2:
            continue
        # ----- ctx3 with ≤2 mismatches (after the 20‑nt spacer) -----
        start3 = i + len5 + 20
        segment3 = seq[start3 : start3 + len3]
        mismatches3 = sum(1 for a, b in zip(segment3, ctx3) if a != b)
        if mismatches3 > 2:
            continue
        # Both flanking contexts satisfy the mismatch criteria
        # full_barcode = segment5 + "   " + seq[start3-20:start3] + "   " + segment3
        barcode = seq[start3-20:start3]
        return barcode
    return "False"


def process_sam_for_barcode(input_sam: Path, barcode_dict: dict[int, dict[str, str]]):
    """
    Placeholder for the core logic:
    - Iterate over SAM records.
    - Extract barcode (e.g. from the read name or a tag).
    - Determine alleles at known SNP positions.
    - Write a tab‑separated line per read to ``output_tsv``.
    """
    print(f"We will look for a barcode between {barcode_dict[5]['coordinate_ref']} and {barcode_dict[3]['coordinate_ref']}")
    ctx5 = barcode_dict[5]["context"]
    ctx3 = barcode_dict[3]["context"]
    def _overlaps(coord_ref: int, start: int | None, end: int | None) -> bool:
        """
        Return True if the 1‑based `coord_ref` lies within the alignment
        interval [start, end) (SAM uses 0‑based start, end‑exclusive).
        """
        if start is None or end is None:
            return False
        # Convert 1‑based coordinate to 0‑based for comparison
        return start <= coord_ref - 1 < end
    # preparing a dictionary to store the barcodes for all reads we get them
    r_to_b: dict[str, str] = {}
    # Open SAM (or BAM) file – works for plain SAM as well
    with pysam.AlignmentFile(str(input_sam), "r") as sam:
        for aln in sam.fetch(until_eof=True):
            if aln.is_unmapped:
                continue

            read_id = aln.query_name
            read_seq = aln.query_sequence
            ref_name = aln.reference_name

            # Determine overlap for each position defined in barcode_dict
            # Check overlap with both barcode coordinates (positions 5 and 3)
            overlaps_both = (_overlaps(int(barcode_dict[5]["coordinate_ref"]), aln.reference_start, aln.reference_end) and
                             _overlaps(int(barcode_dict[3]["coordinate_ref"]), aln.reference_start, aln.reference_end))

            pattern_match = False
            if overlaps_both:
                # print(f"{read_id}\t{aln.reference_start}\t{aln.reference_end} overlaps with the barcode")
                pattern_match = check_context_pattern(read_seq, ctx5, ctx3)
                print(f"{read_id}\t{aln.reference_start}\t{aln.reference_end}\toverlaps barcode\tpattern_match={pattern_match}")
                if pattern_match != "False":
                    r_to_b[read_id] = pattern_match
    return r_to_b

def process_sam_for_snp(input_sam: Path, read_barcode: dict[str, str], snp_dict: dict[str, dict[int, dict[str, str]]]):
    count_alleles = {}
    with pysam.AlignmentFile(str(input_sam), "r") as sam:
        for ref_name in snp_dict:
            for snp_coord in snp_dict[ref_name]:
                zcoord = snp_coord - 1 # 0-based coordinates
                count_alleles[snp_coord] = {}
                print(f"We check allele at position {snp_coord} for ref {ref_name}")
                for pileupcolumn in sam.pileup(ref_name, zcoord-1, zcoord):
                    if pileupcolumn.reference_pos == zcoord:
                        # print(f"{pileupcolumn}")
                        print(f"\tcoverage at base {pileupcolumn.pos} = {pileupcolumn.n}")
                        for pileupread in pileupcolumn.pileups:
                            if not pileupread.is_del and not pileupread.is_refskip:
                                # query position is None if is_del or is_refskip is set.
                                if pileupread.alignment.query_name in read_barcode:
                                    tmp_bar = read_barcode[pileupread.alignment.query_name]
                                    tmp_all = pileupread.alignment.query_sequence[pileupread.query_position]
                                    print(f"\t\tbase in read {pileupread.alignment.query_name} / barcode {tmp_bar} = {tmp_all}")
                                    if tmp_bar not in count_alleles[snp_coord]:
                                        count_alleles[snp_coord][tmp_bar] = {}
                                    if tmp_all not in count_alleles[snp_coord][tmp_bar]:
                                        count_alleles[snp_coord][tmp_bar][tmp_all] = 1
                                    else:
                                        count_alleles[snp_coord][tmp_bar][tmp_all] = count_alleles[snp_coord][tmp_bar][tmp_all] + 1
    return count_alleles

def main():
    args = parse_arguments()

    # Validate input SAM file
    if not args.input_sam.is_file():
        sys.stderr.write(f"Error: SAM file not found: {args.input_sam}\\n")
        sys.exit(1)
    if not args.barcode.is_file():
        sys.stderr.write(f"Error: barcode file not found: {args.barcode}\\n")
        sys.exit(1)
    if not args.snp.is_file():
        sys.stderr.write(f"Error: snp file not found: {args.snp}\\n")
        sys.exit(1)

    # Sort and index input sam file if not already done
    sorted_bam = ensure_sorted_and_indexed(args.input_sam)

    # Load barcode coordinate and flanking sequence information
    barcode_dict = load_barcode_locations(args.barcode)
    # Load information about positions in the ref where we have a reliable SNP
    snp_dict = load_snp_list(args.snp)
    # This will load all the barcode sequences that we can find for each read (reads processed separately)
    read_barcode = process_sam_for_barcode(sorted_bam, barcode_dict)
    # Here we'll use mpileup on the fly to get the allele in all reads for which we have a barcode, for each expected SNP
    alleles_count = process_sam_for_snp(sorted_bam, read_barcode, snp_dict)
    # print(f"{alleles_count}")
    alleles_df = pd.DataFrame.from_dict({(i,j): alleles_count[i][j] 
                           for i in alleles_count.keys() 
                           for j in alleles_count[i].keys()},orient='index', dtype="Int64").reset_index(names=['snp_coord', 'barcode'])
    print(f"{alleles_df}")
    output_tsv = build_output_path(args.input_sam, args.output_dir)
    alleles_df.to_csv(output_tsv, sep="\t", index=False, na_rep=0)
    print(f"Results written to: {output_tsv}")


if __name__ == "__main__":
    main()

